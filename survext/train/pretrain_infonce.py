"""E3: contrastive (InfoNCE) pretraining of SurvPath's own slide and RNA encoders.

Before survival training, the model's slide projection (wsi_projection_net) and its
per-pathway RNA networks (sig_networks) are trained so that a patient's slide embedding
and RNA embedding agree, and differ from other patients' (symmetric InfoNCE, as in CLIP).
No survival labels are used, so every training-fold patient can take part, labelled or not.

  slide embedding  wsi_projection_net(mean of the patient's tile features); the projection
                   is linear, so this equals the mean of the projected tiles SurvPath uses
  RNA embedding    mean over pathways of sig_networks[k](pathway k genes)
  heads            two temporary linear heads (256 -> 128), discarded after pretraining

Pool (pretrain_pool): "cohort" = the training-fold patients of this cohort only (minus any
inner-validation patients); "all" = those plus every patient of the other two cohorts
(they can never be in this cohort's test fold). Pooled slide vectors come from
survext.analysis.pool_slides ($POOLED_ROOT or $RESULTS_ROOT /pooled/<encoder>_<cohort>.csv.gz).
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from torch import nn

from survext.data.cohort import load_cohort
from survext.data.scaling import RNAScaler

COHORTS = ("luad", "kirc", "ucec")


def patient_pooled(results_root: str, encoder: str, cohort: str) -> pd.DataFrame:
    base = os.environ.get("POOLED_ROOT") or os.environ.get("RESULTS_ROOT") or results_root
    path = os.path.join(base, "pooled", f"{encoder}_{cohort}.csv.gz")
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} missing: run python -m survext.analysis.pool_slides first")
    df = pd.read_csv(path, low_memory=False)
    return df.groupby("case_id")[[c for c in df.columns if c.startswith("f") and c[1:].isdigit()]].mean()


def build_pool(cfg: dict, cohort: str, fold_data, ids: list, results_root: str, root: str):
    """-> slide matrix [N, d] and scaled RNA matrix [N, genes] (same gene order as the fold)."""
    slides, rnas = [], []
    pooled = patient_pooled(results_root, cfg["encoder"], cohort)
    ids = [c for c in ids if c in pooled.index]
    slides.append(pooled.loc[ids].values)
    rnas.append(fold_data.scaler.transform(fold_data.cohort.rna.loc[ids]).values)
    if cfg["pretrain_pool"] == "all":
        genes = list(fold_data.cohort.rna.columns)
        for other in COHORTS:
            if other == cohort:
                continue
            oc = load_cohort(other, root, cfg["label_col"], cfg["censor_col"], cfg["pathway_set"])
            op = patient_pooled(results_root, cfg["encoder"], other)
            o_ids = [c for c in oc.patients.index if c in op.index]
            o_rna = oc.rna.loc[o_ids, genes]
            slides.append(op.loc[o_ids].values)
            rnas.append(RNAScaler(cfg["scaling"]).fit(o_rna).transform(o_rna).values)
    elif cfg["pretrain_pool"] != "cohort":
        raise ValueError(f"pretrain_pool {cfg['pretrain_pool']}")
    return (torch.tensor(np.concatenate(slides), dtype=torch.float32),
            torch.tensor(np.concatenate(rnas), dtype=torch.float32))


def embed(model, slide: torch.Tensor, rna: torch.Tensor, pathway_idx: list):
    s = model.wsi_projection_net(slide)
    r = torch.stack([net(rna[:, torch.as_tensor(ix, device=rna.device)])
                     for net, ix in zip(model.sig_networks, pathway_idx)]).mean(dim=0)
    return s, r


def pretrain(model, slide: torch.Tensor, rna: torch.Tensor, pathway_idx: list, cfg: dict, device) -> dict:
    d = model.wsi_projection_dim
    heads = nn.ModuleDict({"s": nn.Linear(d, 128), "r": nn.Linear(d, 128)}).to(device)
    params = list(model.wsi_projection_net.parameters()) + list(model.sig_networks.parameters()) + list(heads.parameters())
    opt = torch.optim.AdamW(params, lr=cfg["pretrain_lr"], weight_decay=1e-4)
    slide, rna = slide.to(device), rna.to(device)
    n, bs, temp = slide.shape[0], min(cfg["pretrain_batch"], slide.shape[0]), cfg["pretrain_temp"]
    model.train()
    losses = []
    for _ in range(cfg["pretrain_epochs"]):
        perm = torch.randperm(n, device=device)
        for k in range(0, n - bs + 1, bs):  # drop the last partial batch (InfoNCE needs negatives)
            b = perm[k:k + bs]
            s, r = embed(model, slide[b], rna[b], pathway_idx)
            zs, zr = F.normalize(heads["s"](s), dim=1), F.normalize(heads["r"](r), dim=1)
            logits = zs @ zr.T / temp
            target = torch.arange(len(b), device=device)
            loss = (F.cross_entropy(logits, target) + F.cross_entropy(logits.T, target)) / 2
            opt.zero_grad()
            loss.backward()
            opt.step()
            losses.append(loss.item())
    # retrieval check on the whole pool: does each slide find its own RNA?
    model.eval()
    with torch.no_grad():
        s, r = embed(model, slide, rna, pathway_idx)
        sim = F.normalize(heads["s"](s), dim=1) @ F.normalize(heads["r"](r), dim=1).T
        top1 = float((sim.argmax(dim=1) == torch.arange(n, device=device)).float().mean())
    return {"pretrain_n": n, "pretrain_loss_first": losses[0], "pretrain_loss_last": losses[-1],
            "pretrain_top1": top1, "pretrain_chance": 1.0 / n}
