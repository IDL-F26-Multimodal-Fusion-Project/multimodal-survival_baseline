"""Train and test one model on one fold with one seed.

    python -m survext.train.train_survival --config configs/ablations/R0.yaml \
        --cohort luad --fold 0 --seed 1

Same recipe as our main.py SurvPath runs: RAdam (lr 5e-4, wd 1e-3), cosine schedule with
1 warm-up epoch, discrete-time NLL with alpha 0.5, batch 1, weighted sampler, 4,096 random
patches per patient per epoch, 20 epochs, test fold scored after the last epoch.
Differences on purpose: bin edges from the training fold only; seeds set; one record per run.
"""
from __future__ import annotations

import argparse
import math
import os
import sys
import time

import numpy as np
import pandas as pd
import torch

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from custom_optims.radam import RAdam  # noqa: E402
from utils.loss_func import NLLSurvLoss  # noqa: E402

from survext.data.cohort import default_paths, inner_validation_split, load_cohort, load_split  # noqa: E402
from survext.data.dataset import FoldData, SurvDataset, make_loader  # noqa: E402
from survext.eval.metrics import evaluate, harrell_cindex, hazards_to_survival  # noqa: E402
from survext.models.factory import EXT_KEYS, NEEDS_WSI, build_model, forward  # noqa: E402
from survext.train.pretrain_infonce import build_pool, pretrain  # noqa: E402
from survext.utils.run import git_info, load_config, run_dir, set_seed, write_record  # noqa: E402


# training-only augmentation keys passed to the training dataset (all off by default)
AUG_KEYS = ("patch_mask_p", "feat_noise_std", "feat_dropout_p", "slide_drop_p",
            "pathway_mask_p", "gene_dropout_p", "rna_noise_std", "mixup_p", "mixup_alpha")


def subsample_train(pts, tr_ids: list, frac: float, fold: int) -> list:
    """E3.5 data efficiency: keep `frac` of the training fold, stratified by death. The
    subset depends only on the fold, so every model and seed sees the same patients."""
    rng = np.random.default_rng(10_000 + fold)
    keep = set()
    for e in (0.0, 1.0):
        grp = sorted(c for c in tr_ids if pts.loc[c, "event"] == e)
        keep |= set(rng.choice(grp, max(1, int(round(frac * len(grp)))), replace=False).tolist())
    return [c for c in tr_ids if c in keep]


def cox_loss(score: torch.Tensor, time: torch.Tensor, event: torch.Tensor) -> torch.Tensor:
    """Negative Cox partial log-likelihood (Breslow ties) for one batch; higher score = higher risk.
    Returns None when the batch has no event (nothing to learn from)."""
    if event.sum() == 0:
        return None
    order = torch.argsort(time, descending=True)
    s, e = score[order], event[order]
    log_risk_set = torch.logcumsumexp(s, dim=0)  # risk set of patient i = everyone with time >= t_i
    return -((s - log_risk_set) * e).sum() / e.sum()


def cosine_with_warmup(optimizer, warmup_steps: int, total_steps: int):
    """Same curve as transformers.get_cosine_schedule_with_warmup (used by main.py)."""
    def f(step):
        if step < warmup_steps:
            return step / max(1, warmup_steps)
        progress = (step - warmup_steps) / max(1, total_steps - warmup_steps)
        return max(0.0, 0.5 * (1.0 + math.cos(math.pi * progress)))
    return torch.optim.lr_scheduler.LambdaLR(optimizer, f)


def predict(model, name, loader, device, drop=None):
    model.eval()
    logits, ids = [], []
    with torch.no_grad():
        for b in loader:
            logits.append(forward(model, name, b, device, drop=drop).cpu())
            ids += b["case_id"]
    return ids, torch.cat(logits)


def run(cfg: dict, cohort: str, fold: int, seed: int, features_dir: str | None,
        results_root: str, root: str = REPO, feature_cache=None, device=None) -> dict:
    t0 = time.time()
    set_seed(seed)
    device = device or torch.device("cuda" if torch.cuda.is_available() else "cpu")
    paths = default_paths(cohort, cfg["pathway_set"])
    if cfg["label_file"]:
        paths["label_file"] = cfg["label_file"]
    if cfg["split_dir"]:
        paths["split_dir"] = cfg["split_dir"].format(cohort=cohort)

    coh = load_cohort(cohort, root, cfg["label_col"], cfg["censor_col"], cfg["pathway_set"], paths)
    if fold < 0:  # external test: train on every patient, no test fold here (survext.eval.external)
        tr_ids, te_ids = list(coh.patients.index), []
        results_root = os.path.join(results_root, "external")
    else:
        tr_ids, te_ids = load_split(paths["split_dir"], fold, root)
    val_ids = []
    if cfg["early_stopping"] and not cfg["inner_val_frac"] > 0:
        raise ValueError("early_stopping needs inner_val_frac > 0")
    if cfg["inner_val_frac"] > 0:
        # whole hospitals out of the training fold; bins and RNA scaling are then fit on the
        # remaining training patients only, and the test fold is never looked at
        tr_ids = [c for c in tr_ids if c in coh.patients.index]
        tr_ids, val_ids = inner_validation_split(tr_ids, coh.patients["site"], cfg["inner_val_frac"], seed=seed)
    if cfg["train_frac"] < 1.0 or cfg["pretrain"] != "none":
        tr_ids = [c for c in tr_ids if c in coh.patients.index]
    pretrain_ids = list(tr_ids)  # E3 may use every training patient, labelled or not
    if cfg["train_frac"] < 1.0:
        tr_ids = subsample_train(coh.patients, tr_ids, cfg["train_frac"], fold)
    fd = FoldData(coh, tr_ids, val_ids + te_ids, cfg["n_bins"], cfg["bin_mode"], cfg["scaling"])
    fd.test_ids = [c for c in fd.test_ids if c not in set(val_ids)]

    name = cfg["model"]
    need_wsi = NEEDS_WSI[name]
    if features_dir and "{fold}" in features_dir:  # per-fold features (e.g. prototypes fit on the training fold)
        features_dir = features_dir.format(fold=max(fold, 0) if fold >= 0 else "all")
    common = dict(features_dir=features_dir, n_patches=cfg["n_patches"], need_wsi=need_wsi,
                  pad_to_n_patches=cfg["pad_to_n_patches"], feature_cache=feature_cache)
    shuf = (lambda k: 1000 * seed + 10 * fold + k) if cfg["clin_shuffle"] else (lambda k: None)
    aug = {k: cfg[k] for k in AUG_KEYS}
    ds_tr = SurvDataset(fd, fd.train_ids, train=True, clin_shuffle_seed=shuf(1), aug=aug, **common)
    ds_te = SurvDataset(fd, fd.test_ids, train=False, clin_shuffle_seed=shuf(2), **common)
    g = torch.Generator().manual_seed(seed)
    nw = cfg["num_workers"] if device.type == "cuda" else 0
    dl_tr = make_loader(ds_tr, cfg["weighted_sample"], nw, g)
    dl_te = make_loader(ds_te, False, nw)
    dl_val = (make_loader(SurvDataset(fd, val_ids, train=False, clin_shuffle_seed=shuf(3), **common), False, nw)
              if val_ids else None)
    pts_all = coh.patients

    model = build_model(name, coh.omic_sizes, coh.rna.shape[1], cfg["n_bins"], cfg["wsi_dim"],
                        composition_file=os.path.join(root, f"datasets_csv/pathway_compositions/{cfg['pathway_set']}_comps.csv"),
                        **{k: cfg[k] for k in EXT_KEYS})
    model.to(device)
    pre = {}
    if cfg["pretrain"] == "infonce":
        slide_x, rna_x = build_pool(cfg, cohort, fd, pretrain_ids, results_root, root)
        pre = pretrain(model, slide_x, rna_x, fd.pathway_idx, cfg, device)
        print({"pretrain": {k: round(v, 4) for k, v in pre.items()}}, flush=True)
    elif cfg["pretrain"] != "none":
        raise ValueError(f"pretrain {cfg['pretrain']}")
    if cfg["optimizer"] == "radam":
        opt = RAdam(model.parameters(), lr=cfg["lr"], weight_decay=cfg["weight_decay"])
    elif cfg["optimizer"] == "adamw":
        opt = torch.optim.AdamW(model.parameters(), lr=cfg["lr"], weight_decay=cfg["weight_decay"])
    else:
        raise ValueError(cfg["optimizer"])
    if cfg["loss"] not in ("nll", "cox"):
        raise ValueError(f"loss {cfg['loss']}")
    bs = cfg["cox_batch"] if cfg["loss"] == "cox" else 1
    steps_per_epoch = -(-len(dl_tr) // bs)
    steps = steps_per_epoch * cfg["epochs"]
    sched = cosine_with_warmup(opt, cfg["warmup_epochs"] * steps_per_epoch, steps)
    loss_fn = NLLSurvLoss(alpha=cfg["alpha_surv"])

    out_dir = run_dir(results_root, cfg, cohort, seed, fold)
    log = []
    best = {"cindex": -1.0, "epoch": None, "state": None}
    for ep in range(cfg["epochs"]):
        model.train()
        tot, n_steps = 0.0, 0
        if cfg["loss"] == "nll":
            for b in dl_tr:
                opt.zero_grad()
                h = forward(model, name, b, device)
                # NLLSurvLoss adds the [batch, 1] dimension itself, so pass 1-D tensors (as main.py)
                loss = loss_fn(h=h, y=b["bin"].to(device), t=b["time"].to(device), c=b["censor"].to(device))
                loss.backward()
                opt.step()
                sched.step()
                tot += float(loss.item())
                n_steps += 1
        else:  # Cox partial likelihood over batches of cox_batch patients (score = risk = -sum(S))
            buf = []
            items = list(dl_tr)
            for i, b in enumerate(items):
                h = forward(model, name, b, device)
                score = -torch.cumprod(1 - torch.sigmoid(h), dim=1).sum(dim=1)
                buf.append((score, b["time"].to(device), 1.0 - b["censor"].to(device)))
                if len(buf) == bs or i == len(items) - 1:
                    sc, t, e = (torch.cat(x) for x in zip(*buf))
                    buf = []
                    loss = cox_loss(sc, t, e)
                    opt.zero_grad()
                    if loss is not None:
                        loss.backward()
                        opt.step()
                        tot += float(loss.item())
                        n_steps += 1
                    sched.step()
        entry = {"epoch": ep, "train_loss": tot / max(n_steps, 1), "lr": sched.get_last_lr()[0]}
        if dl_val is not None:
            v_ids, v_logits = predict(model, name, dl_val, device)
            v_risk, _ = hazards_to_survival(v_logits)
            v = pts_all.loc[v_ids]
            try:
                entry["val_cindex"] = harrell_cindex(v["time"].values, v["event"].values, v_risk)
            except ValueError:  # no comparable pairs (e.g. no deaths in the inner validation set)
                entry["val_cindex"] = float("nan")
            if entry["val_cindex"] > best["cindex"]:  # NaN never wins
                best = {"cindex": entry["val_cindex"], "epoch": ep,
                        "state": {k: t.detach().cpu().clone() for k, t in model.state_dict().items()}}
        log.append(entry)
        print(f"[{cfg['config_id']} {cohort} f{fold} s{seed}] epoch {ep} loss {entry['train_loss']:.4f}", flush=True)

    if fold < 0:
        if cfg["early_stopping"]:
            raise ValueError("early_stopping is not used for the external (all-patients) fit")
        torch.save(model.state_dict(), os.path.join(out_dir, "model.pt"))
        torch.save({"scaler": fd.scaler, "bin_edges": fd.bin_edges, "train_ids": fd.train_ids,
                    "pathway_genes": coh.pathway_genes, "genes": list(coh.rna.columns), "config": cfg},
                   os.path.join(out_dir, "fold_state.pt"))
        pd.DataFrame(log).to_csv(os.path.join(out_dir, "train_log.csv"), index=False)
        record = {"config_id": cfg["config_id"], "model": name, "cohort": cohort, "fold": "all", "seed": seed,
                  "n_train": len(fd.train_ids), "minutes": round((time.time() - t0) / 60, 2), **pre,
                  **git_info(root), "config": cfg}
        write_record(out_dir, record)
        return record
    if cfg["early_stopping"]:
        if best["state"] is None:
            raise RuntimeError("early_stopping: no epoch had a valid inner-validation c-index")
        model.load_state_dict(best["state"])
    ids, logits = predict(model, name, dl_te, device)
    risk, S = hazards_to_survival(logits)
    pts = coh.patients
    tr = pts.loc[fd.train_ids]
    te = pts.loc[ids]
    metrics = evaluate(tr["time"].values, tr["event"].values, te["time"].values, te["event"].values,
                       risk, S, fd.bin_edges)

    pred = pd.DataFrame({"case_id": ids, "time": te["time"].values, "event": te["event"].values,
                         "bin": fd.bins.loc[ids].values, "risk": risk})
    drop_metrics = {}
    if name == "survpath_ext":  # S4 missing-modality test on the same trained model
        for which in ("wsi", "rna"):
            d_ids, d_logits = predict(model, name, dl_te, device, drop=which)
            assert d_ids == ids
            d_risk, d_S = hazards_to_survival(d_logits)
            m = evaluate(tr["time"].values, tr["event"].values, te["time"].values, te["event"].values,
                         d_risk, d_S, fd.bin_edges)
            drop_metrics.update({f"{k}_no_{which}": v for k, v in m.items()})
            pred[f"risk_no_{which}"] = d_risk
    for k in range(S.shape[1]):
        pred[f"S{k}"] = S[:, k]
    pred.to_csv(os.path.join(out_dir, "predictions.csv"), index=False)
    pd.DataFrame(log).to_csv(os.path.join(out_dir, "train_log.csv"), index=False)
    if cfg["save_checkpoint"]:
        torch.save(model.state_dict(), os.path.join(out_dir, "model.pt"))

    record = {"config_id": cfg["config_id"], "model": name, "cohort": cohort, "fold": fold, "seed": seed,
              **metrics, **drop_metrics, **pre, "bin_edges": [float(x) for x in fd.bin_edges],
              "n_train": len(fd.train_ids), "n_test": len(fd.test_ids), "n_val": len(val_ids),
              "val_cindex_last": log[-1].get("val_cindex"), "val_cindex_best": best["cindex"] if val_ids else None,
              "best_epoch": best["epoch"], "tested_epoch": best["epoch"] if cfg["early_stopping"] else cfg["epochs"] - 1,
              "dropped_train_test": list(fd.dropped), "minutes": round((time.time() - t0) / 60, 2),
              "device": str(device), **git_info(root), "config": cfg}
    write_record(out_dir, record)
    print({k: record[k] for k in ("config_id", "cohort", "fold", "seed", "cindex", "cindex_ipcw", "ibs")}, flush=True)
    return record


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", required=True)
    ap.add_argument("--cohort", required=True, choices=["luad", "kirc", "ucec"])
    ap.add_argument("--fold", type=int, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--features_dir", default=None,
                    help="default: $FEATURES_ROOT/<encoder>/pt_files (from config/paths.env)")
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--set", nargs="*", default=[], help="override config keys, e.g. --set epochs=1 lr=1e-4")
    a = ap.parse_args(argv)
    cfg = load_config(a.config, a.set)
    feats = a.features_dir or os.path.join(os.environ.get("FEATURES_ROOT", ""), cfg["encoder"], "pt_files")
    if NEEDS_WSI[cfg["model"]] and not os.path.isdir(feats):
        sys.exit(f"features dir not found: {feats} (source scripts/narval/env.sh or pass --features_dir)")
    os.chdir(REPO)
    run(cfg, a.cohort, a.fold, a.seed, feats, a.results_root)


if __name__ == "__main__":
    main()
