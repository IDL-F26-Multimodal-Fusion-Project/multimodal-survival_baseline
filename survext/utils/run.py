"""Seeds, configs and run records."""
from __future__ import annotations

import json
import os
import random
import subprocess
from datetime import datetime, timezone

import numpy as np
import torch
import yaml

DEFAULTS = {
    "config_id": "R0",
    "description": "SurvPath reference (same settings as our main.py LUAD runs)",
    "model": "survpath",          # survpath | abmil | snn
    "pathway_set": "hallmarks",
    "label_col": "survival_months",
    "censor_col": "censorship",
    "encoder": "uni",
    "wsi_dim": 1024,
    "n_bins": 4,
    "bin_mode": "fold",           # fold (new, no leakage) | global (old main.py)
    "scaling": "minmax_global",   # minmax_global (= main.py) | zscore_gene | rank
    "split_dir": None,            # default splits/5foldcv/tcga_<cohort>
    "label_file": None,           # default from survext.data.cohort.LABEL_FILES
    "n_patches": 4096,
    "pad_to_n_patches": True,
    "weighted_sample": True,
    "epochs": 20,
    "lr": 5e-4,
    "weight_decay": 1e-3,
    "optimizer": "radam",
    "scheduler": "cosine",
    "warmup_epochs": 1,
    "alpha_surv": 0.5,
    "num_workers": 4,
    "save_checkpoint": False,
    "inner_val_frac": 0.0,        # > 0: hold whole hospitals out of the training fold as an inner validation set
    "early_stopping": False,      # True: test with the epoch that scored best on the inner validation set
    # E1 clinical data (model: survpath_ext)
    "clin_mode": "none",          # none | tokens (join the pathway group in attention) | late (concat at the head)
    "clin_vars": ["age", "stage", "grade"],
    "clin_mask_p": 0.0,           # training: replace each variable by "unknown" with this probability
    "clin_shuffle": False,        # E1.5 control: permute clinical rows across patients (train and test separately)
    # E2 modality dropout (model: survpath_ext)
    "mod_drop_p": 0.0,            # training: drop the slide with p, the RNA with another p (never both)
    "mod_drop_fill": "token",     # token (learned missing tokens) | zero
    "single_branch": None,        # D3: rna | wsi = train and test on that branch only
    "attn_heads": 1,              # D4a: attention heads (total width unchanged)
    "attn_blocks": 1,             # D4b: attention + feed-forward blocks
    "loss": "nll",                # nll (4-bin discrete time, batch 1) | cox (partial likelihood, exploratory)
    "cox_batch": 64,              # patients per optimiser step with loss: cox
    # A1 slide augmentations, training only (survext/augment/wsi.py)
    "patch_mask_p": 0.0,
    "feat_noise_std": 0.0,
    "feat_dropout_p": 0.0,
    "slide_drop_p": 0.0,
    # A2 RNA augmentations, training only (survext/augment/rna.py)
    "pathway_mask_p": 0.0,
    "gene_dropout_p": 0.0,
    "rna_noise_std": 0.0,
    # A3 within-bin mixup, training only (survext/augment/mixup.py)
    "mixup_p": 0.0,
    "mixup_alpha": 0.4,
    # E3 contrastive pretraining + data efficiency (survext/train/pretrain_infonce.py)
    "pretrain": "none",           # none | infonce
    "pretrain_pool": "all",       # cohort (this fold's training patients) | all (+ every patient of the other cohorts)
    "pretrain_epochs": 100,
    "pretrain_batch": 128,
    "pretrain_lr": 1e-3,
    "pretrain_temp": 0.1,
    "train_frac": 1.0,            # labelled share of the training fold (same subset for every model and seed)
}


def load_config(path: str | None, overrides: list[str] | None = None) -> dict:
    cfg = dict(DEFAULTS)
    if path:
        with open(path) as f:
            cfg.update(yaml.safe_load(f) or {})
    for ov in overrides or []:
        k, v = ov.split("=", 1)
        if k not in DEFAULTS:
            raise KeyError(f"unknown config key {k}")
        cfg[k] = yaml.safe_load(v)
    unknown = set(cfg) - set(DEFAULTS)
    if unknown:
        raise KeyError(f"unknown config keys {sorted(unknown)}")
    return cfg


def set_seed(seed: int):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)


def git_info(root: str = ".") -> dict:
    def run(*a):
        try:
            return subprocess.check_output(["git", *a], cwd=root, stderr=subprocess.DEVNULL).decode().strip()
        except Exception:  # noqa: BLE001
            return ""
    return {"git_commit": run("rev-parse", "--short", "HEAD"),
            "git_dirty": bool(run("status", "--porcelain", "--untracked-files=no"))}


def run_dir(results_root: str, cfg: dict, cohort: str, seed: int, fold: int) -> str:
    d = os.path.join(results_root, "survext", cfg["config_id"], cohort, f"seed{seed}",
                     "foldall" if fold < 0 else f"fold{fold}")
    os.makedirs(d, exist_ok=True)
    return d


def write_record(d: str, record: dict):
    """One small JSON per run (safe when many SLURM jobs finish at once).
    survext/eval/collect.py merges them into one results CSV."""
    record["finished_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    with open(os.path.join(d, "metrics.json"), "w") as f:
        json.dump(record, f, indent=2, default=float)
