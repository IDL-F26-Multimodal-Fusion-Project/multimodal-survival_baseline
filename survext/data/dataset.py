"""Per-fold dataset: one item per patient, everything looked up by case_id.

Fold-specific state (bin edges, RNA scaler) is fit on the training patients and then
applied unchanged to the test patients.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
import torch
from torch.utils.data import Dataset, DataLoader, WeightedRandomSampler, RandomSampler, SequentialSampler

from survext.augment.mixup import draw_lambda, mix_bags
from survext.augment.rna import augment_genes, mask_pathways
from survext.augment.wsi import augment_bag, select_slides

from .bins import assign_bins, compute_bin_edges
from .cohort import Cohort
from .scaling import RNAScaler


class FoldData:
    """Holds everything fit on the training patients of one fold."""

    def __init__(self, cohort: Cohort, train_ids: list, test_ids: list, n_bins: int = 4,
                 bin_mode: str = "fold", scaling: str = "minmax_global"):
        pts = cohort.patients
        self.cohort = cohort
        # drop split ids that are not in the cohort (no RNA / no label), as main.py does
        self.train_ids = [c for c in train_ids if c in pts.index]
        self.test_ids = [c for c in test_ids if c in pts.index]
        self.dropped = (len(train_ids) - len(self.train_ids), len(test_ids) - len(self.test_ids))

        if bin_mode == "fold":
            ref = pts.loc[self.train_ids]
        elif bin_mode == "global":  # old main.py behaviour, kept for ablation S2
            ref = pts
        else:
            raise ValueError(bin_mode)
        self.bin_edges = compute_bin_edges(ref["time"], ref["event"], n_bins)
        self.bins = pd.Series(assign_bins(pts["time"], self.bin_edges), index=pts.index)

        self.scaler = RNAScaler(scaling).fit(cohort.rna.loc[self.train_ids])
        self.rna_scaled = self.scaler.transform(cohort.rna.loc[self.train_ids + self.test_ids])

        # column positions of each pathway's genes inside the scaled matrix
        col = {g: i for i, g in enumerate(self.rna_scaled.columns)}
        self.pathway_idx = [np.array([col[g] for g in genes], dtype=np.int64) for genes in cohort.pathway_genes]


class SurvDataset(Dataset):
    """Returns a dict per patient. `need_wsi=False` skips loading slide features
    (RNA-only models)."""

    def __init__(self, fold: FoldData, ids: list, features_dir: str | None, train: bool,
                 n_patches: int = 4096, need_wsi: bool = True, pad_to_n_patches: bool = True,
                 feature_cache: dict | None = None, clin_shuffle_seed: int | None = None,
                 aug: dict | None = None):
        self.fold, self.ids, self.features_dir = fold, list(ids), features_dir
        self.train, self.n_patches, self.need_wsi = train, n_patches, need_wsi
        self.pad = pad_to_n_patches
        self.cache = feature_cache  # optional dict case_id -> tensor (tests, small runs)
        self.aug = dict(aug or {}) if train else {}  # augmentations never touch test patients
        pts = fold.cohort.patients.loc[self.ids]
        self.time = pts["time"].values.astype(np.float32)
        self.censor = pts["censor"].values.astype(np.float32)
        self.bin = fold.bins.loc[self.ids].values.astype(np.int64)
        self.rna = torch.from_numpy(fold.rna_scaled.loc[self.ids].values.astype(np.float32))
        self.clin = pts[["age", "is_female", "stage", "grade"]].copy()
        if clin_shuffle_seed is not None:
            # E1.5 control: each patient gets another patient's clinical values (same split)
            perm = np.random.default_rng(clin_shuffle_seed).permutation(len(self.clin))
            self.clin = pd.DataFrame(self.clin.values[perm], index=self.clin.index, columns=self.clin.columns)

    def __len__(self):
        return len(self.ids)

    def sampler_weights(self) -> torch.DoubleTensor:
        """Same as main.py --weighted_sample: classes are (bin, censorship) pairs and each
        patient is weighted by N / size of its class."""
        cls = self.bin * 2 + self.censor.astype(np.int64)
        counts = np.bincount(cls, minlength=cls.max() + 1).astype(float)
        return torch.DoubleTensor(len(cls) / counts[cls])

    def _load_wsi(self, cid: str) -> torch.Tensor:
        if self.cache is not None and cid in self.cache:
            feats = self.cache[cid]
        else:
            slides = self.fold.cohort.slides[cid]
            if self.train:
                slides = select_slides(slides, self.aug.get("slide_drop_p", 0.0))
            parts = [torch.load(os.path.join(self.features_dir, f"{s}.pt"), map_location="cpu")
                     for s in slides]
            feats = torch.cat(parts, dim=0)
        feats = feats.float()
        if not self.train:
            return feats
        # training: a fresh random subset every time the patient is drawn, no duplicates
        n = feats.shape[0]
        k = min(n, self.n_patches)
        idx = np.sort(np.random.choice(n, k, replace=False))
        feats = feats[idx]
        if self.pad and k < self.n_patches:
            # main.py zero-pads small slides to n_patches and does not mask the padding
            feats = torch.cat([feats, torch.zeros(self.n_patches - k, feats.shape[1])], dim=0)
        return augment_bag(feats, self.aug.get("patch_mask_p", 0.0), self.aug.get("feat_noise_std", 0.0),
                           self.aug.get("feat_dropout_p", 0.0))

    def _partner(self, i):
        """A3: another training patient from the same (bin, censorship) class, or None."""
        if not self.train or self.aug.get("mixup_p", 0.0) <= 0 or np.random.random() >= self.aug["mixup_p"]:
            return None
        cls = self.bin * 2 + self.censor.astype(np.int64)
        same = np.flatnonzero(cls == cls[i])
        same = same[same != i]
        return int(np.random.choice(same)) if len(same) else None

    def _genes(self, i):
        return augment_genes(self.rna[i], self.aug.get("gene_dropout_p", 0.0), self.aug.get("rna_noise_std", 0.0))

    def __getitem__(self, i):
        cid = self.ids[i]
        x, t = self._genes(i), float(self.time[i])
        j = self._partner(i)
        lam = draw_lambda(self.aug.get("mixup_alpha", 0.4)) if j is not None else 1.0
        if j is not None:
            x = lam * x + (1.0 - lam) * self._genes(j)
            t = lam * t + (1.0 - lam) * float(self.time[j])
        pathways = mask_pathways([x[torch.from_numpy(ix)] for ix in self.fold.pathway_idx],
                                 self.aug.get("pathway_mask_p", 0.0))
        item = {
            "case_id": cid,
            "rna": x,                                                     # all genes (SNN)
            "pathways": pathways,                                         # SurvPath
            "bin": torch.tensor(self.bin[i]),                             # same class as the partner
            "time": torch.tensor(t, dtype=torch.float32),
            "censor": torch.tensor(self.censor[i]),
            "clinical": {k: float(v) for k, v in self.clin.iloc[i].items()},
        }
        if self.need_wsi:
            wsi = self._load_wsi(cid)
            item["wsi"] = mix_bags(wsi, self._load_wsi(self.ids[j]), lam) if j is not None else wsi
        return item


def collate_one(batch):
    """Batch size 1 (as in all our runs): add a batch dim to tensors, keep the rest."""
    assert len(batch) == 1, "survext training uses batch size 1"
    b = batch[0]
    out = {"case_id": [b["case_id"]], "clinical": [b["clinical"]]}
    out["rna"] = b["rna"].unsqueeze(0)
    out["pathways"] = b["pathways"]  # 1-D per pathway, as main.py feeds SurvPath
    for k in ("bin", "time", "censor"):
        out[k] = b[k].view(1)
    if "wsi" in b:
        out["wsi"] = b["wsi"].unsqueeze(0)
    return out


def make_loader(ds: SurvDataset, weighted: bool, num_workers: int = 0, generator=None):
    if ds.train:
        sampler = (WeightedRandomSampler(ds.sampler_weights(), len(ds), generator=generator)
                   if weighted else RandomSampler(ds, generator=generator))
    else:
        sampler = SequentialSampler(ds)
    return DataLoader(ds, batch_size=1, sampler=sampler, collate_fn=collate_one,
                      num_workers=num_workers, worker_init_fn=_seed_worker)


def _seed_worker(worker_id):
    seed = torch.initial_seed() % 2**32
    np.random.seed(seed)
