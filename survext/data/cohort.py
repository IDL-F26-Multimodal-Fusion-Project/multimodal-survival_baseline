"""Load one cohort (patients, RNA, pathways, clinical) and one fold split.

Everything is keyed by case_id, so slide, RNA, clinical data and label can never be
paired with the wrong patient (the bug that --fix_omics_alignment fixes in main.py).
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

# Default file locations, relative to the repo root (same files main.py uses).
LABEL_FILES = {
    "luad": "datasets_csv/metadata/tcga_luad_available.csv",  # 9 slides without features removed
    "kirc": "datasets_csv/metadata/tcga_kirc.csv",
    "ucec": "datasets_csv/metadata/tcga_ucec.csv",
}


def default_paths(cohort: str, pathway_set: str = "hallmarks") -> dict:
    return {
        "label_file": LABEL_FILES.get(cohort, f"datasets_csv/metadata/tcga_{cohort}.csv"),
        "rna_file": f"datasets_csv/raw_rna_data/{pathway_set}/{cohort}/rna_clean.csv",
        "signatures_file": f"datasets_csv/metadata/{pathway_set}_signatures.csv",
        "clinical_file": f"datasets_csv/clinical_data/tcga_{cohort}_clinical.csv",
        "split_dir": f"splits/5foldcv/tcga_{cohort}",
    }


STAGE_CODES = {"I": 0, "II": 1, "III": 2, "IV": 3}  # 4 = unknown
GRADE_CODES = {"G1": 0, "G2": 1, "G3": 2, "G4": 3, "HIGH GRADE": 2}  # 4 = unknown (GX, NaN)


def stage_code(s) -> int:
    """'Stage IIIA' -> 2 (III). Missing or unparseable -> 4 (unknown)."""
    if not isinstance(s, str):
        return 4
    s = s.upper().replace("STAGE", "").strip()
    roman = "".join(ch for ch in s if ch in "IV")
    return STAGE_CODES.get(roman, 4)


def grade_code(g) -> int:
    if not isinstance(g, str):
        return 4
    return GRADE_CODES.get(g.strip().upper(), 4)


@dataclass
class Cohort:
    name: str
    patients: pd.DataFrame          # one row per patient, index = case_id
    rna: pd.DataFrame               # log2 expression, index = case_id, columns = genes
    pathway_names: list
    pathway_genes: list             # list of gene lists, one per pathway (sorted)
    slides: dict = field(default_factory=dict)  # case_id -> list of slide stems

    @property
    def omic_sizes(self):
        return [len(g) for g in self.pathway_genes]


def load_cohort(cohort: str, root: str = ".", label_col: str = "survival_months",
                censor_col: str = "censorship", pathway_set: str = "hallmarks",
                paths: dict | None = None) -> Cohort:
    p = default_paths(cohort, pathway_set)
    if paths:
        p.update({k: v for k, v in paths.items() if v})
    j = lambda f: f if os.path.isabs(f) else os.path.join(root, f)

    labels = pd.read_csv(j(p["label_file"]), low_memory=False)
    rna = pd.read_csv(j(p["rna_file"]), index_col=0)
    rna = rna[~rna.index.duplicated(keep="first")]

    # one row per slide in the label file -> group slides per patient
    slides = {}
    for cid, sid in zip(labels["case_id"], labels["slide_id"]):
        stem = str(sid)
        if stem.endswith(".svs"):
            stem = stem[:-4]
        slides.setdefault(cid, []).append(stem)

    pat = labels.drop_duplicates("case_id").set_index("case_id")
    pat = pat[pat.index.isin(rna.index)]  # same rule as main.py: patients need RNA
    out = pd.DataFrame(index=pat.index)
    out["time"] = pat[label_col].astype(float)
    out["censor"] = pat[censor_col].astype(float)       # 1 = censored, 0 = death observed
    out["event"] = 1.0 - out["censor"]
    out["site"] = pat["site"].astype(str) if "site" in pat else [c[5:7] for c in pat.index]
    out["age"] = pat["age"].astype(float) if "age" in pat else np.nan
    out["is_female"] = pat["is_female"].astype(float) if "is_female" in pat else np.nan

    clin_path = j(p["clinical_file"])
    if os.path.exists(clin_path):
        clin = pd.read_csv(clin_path).drop_duplicates("case_id").set_index("case_id")
        out["stage"] = [stage_code(clin["stage"].get(c)) if "stage" in clin else 4 for c in out.index]
        out["grade"] = [grade_code(clin["grade"].get(c)) if "grade" in clin else 4 for c in out.index]
    else:
        out["stage"], out["grade"] = 4, 4

    sig = pd.read_csv(j(p["signatures_file"]))
    genes = set(rna.columns)
    names, gene_lists = [], []
    for col in sig.columns:
        g = sorted(set(sig[col].dropna()) & genes)  # same rule as dataset_survival._setup_survpath
        names.append(col)
        gene_lists.append(g)

    rna = rna.loc[out.index]
    return Cohort(cohort, out, rna, names, gene_lists, {c: slides[c] for c in out.index})


def load_split(split_dir: str, fold: int, root: str = ".") -> tuple[list, list]:
    """Return (train case_ids, test case_ids) for one fold. The CSV column 'val' is the
    held-out test fold (there is no separate validation set in these splits)."""
    path = os.path.join(root, split_dir, f"splits_{fold}.csv")
    df = pd.read_csv(path)
    return df["train"].dropna().tolist(), df["val"].dropna().tolist()


def inner_validation_split(train_ids: list, sites: pd.Series, frac: float = 0.1,
                           seed: int = 0) -> tuple[list, list]:
    """Carve a validation set out of the training patients, holding out whole hospitals
    (like the outer folds) so it can be used for choosing rates without touching the
    test fold. Picks random hospitals until about `frac` of patients are held out."""
    rng = np.random.default_rng(seed)
    s = sites.loc[train_ids]
    order = rng.permutation(sorted(s.unique()))
    target, val_sites, n = frac * len(train_ids), [], 0
    for site in order:
        if n >= target:
            break
        val_sites.append(site)
        n += int((s == site).sum())
    val = [c for c in train_ids if s[c] in val_sites]
    tr = [c for c in train_ids if s[c] not in val_sites]
    return tr, val
