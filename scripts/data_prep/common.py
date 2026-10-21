"""Shared helpers for scripts/data_prep/. Import, don't copy-paste, across the steps."""
import glob
import os

import pandas as pd

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MANIFEST_DIR = os.path.join(REPO_ROOT, "manifests")


def local_rna_index(cohort):
    """filename -> absolute local path, for every RNA .tsv under $RNA_ROOT for this
    cohort. One glob per cohort (not per file). Deliberately NOT persisted in any
    committed manifest -- $RNA_ROOT differs per person, so an absolute path baked into
    a git-tracked CSV would be both wrong for a teammate and a personal-path leak;
    re-derive it fresh in every script that needs it instead."""
    rna_root = os.environ.get("RNA_ROOT")
    if not rna_root:
        return {}
    paths = glob.glob(os.path.join(rna_root, f"tcga_{cohort}", "rna", "*", "*.tsv"))
    return {os.path.basename(p): p for p in paths}


def local_slide_index(cohort):
    """slide_id (filename) -> absolute local path, for every .svs under $SLIDES_ROOT
    for this cohort. Same portability reasoning as local_rna_index."""
    slides_root = os.environ.get("SLIDES_ROOT")
    if not slides_root:
        return {}
    paths = glob.glob(os.path.join(slides_root, f"tcga_{cohort}", "slides", "*", "*.svs"))
    return {os.path.basename(p): p for p in paths}

PLACEHOLDER_STRINGS = {
    "[not available]", "[not applicable]", "[discrepancy]", "[unknown]",
    "[not evaluated]", "nan", "na", "",
}


def clean_cdr_value(v):
    """TCGA-CDR uses bracketed placeholder strings for missing data; normalize all of
    them (and blanks) to None so downstream code can treat them uniformly as NA."""
    if v is None:
        return None
    s = str(v).strip()
    return None if s.lower() in PLACEHOLDER_STRINGS else v


def parse_aliquot_barcode(barcode):
    """TCGA aliquot barcode, e.g. TCGA-05-4244-01A-01R-A42H-07 ->
    project-tss-participant-sample+vial-portion+analyte-plate-center.
    Returns None for any part if the barcode doesn't have enough segments."""
    if not barcode or not isinstance(barcode, str):
        return None
    parts = barcode.split("-")
    if len(parts) < 6:
        return None
    sample_vial = parts[3]  # e.g. "01A"
    portion_analyte = parts[4]  # e.g. "01R"
    plate = parts[5]  # e.g. "A42H" or a numeric plate id depending on center
    return {
        "sample_type_code": sample_vial[:2],
        "vial": sample_vial[2:3] or "A",
        "portion": portion_analyte[:2],
        "analyte": portion_analyte[2:3] or "",
        "plate": plate,
    }


def read_star_counts(path, usecols=None):
    """Read a GDC STAR-Counts augmented gene counts TSV: skip the '# gene-model' comment
    line, drop the 4 summary rows (N_unmapped, N_multimapping, N_noFeature, N_ambiguous),
    return a DataFrame indexed by gene_id (Ensembl, with version suffix kept)."""
    df = pd.read_csv(path, sep="\t", skiprows=1, header=0, usecols=usecols)
    df = df[~df["gene_id"].str.startswith("N_")]
    return df.set_index("gene_id")


def mapped_reads(path):
    """Sum of 'unstranded' counts over actual genes (excludes the N_* summary rows) --
    used only as the final tie-breaker in duplicate-sample resolution, so this is a
    completeness proxy, not a claim about true alignment rate."""
    df = read_star_counts(path, usecols=["gene_id", "unstranded"])
    return int(df["unstranded"].sum())


def gencode_version(path):
    with open(path) as fh:
        first_line = fh.readline().strip()
    if first_line.startswith("# gene-model:"):
        return first_line.split(":", 1)[1].strip()
    return None


def pick_best_primary_tumor_file(candidates):
    """Fixed, written duplicate-resolution rule for a patient with more than one
    Primary Tumor RNA file (candidates: list of dicts with at least
    'aliquot_submitter_id' and 'local_path'). Returns (chosen_candidate, reason_str).

    Tiers, in order -- each only breaks ties left by the one before it:
      1. Lowest vial letter (A before B before C, ...) -- TCGA's first-collected vial.
      2. Among same vial, lowest (= latest) *numeric* plate id, only when every tied
         candidate's plate id is purely numeric -- TCGA plate ids are mostly assigned
         in increasing order over time, but several cohorts also use alphanumeric
         plate ids (e.g. "A277") that don't have a documented chronological ordering
         relative to numeric ones. Rather than guess an ordering for those, this tier
         is skipped whenever any tied candidate has a non-numeric plate id, and the
         decision falls through to tier 3 instead.
      3. Highest mapped-reads proxy (sum of STAR 'unstranded' gene counts) -- a
         completeness signal, computed from the actual file.
    Every decision is logged by the caller (see 05_build_rna_matrix.py) so it can be
    reviewed by hand.
    """
    parsed = [(c, parse_aliquot_barcode(c["aliquot_submitter_id"])) for c in candidates]
    if any(p is None for _, p in parsed):
        bad = [c["aliquot_submitter_id"] for c, p in parsed if p is None]
        raise ValueError(f"unparseable aliquot barcode(s): {bad}")

    min_vial = min(p["vial"] for _, p in parsed)
    tier1 = [(c, p) for c, p in parsed if p["vial"] == min_vial]
    if len(tier1) == 1:
        return tier1[0][0], f"unique lowest vial ({min_vial})"

    plates = [p["plate"] for _, p in tier1]
    if all(pl.isdigit() for pl in plates):
        best_plate = max(int(pl) for pl in plates)  # highest numeric plate id = latest
        tier2 = [(c, p) for c, p in tier1 if int(p["plate"]) == best_plate]
        plate_note = f"same vial ({min_vial}), latest (highest) numeric plate ({best_plate})"
    else:
        tier2 = tier1
        plate_note = f"same vial ({min_vial}), plate ids not all numeric ({sorted(set(plates))}) -- plate tier skipped"
    if len(tier2) == 1:
        return tier2[0][0], plate_note

    reads = [(c, mapped_reads(c["local_path"])) for c, _ in tier2]
    best = max(reads, key=lambda x: x[1])
    return best[0], f"{plate_note}; tie broken by most mapped reads ({best[1]})"
