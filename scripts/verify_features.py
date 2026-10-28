"""Verify extracted tile features for one (cohort, encoder) pair against the repo's metadata
and SLURM logs, then append a report to docs/features_status.md.

Usage:
    python scripts/verify_features.py --cohort luad --encoder uni
    python scripts/verify_features.py --cohort blca --encoder ctranspath --dim 768
"""
import argparse
import glob
import os
from datetime import datetime, timezone

import torch

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def expected_slide_ids(cohort):
    import pandas as pd
    path = os.path.join(REPO_ROOT, "datasets_csv", "metadata", f"tcga_{cohort}.csv")
    df = pd.read_csv(path, usecols=["slide_id"])
    return sorted(s[: -len(".svs")] for s in df.slide_id.unique())


def log_issues(cohort, encoder):
    """Scan slurm_logs/<cohort>-<encoder>_*.out for 'skipped' and 'ERROR' lines."""
    pattern = os.path.join(REPO_ROOT, "slurm_logs", f"{cohort}-{encoder}_*.out")
    skipped, errors = [], []
    for log_path in sorted(glob.glob(pattern)):
        name = os.path.basename(log_path)
        with open(log_path) as f:
            for line in f:
                if "skipped" in line:
                    skipped.append(f"{name}: {line.strip()}")
                if "ERROR" in line:
                    errors.append(f"{name}: {line.strip()}")
    return pattern, skipped, errors


def check_tensor(path, dim=1024):
    """Return None if the file is a valid [N, dim] float tensor with no NaN/Inf, else an error string."""
    try:
        t = torch.load(path, map_location="cpu")
    except Exception as e:
        return f"failed to load: {type(e).__name__}: {e}"
    if t.ndim != 2 or t.shape[1] != dim:
        return f"unexpected shape {tuple(t.shape)}"
    if not t.is_floating_point():
        return f"unexpected dtype {t.dtype}"
    if torch.isnan(t).any():
        return "contains NaN"
    if torch.isinf(t).any():
        return "contains Inf"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True,
                    choices=["luad", "kirc", "ucec", "blca", "brca", "coadread", "hnsc", "stad"])
    ap.add_argument("--encoder", required=True, choices=["uni", "resnet50", "ctranspath"])
    ap.add_argument("--dim", type=int, default=1024, help="expected feature dimension (768 for ctranspath)")
    a = ap.parse_args()

    features_root = os.environ.get("FEATURES_ROOT", os.path.expandvars("$SCRATCH/idl_shared/features"))
    pt_dir = os.path.join(features_root, a.encoder, "pt_files")

    expected = expected_slide_ids(a.cohort)
    present, missing, bad = [], [], []
    for slide_id in expected:
        path = os.path.join(pt_dir, slide_id + ".pt")
        if not os.path.exists(path):
            missing.append(slide_id)
            continue
        err = check_tensor(path, a.dim)
        if err:
            bad.append((slide_id, err))
        else:
            present.append(slide_id)

    log_pattern, skipped, errors = log_issues(a.cohort, a.encoder)

    lines = []
    lines.append(f"## {a.cohort.upper()} / {a.encoder}")
    lines.append(f"_Checked {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}, "
                 f"features under `{pt_dir}`._")
    lines.append("")
    lines.append(f"- Expected slides (from `datasets_csv/metadata/tcga_{a.cohort}.csv`): {len(expected)}")
    lines.append(f"- Present, valid `.pt` files (`[N, {a.dim}]` float, no NaN/Inf): {len(present)}")
    lines.append(f"- Missing (no `.pt` file yet): {len(missing)}")
    lines.append(f"- Present but invalid (wrong shape/dtype/NaN/Inf): {len(bad)}")
    lines.append("")
    if missing:
        lines.append(f"**Missing slide_ids** ({len(missing)}):")
        for s in missing[:50]:
            lines.append(f"- {s}")
        if len(missing) > 50:
            lines.append(f"- ... and {len(missing) - 50} more")
        lines.append("")
    if bad:
        lines.append(f"**Invalid files** ({len(bad)}):")
        for s, err in bad:
            lines.append(f"- {s}: {err}")
        lines.append("")
    lines.append(f"**Log scan** (`{log_pattern}`):")
    lines.append(f"- `skipped` lines: {len(skipped)}")
    for s in skipped[:50]:
        lines.append(f"  - {s}")
    lines.append(f"- `ERROR` lines: {len(errors)}")
    for e in errors[:50]:
        lines.append(f"  - {e}")
    lines.append("")
    report = "\n".join(lines)

    out_path = os.path.join(REPO_ROOT, "docs", "features_status.md")
    header = "# Feature extraction verification\n\n"
    existing = ""
    if os.path.exists(out_path):
        with open(out_path) as f:
            existing = f.read()
        if existing.startswith(header):
            existing = existing[len(header):]
    with open(out_path, "w") as f:
        f.write(header + report + "\n\n" + existing)

    print(report)
    if missing or bad or errors:
        print(f"\n[verify_features] {a.cohort}/{a.encoder}: "
              f"{len(missing)} missing, {len(bad)} invalid, {len(errors)} ERROR log lines")


if __name__ == "__main__":
    main()
