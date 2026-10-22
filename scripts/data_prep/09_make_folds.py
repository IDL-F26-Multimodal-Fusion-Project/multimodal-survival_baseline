"""5-fold CV splits for luad/kirc/ucec: site-held-out (the folds every training run
needs) and random (for the random-split ablation).

Reads manifests/patient_table_v1.csv's in_final_cohort rows for each cohort (cross-
checked against datasets_csv/metadata/tcga_<c>.csv), and writes:
  - splits/5foldcv/tcga_<c>/splits_{0..4}.csv -- a deterministic greedy, death-balancing
    assignment of whole sites to folds (see make_site_held_out_folds). No site is ever
    split across train/val within a fold.
  - splits/5foldcv_random/tcga_<c>/splits_{0..4}.csv -- StratifiedKFold(n_splits=5,
    shuffle=True, random_state=1) on os_event, no grouping. Unaffected by the greedy
    change above.
Both in the existing blca/.../stad CSV format exactly (`train`, `val` columns of
case_id, val NaN-padded to train's length) so datasets/dataset_survival.py's
return_splits loads them unchanged.

An earlier version used StratifiedGroupKFold(groups=site, y=os_event) for the
site-held-out folds. Replaced: StratifiedGroupKFold balances event *rate* per fold, not
fold *size* -- with a handful of sites dominating patient counts (e.g. KIRC's BP=139,
B0=105 of 508 patients), it packed one KIRC fold down to 4 patients and 0 deaths, an
undefined c-index. The greedy assignment below balances death *count* directly, which
is what the eventual c-index precision actually depends on.

Fails loudly (AssertionError) if: a site is shared between train/val in a site-held-out
fold; a final-cohort patient isn't in val exactly once and train exactly 4 times across
the 5 folds of a split set; a patient outside the final cohort appears anywhere. Also
requires every site-held-out fold to have >=10% of the cohort's patients and >=10 deaths
in val; a cohort that can't meet this prints its (single, deterministic) greedy
assignment and its per-fold table, and is skipped -- no 5foldcv files are written for it
-- rather than silently shipping a degenerate fold.

Also writes docs/folds.md: per cohort, per fold, val patients/deaths/sites and the
death share, flagging any fold with <15 val deaths (noisier c-index than the >=10
hard minimum, but still worth flagging). docs/folds.md is always regenerated from
whatever split CSVs exist on disk (not just the cohorts this run processed), so running
on a subset of cohorts (e.g. just luad, to unblock training before kirc/ucec are done)
still produces a complete, consistent doc for what's actually been generated so far.

Usage (from repo root):
    source scripts/narval/env.sh
    python scripts/data_prep/09_make_folds.py            # all of luad kirc ucec
    python scripts/data_prep/09_make_folds.py luad        # just luad
"""
import os
import sys

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import MANIFEST_DIR, REPO_ROOT  # noqa: E402

COHORTS = ["luad", "kirc", "ucec"]
N_SPLITS = 5
SEED = 1
MIN_VAL_DEATHS = 15  # docs/folds.md warning threshold (softer than the hard minimum below)
MIN_FOLD_PATIENT_SHARE = 0.10
MIN_FOLD_DEATHS = 10


def load_cohort_patients(cohort, patient_table):
    cohort_df = patient_table[(patient_table["cohort"] == cohort) & (patient_table["in_final_cohort"])].copy()
    cohort_df = cohort_df.sort_values("case_id").reset_index(drop=True)

    meta_path = os.path.join(REPO_ROOT, "datasets_csv", "metadata", f"tcga_{cohort}.csv")
    meta = pd.read_csv(meta_path)
    table_case_ids = set(cohort_df["case_id"])
    meta_case_ids = set(meta["case_id"])
    assert table_case_ids == meta_case_ids, (
        f"{cohort}: in_final_cohort case_ids in patient_table_v1.csv don't match "
        f"datasets_csv/metadata/tcga_{cohort}.csv -- "
        f"in table not metadata: {sorted(table_case_ids - meta_case_ids)[:5]}, "
        f"in metadata not table: {sorted(meta_case_ids - table_case_ids)[:5]}"
    )
    return cohort_df


def write_fold_csv(path, train_ids, val_ids):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    df = pd.DataFrame({
        "train": pd.Series(sorted(train_ids)),
        "val": pd.Series(sorted(val_ids)),
    })
    df.to_csv(path)


def greedy_site_assignment(cohort_df):
    """Deterministic greedy: sort whole sites by (deaths desc, patients desc, site code
    asc), then drop each site into the fold currently lowest on (deaths, patients,
    fold index). Returns per-fold index lists (into cohort_df) and a per-fold
    (n_patients, n_deaths, n_sites, share) stats table."""
    case_ids = cohort_df["case_id"].to_numpy()
    sites = cohort_df["site"].to_numpy()
    y = cohort_df["os_event"].to_numpy()
    n_total = len(case_ids)

    site_to_indices = {}
    for i, s in enumerate(sites):
        site_to_indices.setdefault(s, []).append(i)

    site_order = sorted(
        site_to_indices,
        key=lambda s: (-int(y[site_to_indices[s]].sum()), -len(site_to_indices[s]), s),
    )

    fold_indices = [[] for _ in range(N_SPLITS)]
    fold_deaths = [0] * N_SPLITS
    fold_patients = [0] * N_SPLITS

    for site in site_order:
        idxs = site_to_indices[site]
        n_deaths = int(y[idxs].sum())
        n_patients = len(idxs)
        best_fold = min(range(N_SPLITS), key=lambda f: (fold_deaths[f], fold_patients[f], f))
        fold_indices[best_fold].extend(idxs)
        fold_deaths[best_fold] += n_deaths
        fold_patients[best_fold] += n_patients

    stats = [
        (fold_patients[i], fold_deaths[i], len({sites[j] for j in fold_indices[i]}),
         fold_patients[i] / n_total if n_total else 0.0)
        for i in range(N_SPLITS)
    ]
    return fold_indices, stats


def print_fold_table(cohort, stats):
    print(f"{cohort}: greedy site-held-out assignment (fold, val patients, val deaths, val sites, share):")
    for i, (n_patients, n_deaths, n_sites, share) in enumerate(stats):
        print(f"  fold {i}: {n_patients:>4} patients, {n_deaths:>4} deaths, {n_sites:>3} sites, {share:>6.1%}")


def make_site_held_out_folds(cohort, cohort_df):
    case_ids = cohort_df["case_id"].to_numpy()
    sites = cohort_df["site"].to_numpy()
    n_total = len(case_ids)

    fold_indices, stats = greedy_site_assignment(cohort_df)

    below_threshold = [
        i for i, (n_patients, n_deaths, _, _) in enumerate(stats)
        if n_patients < MIN_FOLD_PATIENT_SHARE * n_total or n_deaths < MIN_FOLD_DEATHS
    ]
    if below_threshold:
        print(f"{cohort}: fold(s) {below_threshold} fail the minimum "
              f">={MIN_FOLD_PATIENT_SHARE:.0%} patients / >={MIN_FOLD_DEATHS} deaths thresholds "
              f"-- not writing splits/5foldcv/tcga_{cohort}/. Best (only) greedy assignment found:")
        print_fold_table(cohort, stats)
        return None

    all_idx = set(range(n_total))
    folds = []
    out_dir = os.path.join(REPO_ROOT, "splits", "5foldcv", f"tcga_{cohort}")
    for i in range(N_SPLITS):
        val_idx = np.array(sorted(fold_indices[i]))
        train_idx = np.array(sorted(all_idx - set(fold_indices[i])))
        folds.append((train_idx, val_idx))

        write_fold_csv(os.path.join(out_dir, f"splits_{i}.csv"),
                        case_ids[train_idx].tolist(), case_ids[val_idx].tolist())

        shared = set(sites[train_idx]) & set(sites[val_idx])
        assert not shared, f"{cohort} 5foldcv fold {i}: site(s) {shared} appear in both train and val"

    print_fold_table(cohort, stats)
    return folds


def make_random_folds(cohort, cohort_df):
    case_ids = cohort_df["case_id"].to_numpy()
    y = cohort_df["os_event"].to_numpy()

    skf = StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED)
    folds = list(skf.split(case_ids, y))

    out_dir = os.path.join(REPO_ROOT, "splits", "5foldcv_random", f"tcga_{cohort}")
    for i, (train_idx, val_idx) in enumerate(folds):
        write_fold_csv(os.path.join(out_dir, f"splits_{i}.csv"),
                        case_ids[train_idx].tolist(), case_ids[val_idx].tolist())

    return folds


def check_coverage(cohort, label, case_ids, folds):
    val_count = {c: 0 for c in case_ids}
    train_count = {c: 0 for c in case_ids}
    for train_idx, val_idx in folds:
        for i in train_idx:
            train_count[case_ids[i]] += 1
        for i in val_idx:
            val_count[case_ids[i]] += 1

    bad_val = {c: v for c, v in val_count.items() if v != 1}
    bad_train = {c: v for c, v in train_count.items() if v != N_SPLITS - 1}
    assert not bad_val, f"{cohort} {label}: patients not in val exactly once: {list(bad_val.items())[:5]}"
    assert not bad_train, (
        f"{cohort} {label}: patients not in train exactly {N_SPLITS - 1} times: {list(bad_train.items())[:5]}"
    )


def check_no_outsiders(cohort, label, split_dir, final_ids):
    for i in range(N_SPLITS):
        path = os.path.join(REPO_ROOT, "splits", split_dir, f"tcga_{cohort}", f"splits_{i}.csv")
        df = pd.read_csv(path, index_col=0)
        all_ids = set(df["train"].dropna()) | set(df["val"].dropna())
        outsiders = all_ids - final_ids
        assert not outsiders, f"{cohort} {label} fold {i}: non-final-cohort patient(s): {sorted(outsiders)[:5]}"


def fold_stats_from_disk(cohort, patient_table):
    """Recompute val-set stats straight from the split CSVs on disk (rather than the
    in-memory fold indices), so docs/folds.md can be rebuilt for cohorts this run
    didn't itself (re)generate."""
    lookup = patient_table[(patient_table["cohort"] == cohort) & (patient_table["in_final_cohort"])]
    lookup = lookup.set_index("case_id")

    rows = []
    for i in range(N_SPLITS):
        path = os.path.join(REPO_ROOT, "splits", "5foldcv", f"tcga_{cohort}", f"splits_{i}.csv")
        df = pd.read_csv(path, index_col=0)
        val_ids = df["val"].dropna().tolist()
        sub = lookup.loc[val_ids]
        n_patients = len(val_ids)
        n_deaths = int(sub["os_event"].sum())
        n_sites = sub["site"].nunique()
        share_deaths = n_deaths / n_patients if n_patients else 0.0
        rows.append((n_patients, n_deaths, n_sites, share_deaths))
    return rows


def discover_cohorts_on_disk():
    return [c for c in COHORTS if os.path.isdir(os.path.join(REPO_ROOT, "splits", "5foldcv", f"tcga_{c}"))]


def write_folds_doc(stats_by_cohort):
    lines = [
        "# docs/folds.md: 5-fold CV split composition",
        "",
        "Site-held-out folds (`splits/5foldcv/`): a deterministic **greedy, "
        "death-balancing** assignment of whole sites to folds. Sites are sorted by "
        "(deaths descending, patients descending, site code ascending); each site is "
        "then dropped whole into the fold currently lowest on (deaths, patients, fold "
        "index). No site is ever split across train/val, and every fold must end up "
        f"with >={MIN_FOLD_PATIENT_SHARE:.0%} of the cohort's patients and "
        f">={MIN_FOLD_DEATHS} deaths in val, or the cohort is skipped entirely rather "
        "than shipping a degenerate fold.\n\n"
        "An earlier version used `StratifiedGroupKFold(groups=site, y=os_event)`, "
        "replaced because it balances event *rate* per fold, not fold *size* or "
        "*count* -- with a few sites dominating patient counts (e.g. KIRC's BP=139, "
        "B0=105 of 508 patients), it packed one KIRC fold down to 4 patients and 0 "
        "deaths, an undefined c-index. Greedily balancing death count directly avoids "
        "that. Per-fold val-set composition:",
    ]
    flagged = []
    for cohort, rows in stats_by_cohort.items():
        lines.append(f"\n## tcga_{cohort}\n")
        lines.append("| fold | val patients | val deaths | val sites | death share |")
        lines.append("|---|---|---|---|---|")
        for i, (n_patients, n_deaths, n_sites, share) in enumerate(rows):
            flag = " ⚠️ <15 deaths" if n_deaths < MIN_VAL_DEATHS else ""
            lines.append(f"| {i} | {n_patients} | {n_deaths} | {n_sites} | {share:.1%}{flag} |")
            if n_deaths < MIN_VAL_DEATHS:
                flagged.append(f"tcga_{cohort} fold {i} ({n_deaths} deaths)")

    lines.append("\n## Folds flagged for a noisy c-index (<15 deaths in val)\n")
    lines += [f"- {f}" for f in flagged] if flagged else ["None."]

    doc_path = os.path.join(REPO_ROOT, "docs", "folds.md")
    with open(doc_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return doc_path


def main():
    cohorts_to_run = sys.argv[1:] if len(sys.argv) > 1 else COHORTS
    unknown = set(cohorts_to_run) - set(COHORTS)
    assert not unknown, f"unknown cohort(s): {unknown}, expected a subset of {COHORTS}"

    patient_table = pd.read_csv(os.path.join(MANIFEST_DIR, "patient_table_v1.csv"))

    for cohort in cohorts_to_run:
        cohort_df = load_cohort_patients(cohort, patient_table)
        case_ids = cohort_df["case_id"].to_numpy()
        final_ids = set(case_ids)

        site_folds = make_site_held_out_folds(cohort, cohort_df)
        if site_folds is not None:
            check_coverage(cohort, "5foldcv", case_ids, site_folds)
            check_no_outsiders(cohort, "5foldcv", "5foldcv", final_ids)

        random_folds = make_random_folds(cohort, cohort_df)
        check_coverage(cohort, "5foldcv_random", case_ids, random_folds)
        check_no_outsiders(cohort, "5foldcv_random", "5foldcv_random", final_ids)

        if site_folds is not None:
            print(f"{cohort}: wrote 5 site-held-out + 5 random folds for {len(cohort_df)} patients; all checks passed")
        else:
            print(f"{cohort}: wrote 5 random folds only ({len(cohort_df)} patients); "
                  f"site-held-out folds skipped, see table above")

    stats_by_cohort = {c: fold_stats_from_disk(c, patient_table) for c in discover_cohorts_on_disk()}
    doc_path = write_folds_doc(stats_by_cohort)
    print(f"wrote {doc_path} (covering: {list(stats_by_cohort)})")


if __name__ == "__main__":
    main()
