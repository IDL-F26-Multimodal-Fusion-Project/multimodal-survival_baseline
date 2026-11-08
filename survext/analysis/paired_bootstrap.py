"""Paired patient bootstrap for every comparison: 95% CI of the c-index difference.

    python -m survext.analysis.paired_bootstrap --out baseline_results/final

Cross-validation (config A vs reference B, one cohort): in each of n_boot resamples, the test
patients of every fold are drawn with replacement (one draw per fold, shared by both models and
all seeds), each model's Harrell c-index is computed per (seed, fold) on that draw, and the
difference A - B is averaged over folds and seeds. Deterministic models (Cox, one run per fold)
are paired with every seed of the other model. The point estimate is the same average on the
observed patients. Patients are matched by case_id; only patients present for both models count.

CPTAC (external): each model's 3 seeds are combined (mean of risk ranks), CPTAC patients are
resampled with replacement, and the difference of the two ensembles' c-index is computed.

Reported: delta, 95% percentile CI, and p_boot = 2 x the share of resamples on the other side
of zero (capped at 1). With 1,000 resamples the smallest non-zero p_boot is 0.002.

The c-index on a resample is computed from resample counts w: over comparable pairs (i died
before j's time, or at the same time as a censored j, as in sksurv), concordance = sum w_i w_j [r_i > r_j] (+ 0.5 for tied risk) / sum w_i w_j. Pairs
of a patient with its own copies are never comparable. This equals Harrell's c-index of the
resampled data set (tested against sksurv in tests/test_survext.py).
"""
from __future__ import annotations

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

# (config, reference) pairs compared within TCGA CV, per cohort where both exist
CV_PAIRS = [
    ("B1", "R0"), ("B2", "R0"), ("B2h", "R0"), ("B3", "R0"), ("B4", "R0"), ("B5", "B4"),
    ("B1", "B3"), ("B2h", "B3"), ("F", "B3"), ("F", "B1"), ("B3", "B1"), ("B2h", "B1"),
    ("E1.1", "R0"), ("E1.2", "R0"), ("E1.3", "R0"), ("E1.4a", "R0"), ("E1.4b", "R0"), ("E1.5", "E1.1"),
    ("E2.1", "R0"), ("E2.2", "R0"), ("E2.3", "R0"), ("E2.4", "R0"),
    ("E3.1", "R0"), ("E3.2", "R0"), ("E3.5a", "R0"), ("E3.5b", "R0"), ("E3.5c", "E3.5a"), ("E3.5d", "E3.5b"),
    ("A1.1", "R0"), ("A1.2", "R0"), ("A1.3", "R0"), ("A1.4", "R0"), ("A1.5", "R0"),
    ("A2.1", "R0"), ("A2.2", "R0"), ("A2.3", "R0"), ("A2.4", "R0"), ("A2.5", "R0"), ("A3.1", "R0"),
    ("A4.1", "R0"), ("A4.2", "F"), ("A4.2", "A4.1"),
    ("D1", "R0"), ("D2", "R0"), ("D3a", "B3"), ("D3a", "R0"), ("D3b", "B4"), ("D4a", "R0"), ("D4b", "R0"),
    ("D5a", "R0"), ("D5b", "R0"), ("D6", "R0"), ("D_IV", "R0"), ("D_ES", "D_IV"), ("S2_global_bins", "R0"),
    ("F", "R0"), ("D1c", "R0"), ("B5c", "B4"), ("Fc", "F"), ("D1c", "D1"),
    ("Fc", "B1"), ("Fc", "B3"), ("Fc", "R0"),
]
EXT_PAIRS = [("F", "R0"), ("F", "B1"), ("F", "B3"), ("B3", "B1"), ("B2h", "B1"), ("R0", "B1"), ("B4", "B1"),
             ("A4.1", "R0"), ("A4.2", "F"), ("A4.2", "B1"), ("B5", "B4"), ("D1", "R0"), ("Fc", "F"), ("D1c", "R0"),
             ("Fc", "B1"), ("Fc", "R0"), ("B5c", "B4"), ("B5c", "B1"), ("D1c", "B1")]


def pair_matrices(time, event, risk):
    """Comparable-pair indicator P and concordance C (1, 0.5 for tied risk) for one model."""
    t, e, r = (np.asarray(x, dtype=float) for x in (time, event, risk))
    # Harrell (as sksurv): i died before j's time, or at the same time as a censored j
    comp = (e[:, None] == 1) & ((t[:, None] < t[None, :]) | ((t[:, None] == t[None, :]) & (e[None, :] == 0)))
    conc = np.where(r[:, None] > r[None, :], 1.0, np.where(r[:, None] == r[None, :], 0.5, 0.0))
    return comp.astype(float), comp * conc


def weighted_cindex(P, C, W):
    """W [B, n] resample counts -> [B] c-index (exact for the resampled data set)."""
    num = np.einsum("bi,ij,bj->b", W, C, W)
    den = np.einsum("bi,ij,bj->b", W, P, W)
    return num / np.where(den > 0, den, np.nan)


def load_preds(results_root, cfg, cohort):
    out = {}
    for p in glob.glob(os.path.join(results_root, "survext", cfg, cohort, "seed*", "fold*", "predictions.csv")):
        s = int(p.split("/seed")[1].split("/")[0])
        k = int(p.split("/fold")[1].split("/")[0])
        out[(s, k)] = pd.read_csv(p).set_index("case_id")
    return out


def cv_compare(results_root, a, b, cohort, n_boot, rng):
    pa, pb = load_preds(results_root, a, cohort), load_preds(results_root, b, cohort)
    if not pa or not pb:
        return None
    seeds_a = sorted({s for s, _ in pa}); seeds_b = sorted({s for s, _ in pb})
    seeds = sorted(set(seeds_a) | set(seeds_b))
    folds = sorted({k for _, k in pa} & {k for _, k in pb})
    if len(folds) < 5:
        return None
    pick = lambda d, s, k, seeds_m: d.get((s, k)) if len(seeds_m) > 1 else d.get((seeds_m[0], k))  # noqa: E731
    deltas_obs, deltas_boot = [], np.zeros(n_boot)
    n_terms = 0
    for k in folds:
        ref_ids = None
        runs = []
        for s in seeds:
            da, db = pick(pa, s, k, seeds_a), pick(pb, s, k, seeds_b)
            if da is None or db is None:
                continue
            ids = da.index.intersection(db.index)
            ref_ids = ids if ref_ids is None else ref_ids.intersection(ids)
            runs.append((da, db))
        if not runs:
            continue
        ids = list(ref_ids)
        n = len(ids)
        W = rng.multinomial(n, np.ones(n) / n, size=n_boot).astype(float)  # one draw per fold, shared
        for da, db in runs:
            Pa, Ca = pair_matrices(da.loc[ids, "time"], da.loc[ids, "event"], da.loc[ids, "risk"])
            Pb, Cb = pair_matrices(db.loc[ids, "time"], db.loc[ids, "event"], db.loc[ids, "risk"])
            ones = np.ones((1, n))
            deltas_obs.append(float(weighted_cindex(Pa, Ca, ones)[0] - weighted_cindex(Pb, Cb, ones)[0]))
            deltas_boot += weighted_cindex(Pa, Ca, W) - weighted_cindex(Pb, Cb, W)
            n_terms += 1
    if n_terms == 0:
        return None
    deltas_boot /= n_terms
    return summarise(a, b, cohort, "cv", float(np.mean(deltas_obs)), deltas_boot, n_terms)


def ext_ensemble(results_root, cfg, test):
    preds = [pd.read_csv(p).set_index("case_id")
             for p in sorted(glob.glob(os.path.join(results_root, "external_scores", cfg, test, "seed*", "predictions.csv")))]
    if not preds:
        return None
    risk = sum(p["risk"].rank(pct=True) for p in preds) / len(preds)
    return preds[0][["time", "event"]].assign(risk=risk)


def ext_compare(results_root, a, b, test, n_boot, rng):
    ea, eb = ext_ensemble(results_root, a, test), ext_ensemble(results_root, b, test)
    if ea is None or eb is None:
        return None
    ids = list(ea.index.intersection(eb.index))
    n = len(ids)
    W = rng.multinomial(n, np.ones(n) / n, size=n_boot).astype(float)
    Pa, Ca = pair_matrices(ea.loc[ids, "time"], ea.loc[ids, "event"], ea.loc[ids, "risk"])
    Pb, Cb = pair_matrices(eb.loc[ids, "time"], eb.loc[ids, "event"], eb.loc[ids, "risk"])
    ones = np.ones((1, n))
    obs = float(weighted_cindex(Pa, Ca, ones)[0] - weighted_cindex(Pb, Cb, ones)[0])
    return summarise(a, b, test, "cptac", obs, weighted_cindex(Pa, Ca, W) - weighted_cindex(Pb, Cb, W), n)


def summarise(a, b, where, kind, obs, boot, n):
    boot = boot[np.isfinite(boot)]
    lo, hi = np.percentile(boot, [2.5, 97.5])
    side = np.mean(boot <= 0) if obs > 0 else np.mean(boot >= 0)
    return {"kind": kind, "config_id": a, "ref": b, "cohort": where, "delta": obs, "ci_low": float(lo),
            "ci_high": float(hi), "p_boot": float(min(1.0, 2 * side)), "n_terms_or_patients": n, "n_boot": len(boot)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--n_boot", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    rng = np.random.default_rng(a.seed)
    rows = []
    for x, y in CV_PAIRS:
        for c in ("luad", "kirc", "ucec"):
            r = cv_compare(a.results_root, x, y, c, a.n_boot, rng)
            if r:
                rows.append(r)
                print(f"cv {x} vs {y} {c}: {r['delta']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}] p={r['p_boot']:.3f}", flush=True)
    for x, y in EXT_PAIRS:
        for t in ("luad_to_cptac_luad", "kirc_to_cptac_ccrcc", "ucec_to_cptac_ucec"):
            r = ext_compare(a.results_root, x, y, t, a.n_boot, rng)
            if r:
                rows.append(r)
                print(f"cptac {x} vs {y} {t}: {r['delta']:+.3f} [{r['ci_low']:+.3f}, {r['ci_high']:+.3f}] p={r['p_boot']:.3f}", flush=True)
    os.makedirs(a.out, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(a.out, "paired_bootstrap.csv"), index=False)
    print(f"{len(rows)} comparisons -> {a.out}/paired_bootstrap.csv")


if __name__ == "__main__":
    main()
