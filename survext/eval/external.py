"""External test on CPTAC: train on every TCGA patient, score once on the matching CPTAC cohort.

    python -m survext.eval.external --configs configs/ablations/R0.yaml --tcga luad --seeds 1 2 3 \
        --cptac_features $SCRATCH/indl_project/cptac_features/uni/pt_files
    python -m survext.eval.external --cox B1 B2h --tcga luad

Deep models: survext.train.train_survival.run(fold=-1) trains on all TCGA patients (same
recipe, epochs and seed as the CV runs) and saves model.pt + fold_state.pt (RNA scaler,
bin edges); this module then builds the CPTAC cohort in exactly the TCGA form and scores it.
Cox models (B1, B1ns, B2h) are refit on all TCGA patients with the same feature rules.

CPTAC cohort (scripts/cptac/build_rna_matrix.py, make_slide_list.py, manifests/cptac):
  patients with valid survival (os_days >= 0), RNA and at least one embedded tumour slide;
  months = days / 30 and censorship = 1 - event as for TCGA; stage / grade coded with
  survext.data.cohort's rules; LUAD grade set to unknown (TCGA-LUAD has no grade, so the
  models never saw it). Site is "CPTAC" for everyone.
Metrics: survext.eval.metrics.evaluate (TCGA follow-up as the censoring reference) and a
1,000-sample bootstrap 95% CI of the c-index. Output:
  $RESULTS_ROOT/external_scores/<config_id>/<tcga>_to_cptac_<cptac>/seed<s>/{metrics.json, predictions.csv}
CPTAC features default to $RESULTS_ROOT/../cptac_features/<encoder>/pt_files.
"""
from __future__ import annotations

import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
import torch

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.data.bins import assign_bins  # noqa: E402
from survext.data.cohort import Cohort, grade_code, load_cohort, stage_code  # noqa: E402
from survext.data.dataset import SurvDataset, make_loader  # noqa: E402
from survext.eval.metrics import evaluate, hazards_to_survival  # noqa: E402
from survext.eval.stats import bootstrap_cindex  # noqa: E402
from survext.models.factory import EXT_KEYS, NEEDS_WSI, build_model  # noqa: E402
from survext.train.train_survival import predict, run  # noqa: E402
from survext.utils.run import load_config, write_record  # noqa: E402

CPTAC_FOR = {"luad": "luad", "kirc": "ccrcc", "ucec": "ucec"}
MANIFESTS = os.path.join(REPO, "manifests", "cptac")


def cptac_root(cptac: str) -> str:
    return os.path.join(os.environ.get("CPTAC_ROOT", os.path.join(os.environ["SCRATCH"], "cptac")), cptac)


def load_cptac(tcga: str, tcga_cohort: Cohort, features_dir: str | None) -> Cohort:
    cptac = CPTAC_FOR[tcga]
    root = cptac_root(cptac)
    clin = pd.read_csv(os.path.join(MANIFESTS, f"cptac_clinical_{cptac}.csv")).drop_duplicates("case_id")
    clin = clin[clin["valid_os_days"].astype(bool) & (clin["os_days"] >= 0)].set_index("case_id")
    rna = pd.read_csv(os.path.join(root, "rna_hallmarks.csv"), index_col=0)[list(tcga_cohort.rna.columns)]
    slides = {}
    sl = pd.read_csv(os.path.join(root, "slide_list.csv"))
    for cid, sid in zip(sl["case_id"], sl["slide_id"]):
        if features_dir is None or os.path.exists(os.path.join(features_dir, f"{sid}.pt")):
            slides.setdefault(cid, []).append(sid)
    ids = [c for c in clin.index if c in rna.index and (features_dir is None or c in slides)]
    c = clin.loc[ids]
    pts = pd.DataFrame(index=pd.Index(ids, name="case_id"))
    pts["time"] = c["os_days"].astype(float) / 30.0
    pts["event"] = c["event"].astype(float)
    pts["censor"] = 1.0 - pts["event"]
    pts["site"] = "CPTAC"
    pts["age"] = c["age_years"].astype(float)
    pts["is_female"] = (c["sex"].astype(str).str.lower() == "female").astype(float)
    pts["stage"] = [stage_code(s) for s in c["stage"]]
    pts["grade"] = 4 if tcga == "luad" else [grade_code(g) for g in c["grade"]]
    return Cohort(f"cptac_{cptac}", pts, rna.loc[ids], tcga_cohort.pathway_names, tcga_cohort.pathway_genes,
                  {k: slides.get(k, []) for k in ids})


class ExternalFold:
    """What SurvDataset needs from a FoldData, with the TCGA-fit scaler and bin edges."""

    def __init__(self, cohort: Cohort, state: dict):
        self.cohort = cohort
        self.bin_edges = state["bin_edges"]
        self.bins = pd.Series(assign_bins(cohort.patients["time"], self.bin_edges), index=cohort.patients.index)
        self.rna_scaled = state["scaler"].transform(cohort.rna)
        col = {g: i for i, g in enumerate(self.rna_scaled.columns)}
        self.pathway_idx = [np.array([col[g] for g in genes], dtype=np.int64) for genes in cohort.pathway_genes]


def score(name: str, cohort: Cohort, tcga_pts: pd.DataFrame, train_ids: list, risk, S, bin_edges, out_dir: str,
          record: dict, extra_pred: dict | None = None) -> dict:
    pts = cohort.patients
    tr = tcga_pts.loc[train_ids]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = evaluate(tr["time"].values, tr["event"].values, pts["time"].values, pts["event"].values, risk, S, bin_edges)
    lo, hi = bootstrap_cindex(pts["time"].values, pts["event"].values, risk, n=1000, seed=0)
    os.makedirs(out_dir, exist_ok=True)
    pred = pd.DataFrame({"case_id": pts.index, "time": pts["time"].values, "event": pts["event"].values, "risk": risk})
    for k, v in (extra_pred or {}).items():
        pred[k] = v
    pred.to_csv(os.path.join(out_dir, "predictions.csv"), index=False)
    rec = {**record, **m, "cindex_ci_low": lo, "cindex_ci_high": hi, "n_cptac": len(pts),
           "n_cptac_events": int(pts["event"].sum())}
    write_record(out_dir, rec)
    print({k: rec.get(k) for k in ("config_id", "tcga", "seed", "cindex", "cindex_ci_low", "cindex_ci_high",
                                   "n_cptac", "n_cptac_events")}, flush=True)
    return rec


def run_deep(cfg_path: str, tcga: str, seed: int, tcga_features: str, cptac_features: str, results_root: str,
             overrides=()):
    cfg = load_config(cfg_path, list(overrides))
    name = cfg["model"]
    rec_train = run(dict(cfg), tcga, -1, seed, tcga_features, results_root)  # all-TCGA fit (skips nothing)
    d = os.path.join(results_root, "external", "survext", cfg["config_id"], tcga, f"seed{seed}", "foldall")
    state = torch.load(os.path.join(d, "fold_state.pt"), weights_only=False)
    tcga_coh = load_cohort(tcga, REPO, cfg["label_col"], cfg["censor_col"], cfg["pathway_set"])
    coh = load_cptac(tcga, tcga_coh, cptac_features if NEEDS_WSI[name] else None)
    fold = ExternalFold(coh, state)
    ds = SurvDataset(fold, list(coh.patients.index), cptac_features, train=False, need_wsi=NEEDS_WSI[name],
                     n_patches=cfg["n_patches"], pad_to_n_patches=cfg["pad_to_n_patches"])
    model = build_model(name, tcga_coh.omic_sizes, tcga_coh.rna.shape[1], cfg["n_bins"], cfg["wsi_dim"],
                        composition_file=os.path.join(REPO, f"datasets_csv/pathway_compositions/{cfg['pathway_set']}_comps.csv"),
                        **{k: cfg[k] for k in EXT_KEYS})
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model.load_state_dict(torch.load(os.path.join(d, "model.pt"), map_location="cpu"))
    model.to(device)
    ids, logits = predict(model, name, make_loader(ds, False, 0), device)
    assert ids == list(coh.patients.index)
    risk, S = hazards_to_survival(logits)
    extra = {}
    if name == "survpath_ext":
        for which in ("wsi", "rna"):
            extra[f"risk_no_{which}"] = hazards_to_survival(predict(model, name, make_loader(ds, False, 0), device,
                                                                     drop=which)[1])[0]
    out = os.path.join(results_root, "external_scores", cfg["config_id"], f"{tcga}_to_cptac_{CPTAC_FOR[tcga]}", f"seed{seed}")
    return score(name, coh, tcga_coh.patients, state["train_ids"], risk, S, state["bin_edges"], out,
                 {"config_id": cfg["config_id"], "model": name, "tcga": tcga, "seed": seed,
                  "git_commit": rec_train.get("git_commit"), "config": cfg}, extra)


def run_cox(model_id: str, tcga: str, results_root: str):
    from sksurv.linear_model import CoxPHSurvivalAnalysis
    from sksurv.util import Surv

    from survext.baselines.cox import clinical_matrix, fit_coxnet, zscore
    from survext.data.bins import compute_bin_edges
    from survext.eval.metrics import eval_times

    tcga_coh = load_cohort(tcga, REPO)
    coh = load_cptac(tcga, tcga_coh, None)
    tp, cp = tcga_coh.patients, coh.patients
    tr = list(tp.index)
    if model_id in ("B1", "B1ns"):
        both = pd.concat([tp[["age", "stage", "grade"]], cp[["age", "stage", "grade"]]])
        if tcga == "luad":
            both["grade"] = 4
        X = clinical_matrix(both, tr) if model_id == "B1" else clinical_matrix(both, tr, ("age", "grade"))
    elif model_id == "B2h":
        X = zscore(pd.concat([tcga_coh.rna, coh.rna]).astype(float), tr)  # z-scored with TCGA statistics
    else:
        raise ValueError(model_id)
    y = Surv.from_arrays(event=tp["event"].astype(bool).values, time=tp["time"].values)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if model_id in ("B1", "B1ns"):
            model, pkw = CoxPHSurvivalAnalysis(alpha=0.01).fit(X.loc[tr].values, y), {}
        else:
            model, alpha = fit_coxnet(X.loc[tr].values, y, tp["site"].values)
            pkw = {"alpha": alpha}
    Xc = X.loc[cp.index].values
    risk = model.predict(Xc, **pkw)
    edges = compute_bin_edges(tp["time"], tp["event"], 4)
    t_eval = eval_times(tp["time"].values, cp["time"].values, edges)
    S = np.stack([fn(np.clip(t_eval, fn.x[0], fn.x[-1])) for fn in model.predict_survival_function(Xc, **pkw)])
    out = os.path.join(results_root, "external_scores", model_id, f"{tcga}_to_cptac_{CPTAC_FOR[tcga]}", "seed1")
    return score(model_id, coh, tp, tr, risk, S, edges, out, {"config_id": model_id, "model": "cox", "tcga": tcga,
                                                              "seed": 1, "config": {"config_id": model_id}})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tcga", required=True, choices=list(CPTAC_FOR))
    ap.add_argument("--configs", nargs="*", default=[])
    ap.add_argument("--cox", nargs="*", default=[], choices=["B1", "B1ns", "B2h"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    ap.add_argument("--tcga_features", default=None, help="default: $FEATURES_ROOT/<encoder>/pt_files")
    ap.add_argument("--cptac_features", default=None, help="default: $RESULTS_ROOT/cptac_features/<encoder>/pt_files")
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--set", nargs="*", default=[])
    a = ap.parse_args(argv)
    os.chdir(REPO)
    for m in a.cox:
        run_cox(m, a.tcga, a.results_root)
    for path in a.configs:
        enc = load_config(path, a.set)["encoder"]
        tf = a.tcga_features or os.path.join(os.environ.get("FEATURES_ROOT", ""), enc, "pt_files")
        cf = a.cptac_features or os.path.join(os.environ.get("RESULTS_ROOT", ""), "..", "cptac_features", enc, "pt_files")
        for s in a.seeds:
            run_deep(path, a.tcga, s, tf, cf, a.results_root, a.set)


if __name__ == "__main__":
    main()
