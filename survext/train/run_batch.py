"""Run many trainings one after another inside one GPU job.

    python -m survext.train.run_batch --configs configs/ablations/B4.yaml configs/ablations/B3.yaml \
        --cohort kirc --seeds 1 2 3 --folds 0 1 2 3 4 --set save_checkpoint=true

A run that already has a metrics.json is skipped, so resubmitting a job only does what is
missing. A run that fails is logged and the job moves on; the exit code is 1 if any failed.
An existing metrics.json from a different config is reported as a failure, never reused.
"""
from __future__ import annotations

import argparse
import gc
import json
import os
import sys
import traceback

import torch

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.models.factory import NEEDS_WSI  # noqa: E402
from survext.train.train_survival import run  # noqa: E402
from survext.utils.run import load_config, run_dir  # noqa: E402


def run_all(configs: list, cohort: str, seeds: list, folds: list, overrides: list, features_dir: str | None,
            results_root: str, **run_kwargs) -> dict:
    done, skipped, failed = [], [], []
    for path in configs:
        cfg = load_config(path, overrides)
        # each config reads its own encoder's features unless a folder was given explicitly
        feats = features_dir or os.path.join(os.environ.get("FEATURES_ROOT", ""), cfg["encoder"], "pt_files")
        for seed in seeds:
            for fold in folds:
                tag = f"{cfg['config_id']} {cohort} s{seed} f{fold}"
                record = os.path.join(run_dir(results_root, cfg, cohort, seed, fold), "metrics.json")
                try:
                    if os.path.exists(record):
                        with open(record) as f:
                            if json.load(f)["config"] != cfg:
                                raise ValueError(f"{record} was made with a different config")
                        print(f"[skip] {tag}", flush=True)
                        skipped.append(tag)
                        continue
                    run(dict(cfg), cohort, fold, seed, feats, results_root, **run_kwargs)
                    done.append(tag)
                except Exception:  # noqa: BLE001
                    print(f"[failed] {tag}\n{traceback.format_exc()}", flush=True)
                    failed.append(tag)
                finally:
                    gc.collect()
                    if torch.cuda.is_available():
                        torch.cuda.empty_cache()
    return {"done": done, "skipped": skipped, "failed": failed}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--configs", nargs="+", required=True)
    ap.add_argument("--cohort", required=True, choices=["luad", "kirc", "ucec"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    ap.add_argument("--folds", nargs="+", type=int, default=[0, 1, 2, 3, 4])
    ap.add_argument("--features_dir", default=None,
                    help="default: $FEATURES_ROOT/<encoder>/pt_files (from config/paths.env)")
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--set", nargs="*", default=[], help="override config keys, e.g. --set epochs=1")
    a = ap.parse_args(argv)
    cfgs = [load_config(p, a.set) for p in a.configs]
    for c in cfgs:
        feats = a.features_dir or os.path.join(os.environ.get("FEATURES_ROOT", ""), c["encoder"], "pt_files")
        if NEEDS_WSI[c["model"]] and not os.path.isdir(feats.replace("{fold}", "0")):
            sys.exit(f"features dir not found: {feats} (source scripts/narval/env.sh or pass --features_dir)")
    os.chdir(REPO)
    out = run_all(a.configs, a.cohort, a.seeds, a.folds, a.set, a.features_dir, a.results_root)
    print(f"batch finished: {len(out['done'])} done, {len(out['skipped'])} skipped, {len(out['failed'])} failed", flush=True)
    for tag in out["failed"]:
        print(f"  failed: {tag}", flush=True)
    sys.exit(1 if out["failed"] else 0)


if __name__ == "__main__":
    main()
