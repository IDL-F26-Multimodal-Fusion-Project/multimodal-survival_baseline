"""Pick the final model F from the LUAD ablations with the rule fixed in advance.

    python -m survext.analysis.select_f --out configs/ablations/F.yaml

Rule (written down before the LUAD ablations finished; see the team plan's progress log):
  1. Per block, the candidate is the config with the largest mean c-index difference vs R0
     (on fold means, LUAD). It joins F only if that difference is > 0 AND it wins at least
     3 of 5 folds, with all 15 runs present. If the block's top config fails, the block adds
     nothing (no falling back to a weaker config).
  2. Ties go to the smaller change (fewer keys different from R0).
  3. F = R0 + the chosen configs' keys. It is then run unchanged on KIRC, UCEC and CPTAC.
LUAD is the development cohort: F's LUAD number is optimistic; the other cohorts are not.
Blocks: E1 clinical (E1.1-E1.4b; E1.5 is a control), E2 modality dropout, E3 pretraining
(E3.1, E3.2; the data-efficiency runs are not candidates), augmentation (A1-A3), training
(D_ES). Design choices D1-D6 change the model's definition and are not candidates.
"""
from __future__ import annotations

import argparse
import os
import sys

import yaml

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
if REPO not in sys.path:
    sys.path.insert(0, REPO)

from survext.analysis.tables import load_runs, main_table  # noqa: E402
from survext.utils.run import DEFAULTS  # noqa: E402

BLOCKS = {
    "E1": ["E1.1", "E1.2", "E1.3", "E1.4a", "E1.4b"],
    "E2": ["E2.1", "E2.2", "E2.3", "E2.4"],
    "E3": ["E3.1", "E3.2"],
    "augmentation": ["A1.1", "A1.2", "A1.3", "A1.4", "A1.5", "A2.1", "A2.2", "A2.3", "A2.4", "A2.5", "A3.1"],
    "training": ["D_ES"],
}
NON_KEYS = {"config_id", "description"}


def config_keys(cid: str) -> dict:
    with open(os.path.join(REPO, "configs", "ablations", f"{cid}.yaml")) as f:
        c = yaml.safe_load(f)
    return {k: v for k, v in c.items() if k not in NON_KEYS and DEFAULTS.get(k) != v}


def select(table, cohort="luad"):
    t = table[table.cohort == cohort].set_index("config_id")
    chosen, log = {}, []
    for block, cands in BLOCKS.items():
        rows = []
        for c in cands:
            if c not in t.index:
                log.append(f"{block}: {c} has no results")
                continue
            r = t.loc[c]
            won = int(str(r.folds_won).split("/")[0])
            ok = int(r.runs) >= 15 and r.delta > 0 and won >= 3
            rows.append((c, float(r.delta), won, len(config_keys(c)), ok, int(r.runs)))
        rows.sort(key=lambda x: (-x[1], x[3]))
        for c, d, won, nk, ok, runs in rows:
            log.append(f"{block}: {c} delta {d:+.4f}, folds won {won}/5, runs {runs}, keys {nk} -> {'eligible' if ok else 'no'}")
        if rows and rows[0][4]:
            chosen[block] = rows[0][0]
        elif rows:
            log.append(f"{block}: top config {rows[0][0]} not eligible -> block not used")
    return chosen, log


def build_f(chosen: dict) -> dict:
    cfg = {"config_id": "F", "description": "Final model: R0 + " + (", ".join(chosen.values()) or "nothing")}
    model = "survpath"
    for cid in chosen.values():
        for k, v in config_keys(cid).items():
            if k == "model":
                if v == "survpath_ext":
                    model = "survpath_ext"
                continue
            if k in cfg and cfg[k] != v:
                raise ValueError(f"{cid} sets {k}={v}, conflicting with {cfg[k]}")
            cfg[k] = v
    cfg["model"] = model
    return cfg


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results_root", default=os.environ.get("RESULTS_ROOT", "results"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    chosen, log = select(main_table(load_runs(a.results_root)))
    print("\n".join(log))
    cfg = build_f(chosen)
    with open(a.out, "w") as f:
        f.write("# F: chosen by survext/analysis/select_f.py (rule fixed before the LUAD ablations finished).\n")
        for line in log:
            f.write(f"#   {line}\n")
        yaml.safe_dump(cfg, f, sort_keys=False)
    print(f"chosen: {chosen}\n-> {a.out}")


if __name__ == "__main__":
    main()
