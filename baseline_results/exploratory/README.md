# Exploratory analyses (after the final stage)

Evidence for `docs/exploratory_findings.md`. These analyses were run after the main results were
complete; they do not change the pre-specified final model F or `docs/findings.md`.

| File | Analysis |
|---|---|
| `clinical_parts.csv`, `clinical_parts_summary.csv` | X1: clinical Cox with stage / age / both, OS vs DSS, same patients (`survext/analysis/clinical_parts.py`) |
| `x2_comparisons.csv` | X2: prototypes and Cox loss, paired bootstrap within TCGA (`configs/exploratory/X2.*.yaml`) |
| `x2_4_cptac.csv`, `x2_cptac_and_nostage.csv` | X2 on CPTAC; X3 no-stage comparisons |
| `x23ns_vs_all.csv`, `fns_vs_all.csv` | X3: the no-stage models (X2.3-ns, F-ns) against every baseline |

Code: `survext/analysis/prototypes.py` (per-fold and all-TCGA prototype codebooks), Cox loss
(`loss: cox`) in `survext/train/train_survival.py`, `survext/baselines/cox.py --models B1ns`.
