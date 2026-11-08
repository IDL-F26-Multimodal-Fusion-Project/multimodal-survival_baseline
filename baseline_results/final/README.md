# Final results: tables, bootstrap, figures

Produced from every run's `metrics.json` / `predictions.csv` on 2026-11-08 by:
```bash
python -m survext.analysis.tables --out baseline_results/final
python -m survext.analysis.paired_bootstrap --out baseline_results/final
python -m survext.analysis.figures --out baseline_results/final/figures --configs R0 B3 B4 F Fc A4.2
python -m survext.analysis.figures_extra --tables baseline_results/final --out baseline_results/final/figures
python -m survext.analysis.block_results --final baseline_results/final --out baseline_results
```
| File | Content |
|---|---|
| `all_runs.csv` | one row per training run (all configs, cohorts, seeds, folds) |
| `main_table.csv`, `tables.md` | per config and cohort: mean +- sd, fold-bootstrap CI, comparison with its reference |
| `paired_bootstrap.csv` | every comparison: delta, 95% CI, p_boot (CV and CPTAC) |
| `external.csv` | CPTAC: 3-seed ensemble c-index and patient-bootstrap CI |
| `s3_variance.csv`, `s4_missing.csv` | S3 and S4 |
| `main_table.tex` | headline table for the report |
| `figures/` | forest, Kaplan-Meier, calibration, data efficiency, TCGA-vs-CPTAC embeddings, hospital sample sheets |

The written summary of every result is `../../docs/findings.md`.
