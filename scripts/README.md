# scripts/

| File | What it does |
|---|---|
| `survpath.sh`, `mcat_pathways.sh`, `mcat_motcat.sh`, `abmil.sh`, `transmil.sh`, `deepmisl.sh`, `mlp_wsi.sh`, `mlp_per_path.sh`, `omics.sh`, `snn.sh` | SurvPath's original single-machine launchers, one per model. Still have the original author's paths (`/home/guillaume/...`, `/media/ssd/survpath`) and a hardcoded GPU index -- not yet adapted for Narval. `wsi_pipeline/run_wsi_baselines.py` + `slurm/` cover the same models on Narval instead. |
| `master.sh` | Runs several of the above in sequence. Same caveat as above. |
| `narval/` | The actual Narval environment: `setup_env.sh` (builds the venv), `env.sh` (source before any work), `requirements-narval.txt` / `requirements-local.txt`, and the omics-baseline sbatch. |

**How to run:** see `scripts/narval/env.sh`'s header, or the root README's "Start here".

Owner: shared (`narval/`), unclaimed (the per-model `.sh` files -- adopt one if you want
a simpler single-model launcher than `wsi_pipeline`'s array-job system).
