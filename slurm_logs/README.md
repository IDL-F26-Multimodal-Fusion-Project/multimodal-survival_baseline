# slurm_logs/

Where SLURM job `.out`/`.err` files land (`--output=slurm_logs/%x_%A_%a.out` in
`slurm/gpu.sbatch`, `slurm/cpu.sbatch`, and `wsi_pipeline/slurm/*.sbatch`).

The folder's own `.gitignore` (`*` / `!.gitignore`) keeps every log out of git while
keeping the folder itself tracked, so it already exists after a fresh clone -- no `mkdir`
needed before submitting a job.

Owner: whoever submits the job.
