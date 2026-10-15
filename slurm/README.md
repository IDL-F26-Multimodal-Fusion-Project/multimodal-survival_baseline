# slurm/

Generic SLURM job templates. Both source `scripts/narval/env.sh` and then run
`python "$@"`, so any python command works unchanged as a job:

```bash
source scripts/narval/env.sh
sbatch --account="$SLURM_ACCOUNT" slurm/gpu.sbatch main.py --study tcga_luad ...
sbatch --account="$SLURM_ACCOUNT" slurm/cpu.sbatch run_omics_baseline.py --studies blca
```

| File | Resources |
|---|---|
| `gpu.sbatch` | 1 A100, 12 CPUs, 120G, 8h |
| `cpu.sbatch` | 4 CPUs, 16G, 3h |

Account is passed at submission (`--account=...`), not hardcoded, so this works for
anyone's SLURM allocation. `wsi_pipeline/slurm/` has two more specific templates
(feature extraction, WSI baseline training) that also source `scripts/narval/env.sh`.

Validate any edit with `bash -n slurm/<file>.sbatch` and `sbatch --test-only ...` before
asking Samuel/Simbiat to actually submit it.

Owner: Samuel, Simbiat.
