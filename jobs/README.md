# Job requests

Goodness and Peter don't have Narval accounts. This folder is how they get compute or data
work done anyway: they describe the job here, and Samuel or Simbiat runs it for them.

## How it works

1. **Goodness or Peter**: create a branch, add a new folder
   `jobs/YYYY-MM-DD_<owner>_<short-name>/` containing `config.yaml` and `run.sh` (see the
   worked example below), and open a pull request against `main`.
2. **Samuel or Simbiat**: review the PR within one working day. If it looks right, run it
   on Narval (usually just `bash jobs/<folder>/run.sh` from the repo root), then edit that
   folder's `run.sh` to record the real SLURM job ID in the comment at the top, and commit
   that change to the same PR branch.
3. **Whoever submitted it**: once the job finishes, push the log and the results CSV into
   `results/` (or a subfolder named after the job), and merge the PR.
4. **Goodness or Peter**: pull `main` to get the results.

A request sits as an ordinary PR the whole time, so anyone can see what's queued, what's
running (job ID recorded), and what's done (results pushed, PR merged).

## What goes in `config.yaml`

| Field | Meaning |
|---|---|
| `owner` | who is asking for this (first name) |
| `date` | the date this request was opened |
| `lane` | which of the four team lanes this supports |
| `title` | one line, what this job does |
| `description` | a few sentences: why, and anything the runner should know |
| `inputs` | file paths this job reads (relative to repo root) |
| `outputs` | file paths this job will write |
| `script` | the actual command/script to run |
| `compute` | `cpu` or `gpu` (picks `slurm/cpu.sbatch` or `slurm/gpu.sbatch`) |
| `estimated_runtime` | rough wall-clock guess, for scheduling expectations |
| `status` | `requested` -> `running` -> `done` (update as it moves) |
| `slurm_job_id` | filled in by whoever submits it |

## What goes in `run.sh`

The exact `sbatch` (or plain `python`, for something small enough to run on the login
node without submitting a job) command, so the runner doesn't have to reconstruct it from
`config.yaml`. See the worked example.

## Worked example

`jobs/2026-10-15_peter_cox_baseline_blca/` -- a real, runnable request: fit a Cox
proportional-hazards baseline on BLCA (the one cohort that already has clinical labels)
as a reference point, using data that already exists in this repo.
