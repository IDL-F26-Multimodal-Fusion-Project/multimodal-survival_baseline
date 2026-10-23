# Runbook: SurvPath and ABMIL on TCGA-LUAD (for Simbiat, Narval account `joyinola`)

This trains two baselines on LUAD over the 5 hospital-held-out folds, for the midterm
report:

- **SurvPath** (baseline 4): slides plus 50 Hallmark pathway tokens.
- **ABMIL**: slides only.

There are 10 GPU jobs in total (2 models × 5 folds). They run in parallel under the
**`rpp-uanazodo`** account. Each SurvPath fold took about 15–20 minutes in Samuel's test.
ABMIL hasn't been timed yet but should be similar or faster.

Everything goes through one script:
`jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh`. It has 4 modes:

| Mode | What it does | Submits anything? |
|---|---|---|
| `check` | Checks your account, features, venv and output folder | No |
| `smoke` | 1 epoch of fold 0 for each model, run interactively with `srun` | Two short 20-minute `srun` jobs |
| `dry` | Prints the 10 `sbatch` commands | No |
| `submit` | Submits the 10 jobs | Yes |

Run every command from the **repo root of your own clone**, on a **Narval login node**.
If anything prints `FAIL` or a Python traceback, stop and send Samuel the output. Don't
edit code or resubmit until you've talked to him.

---

## 1. One-time setup (about 30 min, mostly waiting for the venv build)

### 1.1 Log in and get the code

```bash
ssh joyinola@narval.alliancecan.ca
cd ~
# Skip the clone if you already have it; then just `cd` into your existing clone.
git clone git@github.com:IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline.git
cd multimodal-survival_baseline
git fetch origin
git checkout samuel/survpath-luad
git pull
```

Check that you're on the right branch and that the job script is there:

```bash
git branch --show-current          # -> samuel/survpath-luad
ls jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/   # -> config.yaml  run.sh
```

### 1.2 Create your personal `config/paths.env`

This file is gitignored and belongs to you only. **Never commit it.**

```bash
cp config/paths.example.env config/paths.env
nano config/paths.env      # or vim
```

Set these lines and leave the rest as they are:

```bash
export PROJ="$HOME/multimodal-survival_baseline"            # your clone path (check with: pwd)
export FEATURES_ROOT="/scratch/sadeniji/idl_shared/features" # Samuel's features, shared with you
export RESULTS_ROOT="$SCRATCH/survpath_results"              # YOUR scratch; results are written here
export SLURM_ACCOUNT="rpp-uanazodo"
```

`FEATURES_ROOT` must point at **Samuel's** scratch. The template's default
(`$SCRATCH/idl_shared/features`) would expand to `/scratch/joyinola/...`, which is
empty. `RESULTS_ROOT` must be **your** scratch, because you can only read Samuel's
results folder, not write to it.

### 1.3 Build the Python environment (once)

```bash
bash scripts/narval/setup_env.sh
```

This installs PyTorch, scikit-survival and the rest into `$PROJ/venvs/survpath`. It
needs internet access, so run it on the login node, which is fine for this step. It ends
with `Environment ready at ...`.

### 1.4 Load the environment (every new terminal)

```bash
source scripts/narval/env.sh
```

It should print `env.sh: ready. PROJ=/home/joyinola/... SLURM_ACCOUNT=rpp-uanazodo`.
`run.sh` does this for you, but you need it yourself for the collect step (§6).

---

## 2. Pre-flight check (1 min, submits nothing)

```bash
bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh check
```

Expected output:

```
account=rpp-uanazodo  cohort=luad  models=[survpath abmil]
features=/scratch/sadeniji/idl_shared/features/uni/pt_files
label_file=datasets_csv/metadata/tcga_luad_available.csv
out_root=/scratch/joyinola/survpath_results
features: 514/514 slides readable, 452 patients
venv ok: torch <version>
PRE-FLIGHT OK
```

| If you see | Do this |
|---|---|
| `FAIL: you are not in the rpp-uanazodo group` | Run `id -nG`. It should list `rpp-uanazodo`; if it doesn't, tell Samuel. |
| `FAIL: cannot read /scratch/sadeniji/...` or `missing or unreadable .pt files` | Tell Samuel. The fix is an ACL on his side (`docs/narval_access.md`). |
| `FAIL: cannot write to ...survpath_results` | `RESULTS_ROOT` in `config/paths.env` isn't your own scratch. Fix it (§1.2). |
| `ModuleNotFoundError` / `venv ok` missing | Re-run `bash scripts/narval/setup_env.sh` (§1.3). |
| `env.sh: no venv at ...` | Same as above. |

---

## 3. Smoke test (about 5 min plus queue wait)

This runs 1 epoch of fold 0 for each model, to prove everything works end to end before
spending 10 GPU jobs:

```bash
bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh smoke 2>&1 | tee ~/smoke_luad.log
```

It runs two `srun` jobs one after the other (each needs 1 A100 for at most 20 min). You'll
see `srun: job NNNN queued and waiting for resources`; leave the terminal open until each
one is allocated. Each model then takes about 1 minute. **Success** looks like this, once
per model:

```
Training on 329 samples
Validating on 123 samples
Epoch: 0, train_loss: ..., train_c_index: ...
Final Val c-index: 0.xxxx
...
--> /scratch/joyinola/survpath_results/survpath_luad/smoke/.../summary_partial_0_1.csv
,folds,val_cindex,val_cindex_ipcw,val_IBS,val_iauc,val_loss,val_BS
0,0,0.6...,...
```

(`abmil_luad/smoke/...` for the second model.) After 1 epoch the c-index can be anything
around 0.5–0.65; what matters is that both models print a `summary_partial_0_1.csv`.
Samuel's SurvPath smoke test gave 0.629.

`FutureWarning: torch.jit.script` and `PerformanceWarning: DataFrame is highly
fragmented` are harmless. Anything with `Traceback` or `Error` is not: send
`~/smoke_luad.log` to Samuel.

---

## 4. Submit the 10 jobs

First print the commands and look at them:

```bash
bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh dry
```

You should see 10 lines starting `sbatch --account=rpp-uanazodo --time=02:00:00 --mem=64G`,
5 with `--job-name=survpath-luad-f0..f4` and 5 with `--job-name=abmil-luad-f0..f4`.
Then submit:

```bash
bash jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh submit 2>&1 | tee ~/submit_luad.log
```

This prints 10 lines of `Submitted batch job NNNNNNN` (SurvPath folds 0–4 first, then
ABMIL folds 0–4). **Run `submit` only once.** Running it again submits a second copy of
all 10 jobs.

Record the job IDs (they're needed for the PR in §7):

```bash
grep "Submitted" ~/submit_luad.log
```

---

## 5. Monitor

```bash
squeue -u joyinola -o "%.10i %.20j %.8T %.10M %.20R"     # pending/running jobs
sacct -u joyinola -X -S today -o JobID,JobName%20,State,Elapsed,ExitCode | grep luad
```

- `PENDING (Priority)` or `(Resources)` means the job is waiting in the queue. Normal.
- `RUNNING` means training is under way, about 15–20 min per job.
- `COMPLETED` with `0:0` means done.
- `FAILED`, `TIMEOUT`, `OUT_OF_MEMORY` or `CANCELLED`: **don't resubmit.** Send Samuel
  the log (below).

To see a job's estimated start time: `squeue -u joyinola --start`.

**Logs** are in `slurm_logs/` inside your clone, one per job:

```bash
ls slurm_logs/ | grep luad
tail -30 slurm_logs/survpath-luad-f0_<JOBID>_*.out
grep -E "Epoch:|Final Val|Traceback|Error" slurm_logs/abmil-luad-f2_<JOBID>_*.out
```

A healthy log shows 20 lines `Epoch: 0 ... Epoch: 19`, then `Final Val c-index: ...`,
then `finished!`.

Narval compute nodes are **down Oct 27 05:00 to Oct 30 17:00 Eastern**. Anything that
can't finish before then just waits in the queue.

---

## 6. Collect the results (when all 10 are COMPLETED)

```bash
source scripts/narval/env.sh
python scripts/collect_fold_results.py --results_root "$RESULTS_ROOT" --run survpath_luad
python scripts/collect_fold_results.py --results_root "$RESULTS_ROOT" --run abmil_luad
```

Each prints a table like this:

```
 fold  val_cindex  val_IBS  val_patients_planned  val_deaths_planned  val_patients_used  val_deaths_used
    0      0.xxxx   0.xxxx                   123                  32                123               32
    1      ...                                52                  33                 52               33
    2      ...                               104                  32                 95               31
    3      ...                                78                  33                 78               33
    4      ...                               104                  32                104               32

val_cindex  mean +- sd (n=5): 0.xxxx +- 0.xxxx
val_IBS     mean +- sd (n=5): 0.xxxx +- 0.xxxx
```

Fold 2 shows 95/31 instead of 104/32 **on purpose**: 9 site-05 patients have no slide
features and were dropped (see `config.yaml`). Tell Samuel if you see either of these:
- `WARNING: ... is exactly 0`: that metric failed to compute for that fold.
- `WARNING: no results for fold(s) ...`: a fold's output is missing.

Copy the two summaries into the job folder so they can be committed (the `results`
folder itself is never committed):

```bash
J=jobs/2026-10-22_samuel_luad_survpath_abmil_rpp
cp "$RESULTS_ROOT/survpath_luad/summary_all.csv" $J/survpath_luad_summary_all.csv
cp "$RESULTS_ROOT/abmil_luad/summary_all.csv"    $J/abmil_luad_summary_all.csv
```

Also paste both printed tables to Samuel for the midterm report.

---

## 7. Commit and open a PR

Work on your own branch, never `main`:

```bash
git checkout -b simbiat/luad-survpath-abmil-results
```

Edit two files to record the job IDs from §4:
- `jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/run.sh`: replace `#   (not yet submitted)`
  with lines like `#   survpath f0: 1234567`.
- `jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/config.yaml`: set `status: done` and fill
  in `slurm_job_id: "survpath f0=..., ..., abmil f4=..."`.

Then add **only** these files:

```bash
git add jobs/2026-10-22_samuel_luad_survpath_abmil_rpp/
git status            # must NOT list config/paths.env, any .pt/.pkl/.out file, or results/
git commit -m "Run SurvPath and ABMIL on LUAD (5 site-held-out folds, rpp-uanazodo)"
git push -u origin simbiat/luad-survpath-abmil-results
```

Open a pull request on GitHub against `samuel/survpath-luad` (not `main`) and tag Samuel.

**Never commit:** `config/paths.env`, checkpoints (`s_*_checkpoint.pt`), `.pkl` files,
`slurm_logs/*.out`, or anything under `results/`. Don't force-push.

---

## What's fixed and why (for the report)

| Setting | Value | Why |
|---|---|---|
| Endpoint | overall survival (`survival_months`, `censorship` = 1 − death) | Project definition; the DSS default crashes on LUAD |
| Folds | `splits/5foldcv/tcga_luad/`, whole hospitals held out per fold | `docs/folds.md` |
| Features | UNI, 1024-dim, from Samuel's extraction (job 6779278) | `docs/features_status.md` |
| Slides | 514 of 523; 9 slides / 9 patients dropped (no resolution metadata) | `datasets_csv/metadata/tcga_luad_available.csv` |
| Optimiser | RAdam, lr 5e-4, weight decay 1e-3, batch 1, 20 epochs, seed 1 | SurvPath paper settings, the same for both models; no tuning |
| Loss | NLL survival loss, 4 time bins, α = 0.5 | SurvPath default |
| SurvPath | `--fix_omics_alignment` | The released code gives patients another patient's RNA |
| ABMIL | `--modality abmil_wsi` (slides only) | Unimodal WSI baseline |
| Reported epoch | last (20th), no early stopping | Released behaviour |
| Known issue | Survival bin edges computed on the whole cohort | Will be fixed before final results |

If you need to rerun just one model: `MODELS=abmil bash jobs/.../run.sh submit`. The
script also accepts `COHORT=kirc` or `COHORT=ucec`, but only run those if Samuel asks.
