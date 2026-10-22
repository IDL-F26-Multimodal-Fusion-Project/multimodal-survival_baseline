# Feature extraction plan (LUAD / KIRC / UCEC)

Measured 2026-10-22 on Narval, account `rpp-uanazodo`, via `wsi_pipeline/tile_embed/embed_slides.py`.
All timing below is for real, uncapped slides (no `--max-tiles`) from `/scratch/sadeniji/tcga_luad/slides`,
one A100 GPU, 12 CPUs, one `sbatch` job per encoder (jobs 6775364 and 6776160).

## Measured throughput

| Encoder   | Slides sampled | Tiles total | Elapsed  | Tiles/sec | Seconds/slide (avg) |
|-----------|---------------:|------------:|---------:|----------:|---------------------:|
| UNI       | 8              | 91,975      | 1,042 s  | 88.3      | 130.3                |
| ResNet-50 | 8              | 91,975      | 384 s    | 239.5     | 48.0                 |

Same 8 LUAD slides for both encoders (tiling/tissue-mask is encoder-independent, so tile counts
match exactly), average **~11,500 tiles/slide**. ResNet-50 is ~2.7x faster per tile than UNI, as
expected for a layer3-truncated ResNet vs a ViT-L.

One-slide capped tests (200 tiles, used for correctness checks in step 3, not timing) are **not**
used for throughput here: at 200 tiles they're dominated by one-time model-load overhead
(e.g. the UNI capped test measured 0.14 s/tile vs the real steady-state 0.011 s/tile above), so
using them would have overstated required compute time substantially. Two dedicated 10-slide,
uncapped timing jobs were run instead to get honest numbers.

**Assumption, not yet verified**: KIRC and UCEC per-slide tile counts are assumed similar to
LUAD's measured ~11,500 tiles/slide average, since timing was only measured on LUAD slides (per
the task's step 4 instruction). If KIRC/UCEC slides differ meaningfully in tissue area, these
estimates should be re-measured once a KIRC/UCEC timing job is run -- flagging as an open
question rather than guessing.

## Slide counts

| Cohort | `.svs` count |
|--------|-------------:|
| LUAD   | 541          |
| KIRC   | 519          |
| UCEC   | 566          |

## Estimated total compute and array sizing

Target: every array task finishes under 6 hours (8-hour `sbatch --time` ceiling gives headroom),
array concurrency assumed capped at 8 (standard Narival default; not separately confirmed for
`rpp-uanazodo` -- flagging as an open question, though moot here since every array below needs
at most 4 tasks).

| Job             | Slides | Compute-hours (serial) | Array tasks (ceil(hrs/6)) | Hours/task | Wall time (1 wave) |
|------------------|-------:|------------------------:|---------------------------:|-----------:|--------------------:|
| LUAD UNI         | 541    | 19.57 h                 | 4                           | 4.89 h     | ~4.9 h              |
| LUAD ResNet-50   | 541    | 7.21 h                  | 2                           | 3.61 h     | ~3.6 h              |
| KIRC UNI         | 519    | 18.78 h                 | 4                           | 4.70 h     | ~4.7 h              |
| UCEC UNI         | 566    | 20.48 h                 | 4                           | 5.12 h     | ~5.1 h              |

All four array sizes are well under the assumed 8-task concurrency cap, so each job finishes in a
single wave (no task has to wait for another task's slot to free up).

Submit each as (example for LUAD UNI):
```bash
sbatch --account="$SLURM_ACCOUNT" --array=0-3 --time=06:00:00 \
  --wrap='python wsi_pipeline/tile_embed/embed_slides.py --encoder uni \
    --slides-dir /scratch/sadeniji/tcga_luad/slides --out-dir "$FEATURES_ROOT/uni" \
    --shard $SLURM_ARRAY_TASK_ID --num-shards 4'
```
(substituting `--num-shards 2` for LUAD ResNet-50, `--array=0-3` with the LUAD slides-dir swapped
for KIRC/UCEC as needed).

## Queue wait today (rpp-uanazodo)

Both 10-slide timing jobs were submitted and started almost immediately:
- Job 6775364 (UNI): submitted 10:13:22, started 10:13:27 -- **5 s** wait.
- Job 6776160 (ResNet-50): submitted 10:25:50, started 10:25:53 -- **3 s** wait.

This is far lower than the ~202 s (~3.4 min) queue wait measured earlier today under the old
`def-uanazodo-ab` account for the same kind of job -- consistent with the account switch
improving scheduling priority, though a single data point per account isn't conclusive and actual
wait when submitting 4 jobs requesting up to 14 GPUs at once (see below) was not itself measured.

## Can LUAD-UNI, LUAD-ResNet-50, KIRC-UNI and UCEC-UNI all finish before Oct 27 05:00 Eastern?

**Yes**, with large margin.

- Today is 2026-10-22, ~10:30 AM Eastern. The Oct 27 05:00 Eastern compute-node outage is
  **~114.5 hours** away.
- Worst case (all four jobs run one after another, no overlap): 4.89 + 3.61 + 4.70 + 5.12 =
  **~18.3 hours** of wall-clock time.
- Even generously padding for queue wait, a handful of failed-slide retries (resubmission skips
  already-finished slides, so retries are cheap), and the possibility that submitting all four
  jobs at once (14 A100s total) doesn't get instant concurrent scheduling, 18.3 hours of real work
  fits inside a 114.5-hour window more than 6x over.
- If all four jobs happen to run concurrently (resources permitting), total wall time would be
  closer to the slowest single job (~5.1 h for UCEC UNI).

Open questions / things not independently verified in this task, flagged rather than guessed:
1. Actual per-account array concurrency limit for `rpp-uanazodo` (assumed 8; not blocking here
   since no array above needs more than 4 tasks).
2. KIRC/UCEC per-slide tile counts (assumed similar to LUAD's measured average).
3. Real queue wait when requesting many GPUs at once across 4 simultaneous jobs (not tested;
   the 18.3-hour worst-case serial estimate does not depend on this).
