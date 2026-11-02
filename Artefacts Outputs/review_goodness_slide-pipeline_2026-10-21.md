# Review: `goodness/slide-pipeline`

*Reviewed 2026-10-21, in a detached worktree (`git worktree add --detach ../review-goodness
origin/goodness/slide-pipeline`). Static review + two small, login-node-only offline checks
(no SLURM, no downloads) to settle two concrete questions. Not merged, not pushed, not
commented on GitHub.*

## Verdict: **merge after fixes**

One line: the code is clean and does the magnification/sharding/resumability logic
correctly, but as submitted it will silently waste the entire GPU-array run (every task
processes every slide) and the UNI encoder path has never actually been run (confirmed:
a one-character case typo makes every single UNI call fail). Both are small, precise
fixes. There's also a real architectural question worth settling before the full
1,600-slide run: this duplicates `wsi_pipeline/extract_features.py`, which is already
tested and already handles LUAD — see "Questions for Goodness" #1.

---

## Blockers (it will not run, or produces wrong output)

**B1. UNI model ID is wrong case -- every UNI call will fail, 100% of the time.**
`wsi_pipeline/tile_embed/embed_slides.py:84`
```python
model = timm.create_model("hf-hub:MahmoodLab/UNI", pretrained=True, init_values=1e-5, dynamic_img_size=True)
```
The existing, verified-working loader (`wsi_pipeline/encoders.py:44`) uses lowercase
`"hf-hub:MahmoodLab/uni"`, and the actual HF cache on Narval is stored under
`models--MahmoodLab--uni` (lowercase). **Confirmed by actually running it** (not
assumed) on the login node, fully offline, against the already-cached weights:
```
>>> timm.create_model("hf-hub:MahmoodLab/UNI", ...)   # her exact string
LocalEntryNotFoundError: ... cannot find the requested files in the local cache
>>> timm.create_model("hf-hub:MahmoodLab/uni", ...)   # existing encoders.py's string
# loads fine, output shape (1, 1024)
```
With `HF_HUB_OFFLINE=1` set (which `scripts/narval/env.sh` does, so every SLURM task
will have it), this fails fast with that exact error for every slide -- the job would
run to completion printing `ERROR LocalEntryNotFoundError` for all ~1,600 slides and
produce zero `.pt` files.
**Fix:** change `MahmoodLab/UNI` to `MahmoodLab/uni` (lowercase).

**B2. The SLURM array never actually shards the slide list -- all 20 tasks process all 1,600 slides.**
`jobs/2026-10-19_goodness_luad_tile_embed/run.sh:7-12`
```bash
sbatch --account="$SLURM_ACCOUNT" --array=0-19 slurm/gpu.sbatch \
  python wsi_pipeline/tile_embed/embed_slides.py \
    --slides-dir "$SLIDES_ROOT/tcga_luad/slides" \
    --out-dir "$FEATURES_ROOT/uni/pt_files" \
    --encoder uni \
    --threads 8
```
`embed_slides.py` has `--shard`/`--num-shards` built in (`embed_slides.py:144-145`,
used at `embed_slides.py:152`: `slides = slides[a.shard::a.num_shards]`), but `run.sh`
never passes them. Every one of the 20 array tasks defaults to `shard=0, num-shards=1`
-> `slides[0::1]` = the full list. Result: ~20x redundant GPU-hours, and up to 20 tasks
racing to process the same not-yet-done slide at once (the final `.pt` write is atomic
via the `.tmp`-then-`rename` pattern at `embed_slides.py:128-130`, so you won't get a
corrupted file, just wasted duplicate work, worse the earlier in the job you look).
**Fix:** add `--shard "$SLURM_ARRAY_TASK_ID" --num-shards 20` to the python invocation.

---

## Should fix before the full run

**S1. No mixed precision -- inference will be slower than necessary on the A100.**
`embed_slides.py:91-98`'s `embed()` has no `torch.autocast`. The existing,
already-tested `wsi_pipeline/extract_features.py` uses
`torch.autocast(device.type, dtype=torch.float16, enabled=use_amp)` around the same
kind of batched ViT/CNN forward pass. Worth adding, especially since the `--time=08:00:00`
budget in the shared `slurm/gpu.sbatch` template is itself an untested guess (see S3) --
AMP would meaningfully help a tight time budget.

**S2. One extra file per slide (QC image), on a cluster at 87.6% of its scratch file quota.**
`embed_slides.py:114-120` writes `<out_dir>/qc/<slide>.jpg` for every slide, in addition
to the one `.pt` the task's proposal asks for ("Target: one feature file (+ one coords
file) per slide"). For 1,600 slides that's 1,600 extra small files on a filesystem
already close to its file-count limit (confirmed in the Phase 1 audit). Suggest either
making QC images opt-in via a flag (default off for the production run, on for her own
testing) or capping them to a small sample (e.g. first N per shard).

**S3. No coordinates saved -- and no measured runtime, both worth having before committing to `--array=0-19`.**
`embed_slides.py` saves only the feature tensor, not patch coordinates (the existing
pipeline saves `coords/<slide>.npy` alongside features). Training doesn't need
coordinates (`datasets/dataset_survival.py:788-789` just does
`torch.load(wsi_path)`), but attention-map visualization later will, and that's
explicitly part of Goodness's own lane (figures). Separately: `config.yaml` says
`estimated_runtime: unknown ... (my guess, not measured)`, and no log/timing from her
own local test is included in the PR (see "Evidence" below) -- so the `--time=08:00:00`
in `slurm/gpu.sbatch` is unverified in both directions (could kill the job partway, or
waste a 8-hour reservation for a 45-minute job). One small test (proposed below) would
settle both S1's AMP question and this one together.

**S4. `requirements.txt` isn't labeled, and could get pip-installed into the team venv by mistake.**
`wsi_pipeline/tile_embed/requirements.txt` lists `torch`, `openslide-bin`,
`opencv-python-headless`, etc. -- this looks like it's for Goodness's own laptop/Colab
setup, but nothing says so. On Narval, `opencv`/`openslide` come from cluster modules
(loaded by `scripts/narval/env.sh`), not pip, and the team venv is never supposed to get
ad hoc installs. Suggest a one-line comment at the top: "off-cluster only -- Narval gets
these from modules + the team venv, see scripts/narval/env.sh."

---

## Nice to have

- `config.yaml`'s `lane: slide pipeline` line has her own TODO left in: `# FIX: copy the
  lane name style from the worked example` (e.g. `jobs/2026-10-15_peter_cox_baseline_blca/
  config.yaml` uses `lane: survival-labels-folds-eval`, all-lowercase-hyphenated). Small,
  but worth closing out rather than merging with a visible TODO.
- `load_encoder()` (`embed_slides.py:81-85`) doesn't pass `num_classes=0` to
  `timm.create_model` for UNI, unlike `encoders.py:44`. **Checked, not just assumed:**
  I compared both with and without it against the real cached weights and got identical
  `(N, 1024)` output either way -- UNI's own `pretrained_cfg` already bakes in
  `num_classes=0`, so this is harmless as-is. Still, passing it explicitly would match
  the existing code's style and guard against a future timm/model-card change silently
  re-adding a classifier head.
- The resize-to-224 step (`embed_slides.py:95`) uses bilinear interpolation;
  `extract_features.py` uses bicubic (`cv2.INTER_CUBIC`) for the same step. Small
  quality difference, not a bug -- worth matching for consistency if there's a reason
  to (UNI's own model card example uses bicubic).
- `download_gdc_slides.py` is a handy standalone helper for her own local testing, but
  isn't referenced anywhere in the Narval path (`run.sh`/`config.yaml`) -- worth a
  one-line comment saying so, so nobody mistakes it for a required Narval step (the
  slides are already downloaded there).

---

## Compatibility check (item 4) -- passes

- Output layout: `$FEATURES_ROOT/uni/pt_files/<slide_stem>.pt` (`run.sh:10`, `embed_slides.py:130`)
  matches `wsi_pipeline/README.md`'s documented convention exactly.
- Slide-stem matching: `Path(...).stem` on a TCGA filename like
  `TCGA-05-4244-01Z-00-DX1.d4ff32cd-...-ac01.svs` keeps everything up to the final
  `.svs` (pathlib only strips the last suffix), which is exactly what
  `datasets/dataset_survival.py:788` needs (`slide_id.rstrip('.svs')`, which works here
  too since the UUID is hex and never contains `s`/`v`/`.` as a trailing char to
  confuse `rstrip`'s set-based stripping). Cross-checked against a real
  `datasets_csv/metadata/tcga_luad.csv` `slide_id` value -- matches.
- Tensor: `[N_patches, 1024]` float32, saved with an atomic temp-file rename -- matches
  what `_load_wsi_embs_from_path` expects (`torch.load(wsi_path)` at
  `datasets/dataset_survival.py:789`, then `torch.cat`).
- `$SLIDES_ROOT/tcga_luad/slides` (her own self-flagged "check this path" in
  `config.yaml:10`) -- confirmed correct against the Phase 1 audit and
  `docs/patient_join.md`.

## Magnification/tiling check (item 3) -- passes

`get_mpp()` (`embed_slides.py:20-28`) reads `openslide.mpp-x` first, falls back to
`aperio.AppMag`-derived mpp -- correctly magnification-driven, not a fixed pyramid
level. For a 40x TCGA scan (mpp ~0.25), `step = TILE * TARGET_MPP / mpp = 512`
(`embed_slides.py:47`), and `read_tile()` reads at the best available level for a
downsample of 2 and resizes to exactly 256x256 (`embed_slides.py:57-67`) -- this is
the "read 512x512, downsample to 256x256" behavior the proposal asked for, done right.

## Other review items

- **Git state (item 1):** 1 commit, based on `main` at the `cptac-check` merge
  (`57ef1ba`) -- **8 commits behind current `main`**, missing the `narval-access` and
  `patient-join` merges. In practice this mostly doesn't matter (no file conflicts --
  `git merge-tree` reports a clean merge), but it does mean she branched before
  `datasets_csv/metadata/tcga_luad.csv` existed, so she couldn't have cross-checked her
  slide-stem naming against it directly (I did, above, and it matches).
- **Overlap (item 2):** no edits to `models/`, `datasets/`, `utils/`, or `main.py` --
  zero risk to existing SurvPath training code. But see the architecture question below.
- **Hygiene (item 7):** no oversized files (largest is 12.8 KB), no CRLF, no hardcoded
  laptop/Colab/Windows paths, no secrets. Clean.
- **Handoff format (item 6):** `jobs/2026-10-19_goodness_luad_tile_embed/` with
  `config.yaml` + `run.sh`, matching `jobs/README.md`'s structure. Good.
- **Evidence (item 8):** `config.yaml` says "Tested locally on 7 LUAD slides with
  ResNet-50" but no log, patch counts, or timing are included in the PR, and the UNI
  path specifically was **never tested** by her own description (only ResNet-50) --
  exactly the path where the B1 typo was hiding. See the ask below.

---

## Questions for Goodness

1. **Architecture: why a new `wsi_pipeline/tile_embed/` instead of extending
   `wsi_pipeline/extract_features.py`?** The existing pipeline already does
   magnification-aware tiling, Otsu segmentation, UNI+CTransPath loading (with the
   correct lowercase model ID and AMP), resumability, and per-slide failure handling --
   and already reads from `$SLIDES_ROOT` recursively, which already covers
   `tcga_luad/slides`. It's missing only two things your branch adds: a ResNet-50
   fallback encoder and QC images. Would it make sense to add a `"resnet50"` option to
   `encoders.py::build_encoder` and fold your QC-image idea into
   `extract_features.py` as an opt-in flag, instead of maintaining a second,
   independent copy of the tiling/segmentation logic? Not a blocker either way, but
   worth deciding before the real run so we're not maintaining two slide pipelines.
2. Can you share the raw log (or just the stdout) from your 7-slide local test --
   patch counts and per-slide timing? That's what's needed to set a realistic
   `--time`/`--mem` for the real array job instead of guessing 8 hours.
3. Did you get a chance to run the UNI path at all locally (even 1 slide, even
   without a GPU)? If not, that explains how the case typo got through -- worth
   running once before this goes to Narval.
4. Any reason for bilinear rather than bicubic in the final 224x224 resize? (Not a
   problem, just checking if it was a deliberate choice vs. a default.)

---

## Proposed small test, pending your "yes"

To confirm the fixes actually work end to end (not just the two isolated offline
checks above): **1 LUAD slide, capped at 200 patches (`--max-tiles 200`), `--encoder
uni`, an interactive `salloc` of <=30 min, 1 GPU**, output written under
`$SCRATCH/review_goodness/` only. I have not run this -- say the word and I will,
or tell me to skip it if you'd rather Goodness re-test after her own fixes.

---

## Ready-to-paste PR review comment

> Thanks for this, Goodness -- the magnification/tiling logic is genuinely correct
> (confirmed the 40x->20x downsample math and the mpp-driven level selection both do
> what the proposal asked), and the resumability + per-slide error handling is solid.
> Two things need fixing before this can run for real, though:
>
> **Blockers**
> - `embed_slides.py:84` -- the UNI model ID is `MahmoodLab/UNI` (uppercase); it needs
>   to be lowercase `MahmoodLab/uni` to match the actual HF cache. I tested both
>   offline against the real cached weights: uppercase fails with
>   `LocalEntryNotFoundError` every time, lowercase loads fine. This is why the UNI
>   path specifically needs testing -- looks like only the ResNet-50 path got a local
>   run so far?
> - `run.sh:7-12` -- the `sbatch` call never passes `--shard`/`--num-shards` to
>   `embed_slides.py`, so all 20 array tasks will each process the full 1,600-slide
>   list instead of 80 each. Easy fix: add
>   `--shard "$SLURM_ARRAY_TASK_ID" --num-shards 20`.
>
> **Should fix before the full run**
> - No `torch.autocast`/mixed precision in `embed()` -- `extract_features.py` uses it
>   for the same kind of forward pass, worth matching for speed.
> - One QC `.jpg` per slide adds ~1,600 extra files on a cluster already near its file
>   quota -- maybe make that opt-in?
> - Could you share the timing/patch-count log from your 7-slide local test? The
>   `--time=08:00:00` budget is currently an unmeasured guess and I'd rather not find
>   out which direction it's wrong in from a live 20-task array job.
>
> Also -- quick architecture question before the real run, not a blocker: this adds a
> second, independent slide-tiling pipeline alongside the existing
> `wsi_pipeline/extract_features.py`, which already does magnification-aware
> tiling + UNI/CTransPath + resumability and already covers LUAD. Want to talk through
> whether the ResNet-50 fallback + QC images should live there instead, so we're not
> maintaining two copies of the segmentation/tiling logic long-term?
>
> Nothing here is a knock on the approach -- the code is clean and easy to follow, this
> is close. Happy to pair on the fixes if useful.

---

## 5-line summary

Verdict: **merge after fixes.** Two concrete blockers, both one-line fixes: (1) the
UNI model ID has the wrong case and fails 100% of the time offline (confirmed by
actually running it against the cached weights) -- fix: lowercase `uni`; (2) the SLURM
array never shards the slide list, so all 20 tasks would redundantly process all 1,600
slides -- fix: pass `--shard`/`--num-shards`. The 40x->20x magnification math and
tiling logic are genuinely correct. No edits to shared training code, no hygiene
issues. Worth a team conversation (not a blocker) on whether this should consolidate
into the existing, already-tested `wsi_pipeline/extract_features.py` instead of staying
a parallel pipeline.
