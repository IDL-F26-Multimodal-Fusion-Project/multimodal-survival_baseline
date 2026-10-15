# config/

| File | Committed? | What it's for |
|---|---|---|
| `paths.example.env` | yes | Template for personal paths. Copy it. |
| `paths.env` | **no** (gitignored) | Your own copy of the template, filled in. Read by `scripts/narval/env.sh`. |
| `cohorts.txt` | yes | One TCGA cohort code per line -- the shared list `wsi_pipeline/make_manifests.py`, `wsi_pipeline/download_slides.sh` and `wsi_pipeline/run_wsi_baselines.py` all read instead of hardcoding cohorts. |

**How to run:** `cp config/paths.example.env config/paths.env`, edit `PROJ`, then
`source scripts/narval/env.sh`.

Owner: shared.
