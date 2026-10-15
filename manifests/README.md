# manifests/

GDC file manifests: one `gdc_manifest_<cohort>_slides.txt` and one
`gdc_manifest_<cohort>_rna.txt` per cohort, each a tab-separated list of `id, filename,
md5, size, state` for every file GDC has for that cohort.

**How to run:** from the repo root, `python make_project_manifests.py <COHORT>` (e.g.
`LUAD`). Needs internet (login node only). `download_all.sh` runs this automatically
for a whole cohort queue.

**Inputs -> outputs:** a TCGA project code (e.g. `TCGA-LUAD`) -> this folder's two files
for that cohort.

**Covers:** blca, brca, hnsc, kirc, luad, stad, ucec. `coadread`'s manifest lives at the
repo root (`gdc_manifest_coadread.txt`, an older naming convention) and in
`wsi_pipeline/manifests/` instead.

Owner: Samuel, Simbiat (Narval).
