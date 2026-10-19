# 11-785 Project: Generalizable Multimodal Cancer Survival Prediction

This is an 11-785 (IDL) team project: predicting overall survival for three TCGA cancer
cohorts -- **LUAD** (lung), **KIRC** (kidney), **UCEC** (uterine) -- from three data types per
patient: a diagnostic whole-slide image, bulk RNA-seq, and clinical data. It builds on
SurvPath (Jaume et al., CVPR 2024, https://github.com/mahmoodlab/SurvPath), released under
GPLv3; the original SurvPath README is kept below this section. We evaluate with
hospital-held-out 5-fold cross-validation and later test on CPTAC. Due Dec 5, 2026.

*Last updated: 2026-10-15.*

## Start here

**(a) On Narval** (Samuel, Simbiat -- the only two with cluster access), 5 steps:
```bash
git clone git@github.com:IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline.git
cd multimodal-survival_baseline
cp config/paths.example.env config/paths.env   # then edit PROJ to your clone path
bash scripts/narval/setup_env.sh                # one-time: builds the venv (~15 min)
source scripts/narval/env.sh                    # every session, before anything else
```
Then see `docs/narval_access.md` to get read access to Samuel's scratch/project data, and
`wsi_pipeline/README.md` for the slide -> features -> training pipeline.

**(b) Off-cluster** (Goodness, Peter -- laptop or Colab), 3 steps:
```bash
git clone git@github.com:IDL-F26-Multimodal-Fusion-Project/multimodal-survival_baseline.git
cd multimodal-survival_baseline
pip install -r scripts/narval/requirements-local.txt
```
You work on small exported CSVs/features that Samuel or Simbiat push to you, not the raw
slides (see "Where data lives" below). Request compute or data work through `jobs/`.

## Repo map

| Folder | What's here | Owner lane |
|---|---|---|
| `config/` | path and cohort config, shared by every script | shared |
| `main.py`, `models/`, `utils/`, `datasets/`, `custom_optims/` | SurvPath training code: entrypoint, model zoo, training loop, dataset loader, optimizers | Samuel (fusion model), Goodness (attention-MIL) |
| `wsi_pipeline/` | slide download, tiling, CTransPath/UNI feature extraction, WSI baseline training | Goodness |
| `datasets_csv/` | clinical, metadata, RNA and pathway-composition CSVs | Simbiat (RNA/clinical), Peter (labels) |
| `splits/` | site-held-out 5-fold CV splits | Peter |
| `manifests/` | GDC file manifests (slides + RNA) per cohort | Samuel, Simbiat |
| `scripts/` | SurvPath's original per-model shell launchers, plus `scripts/narval/` (environment setup) | shared |
| `slurm/` | generic SLURM job templates (`gpu.sbatch`, `cpu.sbatch`) | Samuel, Simbiat |
| `jobs/` | job-request handoff for Goodness/Peter (see `jobs/README.md`) | shared |
| `docs/` | setup and reference docs, including audit reports | shared |
| `slurm_logs/` | raw SLURM job output (gitignored contents) | whoever submits |
| `support/` | the SurvPath paper figure | n/a |

## Where data lives

Nothing in this list is in git -- `.gitignore` excludes slides, features, checkpoints and
results. Paths are environment variables, set in `config/paths.env` (your own copy; see
`config/paths.example.env`) and loaded by `source scripts/narval/env.sh`.

| Variable | What it holds | Who can read it |
|---|---|---|
| `SLIDES_ROOT` | raw `.svs` slides (LUAD/KIRC/UCEC + the 5-cohort SurvPath reproduction) | Samuel, Simbiat (Narval only) |
| `RNA_ROOT` | raw RNA-seq STAR-Counts `.tsv` files | Samuel, Simbiat |
| `FEATURES_ROOT` | extracted CTransPath/UNI patch features | Samuel, Simbiat |
| `RESULTS_ROOT` | training results, summary CSVs | Samuel, Simbiat; Goodness/Peter get copies pushed via `jobs/` |
| `HF_HOME` | cached UNI/CTransPath weights (offline after first download) | Samuel, Simbiat |

Narval access to Samuel's files is a **separate permission step**, not something cloning
the repo gives you -- see `docs/narval_access.md`.

## Conventions everyone must follow

- `censorship = 1 - event`: **`censorship == 0` means the death was observed**; `censorship == 1` means censored (alive / lost to follow-up).
- `case_id` = the first 12 characters of the TCGA barcode (one per patient).
- `site` (tissue source site) = barcode characters 6-7; folds are held out by site, not randomly.
- Survival time is in **months**.

## How to submit work

- Work on a branch named for your lane (e.g. `samuel/...`, `goodness/...`), open a pull
  request against `main`. Never commit directly to `main`.
- Narval-side changes: validate with `bash -n` and `sbatch --test-only` before asking
  Samuel/Simbiat to actually run anything.
- Off-cluster work that needs Narval compute or data: open a request in `jobs/` (see
  `jobs/README.md`) instead of asking over chat, so it's tracked.

## Current status

See `docs/audits/phase1_audit_2026-10-15.md` for the full picture. Short version:

| Deliverable | Status |
|---|---|
| All TCGA diagnostic slides present and verified | Done (LUAD/KIRC/UCEC: 541/519/566 slides, 0 missing vs. manifest) |
| Manifest joining slides/RNA/clinical | Done -- frozen patient table + per-cohort metadata/clinical CSVs for LUAD/KIRC/UCEC (461/508/501 final patients); see `docs/patient_join.md` |
| Shared env | Done and documented here (`scripts/narval/env.sh`) |
| Repo skeleton + SLURM templates | Done for the 5-cohort reproduction; LUAD/KIRC/UCEC wired in, not yet run |
| UNI usable offline | Done and verified (loads on CPU, correct 1024-dim output) |
| CPTAC | Access confirmed, not yet downloaded in full -- see `docs/cptac_access.md` |

---
# Code for Modeling Dense Multimodal Interactions Between Biological Pathways and Histology for Survival Prediction

Welcome to the official GitHub repository for our CVPR 2024 paper, "Modeling Dense Multimodal Interactions Between Biological Pathways and Histology for Survival Prediction". This project was developed by the [Mahmood Lab](https://faisal.ai/) at Harvard Medical School and Brigham and Women's Hospital. Preprint can be accessed [here](https://arxiv.org/abs/2304.06819).

![Alt text for the image](support/overview.png "Optional title")

## Highlights
In our study, we explore the integration of whole-slide images (WSIs) and bulk transcriptomics to enhance patient survival prediction and interpretability. We focus on addressing two key challenges: (1) devising a method for meaningful tokenization of transcriptomics data and (2) capturing dense multimodal interactions between WSIs and transcriptomics. Our proposed model, *SurvPath*, leverages biological pathway tokens from transcriptomics and histology patch tokens from WSIs, facilitating memory-effective fusion through a multimodal Transformer. SurvPath surpasses unimodal and multimodal baselines across five datasets from The Cancer Genome Atlas, showcasing state-of-the-art performance. Furthermore, our interpretability framework identifies critical multimodal prognostic factors, offering deeper insights into genotype-phenotype interactions and underlying biological mechanisms.

## Installation Guide for Linux (using anaconda)
### Pre-requisities: 
- Linux (Tested on Ubuntu 18.04)
- NVIDIA GPU (Tested on Nvidia GeForce RTX 2080 Ti x 16) with CUDA 11.0 and cuDNN 7.5
- Python (3.8.13), h5py (2.10.0), matplotlib (3.6.3), numpy (1.21.6), opencv-python (4.5.1.48), openslide-python (1.2.0), openslide (3.4.1), pandas (1.4.2), pillow (9.0.1), PyTorch (1.6.5), scikit-learn (1.2.1), scipy (1.9.0), torchvision (0.13.1), captum (0.6.0), shap (0.41.0)

### Downloading TCGA Data and Pathways Compositions 
To download diagnostic WSIs (formatted as .svs files), molecular feature data and other clinical metadata, please refer Â to theÂ [NIH Genomic Data Commons Data Portal](https://portal.gdc.cancer.gov)and theÂ [cBioPortal](https://www.cbioportal.org/). WSIs for each cancer type can be downloaded using theÂ [GDC Data Transfer Tool](https://docs.gdc.cancer.gov/Data_Transfer_Tool/Users_Guide/Data_Download_and_Upload/). To get the pathway compositions for 50 Hallmarks, refer to [MsigDB](https://www.gsea-msigdb.org/gsea/msigdb/human/genesets.jsp?collection=H). To get the Reactome pathway compositions, refer to [PARADIGM](http://paradigm.five3genomics.com)

## Processing Whole Slide Images 
To process Whole Slide Images (WSIs), first, the tissue regions in each biopsy slide are segmented using Otsu's Segmentation on a downsampled WSI using OpenSlide. The 256 x 256 patches without spatial overlapping are extracted from the segmented tissue regions at the desired magnification. Consequently, an SSL pretrained Swin Transformer [CTransPath](https://github.com/Xiyue-Wang/TransPath) is used to encode raw image patches into 768-dim feature vectors, which we then save as .pt files for each WSI. The extracted features then serve as input (in a .pt file) to the network. All pre-processing of WSIs is done using the [CLAM toolbox](https://github.com/mahmoodlab/CLAM).

## Transcriptomics and Pathway Compositions
We downloaded raw RNA-seq abundance data for the TCGA cohorts from the [Xena database](https://www.nature.com/articles/s41587-020-0546-8) and performed normalization in the dataset class. The raw data is included as CSV files [`datasets_csv`](https://github.com/ajv012/SurvPath/tree/main/datasets_csv/raw_rna_data/combine). Xena database was also used to access disease specific survival and associated censorhsip. Using the Reactome and MSigDB Hallmarks pathway compositions, we selected pathways that had more than 90% of transcriptomics data available. The compositions can be found at [`metadata`](https://github.com/ajv012/SurvPath/blob/main/datasets_csv/metadata/combine_signatures.csv).  

## Training-Validation Splits 
For evaluating the algorithm's performance, we  partitioned each dataset using 5-fold cross-validation (stratified by the site of histology slide collection). Splits for each cancer type are found in the [`splits`](https://github.com/ajv012/SurvPath/tree/main/splits/5foldcv)Â folder, which each containÂ **splits_{k}.csv**Â for k = 1 to 5. In eachÂ **splits_{k}.csv**, the first column corresponds to the TCGA Case IDs used for training, and the second column corresponds to the TCGA Case IDs used for validation. Slides from one case are not distributed across training and validation sets. Alternatively, one could define their own splits, however, the files would need to be defined in this format. The dataset loader for using these train-val splits are defined in theÂ `return_splits`Â function in theÂ `SurvivalDatasetFactory`.

## Running Experiments 
Refer to [`scripts`]([https://github.com/ajv012/SurvPath/tree/main/scripts](https://github.com/mahmoodlab/SurvPath/tree/main/scripts)) folder for source files to train SurvPath and the baselines presented in the paper. Refer to the paper to find the hyperparameters required for training. 

## Issues 
- The preferred mode of communication is via GitHub issues.
- If GitHub issues are inappropriate, email `avaidya@mit.edu` (and cc `gjaume@bwh.harvard.edu`). 
- Immediate response to minor issues may not be available.

## License and Usage 
If you find our work useful in your research, please consider citing our paper at:

```
@article{jaume2023modeling,
  title={Modeling Dense Multimodal Interactions Between Biological Pathways and Histology for Survival Prediction},
  author={Jaume, Guillaume and Vaidya, Anurag and Chen, Richard and Williamson, Drew and Liang, Paul and Mahmood, Faisal},
  journal={Proceedings of the IEEE/CVF Conference on Computer Vision and Pattern Recognition (CVPR)},
  year={2024}
}
```

[Mahmood Lab](https://faisal.ai) - This code is made available under the GPLv3 License and is available for non-commercial academic purposes.

