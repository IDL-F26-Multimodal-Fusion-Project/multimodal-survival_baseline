# datasets_csv/

Clinical, metadata, RNA and pathway-composition CSVs that `datasets/dataset_survival.py`
reads to build training data. Column-by-column meaning: `docs/data_dictionary.md`.

| Subfolder | What's here |
|---|---|
| `clinical_data/` | per-patient `case_id, stage, grade, subtype` |
| `metadata/` | per-slide `case_id, slide_id, age, site, survival_months(_dss/_pfi), censorship(_dss/_pfi), is_female, oncotree_code, train` |
| `raw_rna_data/{xena,hallmarks,combine}/` | per-cohort RNA expression tables, in the three pathway-composition variants |
| `pathway_compositions/` | which genes make up each pathway token (Hallmarks, Reactome/xena, and the combined set) |

**Covers today:** blca, brca, coadread, hnsc, stad (released with SurvPath). **Missing:**
luad, kirc, ucec -- the slides and RNA files are downloaded and verified (see
`docs/audits/`), but nothing here joins them to a case_id/survival/censorship label yet.
That's the current top blocker for Phase 1.

Owner: Simbiat (RNA/clinical), Peter (labels feeding `splits/`).
