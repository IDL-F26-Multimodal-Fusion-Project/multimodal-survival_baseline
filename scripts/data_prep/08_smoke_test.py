"""Phase 1 patient join, smoke test: instantiate the repo's survival dataset class for
tcga_luad (type_of_path hallmarks) with the new files, no training, and confirm:
  1. SurvivalDatasetFactory builds correctly and every one of the 50 Hallmark pathways
     intersects with at least one gene in our rna_clean.csv (omic_sizes all > 0) --
     "the pathway composition matches the RNA columns."
  2. A SurvivalDataset sample loads with the expected shape (modality="omics", which
     doesn't need WSI .pt feature files -- none exist for LUAD yet, that's a different,
     later Phase).

Does not use main.py's return_splits (no splits/ exist for luad yet -- Peter builds
those); builds the minimal pieces _get_split_from_df would, by hand, for one modality.

Usage (from repo root):
    source scripts/narval/env.sh
    python scripts/data_prep/08_smoke_test.py
"""
import os
import sys

import numpy as np
import pandas as pd
from sklearn.preprocessing import MinMaxScaler

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, REPO_ROOT)

from datasets.dataset_survival import SurvivalDatasetFactory, SurvivalDataset  # noqa: E402


def main():
    os.chdir(REPO_ROOT)  # signatures.csv etc. are read with repo-relative paths

    factory = SurvivalDatasetFactory(
        study="tcga_luad",
        label_file="datasets_csv/metadata/tcga_luad.csv",
        omics_dir="datasets_csv/raw_rna_data/hallmarks/luad",
        seed=1,
        print_info=True,
        n_bins=4,
        label_col="survival_months",  # OS: complete for every in_final_cohort LUAD
                                       # patient. survival_months_dss has 44 NaN rows for
                                       # LUAD (see docs/patient_join.md) and crashes here
                                       # with "ValueError: cannot convert float NaN to
                                       # integer" at the disc_labels.astype(int) cast in
                                       # _discretize_survival_months -- confirmed by
                                       # actually running it with label_col=
                                       # "survival_months_dss", not guessed.
        is_mcat=False,
        is_survpath=True,
        type_of_pathway="hallmarks",
    )

    print(f"\nfactory built: {len(factory.label_data)} slide rows, "
          f"{factory.all_modalities['rna'].shape} rna matrix (patients x genes)")
    print(f"omic_sizes (genes per Hallmark pathway, intersected with rna columns): "
          f"min={min(factory.omic_sizes)}, max={max(factory.omic_sizes)}, "
          f"n_pathways={len(factory.omic_sizes)}")
    assert len(factory.omic_sizes) == 50, f"expected 50 Hallmark pathways, got {len(factory.omic_sizes)}"
    assert all(s > 0 for s in factory.omic_sizes), "a pathway has 0 intersected genes -- would break downstream models"
    print("PASS: all 50 Hallmark pathways have >=1 gene present in rna_clean.csv")

    rna_cols = set(factory.all_modalities["rna"].columns)
    pathway_union = set(g for names in factory.omic_names for g in names)
    print(f"pathway-token gene union: {len(pathway_union)} genes, all subset of rna columns: "
          f"{pathway_union.issubset(rna_cols)}")
    assert pathway_union.issubset(rna_cols)
    print("PASS: pathway composition is consistent with the RNA columns actually present")

    # --- build one SurvivalDataset by hand (modality="omics", no WSI needed), mirroring
    # the relevant parts of SurvivalDatasetFactory._get_split_from_df ---
    rna_df = factory.all_modalities["rna"].copy()
    rna_df["temp_index"] = rna_df.index
    rna_df.reset_index(drop=True, inplace=True)

    clinical_for_dataset = factory.clinical_data.set_index("case_id").replace(np.nan, "N/A")
    clinical_for_dataset = clinical_for_dataset[~clinical_for_dataset.index.duplicated(keep="first")]

    # fit+apply a MinMaxScaler exactly as training would (sanity: no NaN survives this,
    # now that 05_build_rna_matrix.py drops rather than NaN-fills missing genes)
    df_for_norm = rna_df.drop(columns="temp_index")
    flat = df_for_norm.values.flatten().reshape(-1, 1)
    assert not np.isnan(flat).any(), "NaN found in the hallmarks matrix -- would corrupt the scaler fit"
    scaler = MinMaxScaler(feature_range=(-1, 1)).fit(flat)
    normed = scaler.transform(flat).reshape(df_for_norm.shape)
    normed_df = pd.DataFrame(normed, columns=df_for_norm.columns)
    normed_df["temp_index"] = rna_df["temp_index"]
    print("PASS: MinMaxScaler fit/transform on the full hallmarks matrix produced no NaN")

    dataset = SurvivalDataset(
        split_key="train",
        fold=0,
        study_name="tcga_luad",
        modality="omics",
        patient_dict=factory.patient_dict,
        metadata=factory.label_data,
        omics_data_dict={"rna": normed_df},
        data_dir=None,  # modality="omics" never touches slide features
        num_classes=factory.num_classes,
        label_col=factory.label_col,
        censorship_var=factory.censorship_var,
        clinical_data=clinical_for_dataset,
        omic_names=factory.omic_names,
        sample=False,
    )
    print(f"\ndataset length: {len(dataset)}")
    sample = dataset[0]
    wsi_placeholder, omics_tensor, label, event_time, c, clinical_data = sample
    print(f"sample 0: omics_tensor shape={tuple(omics_tensor.shape)}, label={label.item()}, "
          f"event_time={event_time.item():.2f}, censorship={c.item()}, clinical={clinical_data}")
    expected_genes = factory.all_modalities["rna"].shape[1]
    assert omics_tensor.shape[0] == expected_genes, \
        f"expected {expected_genes} genes in the omics tensor, got {omics_tensor.shape[0]}"
    print(f"PASS: one sample loads with the expected shape ({expected_genes} genes)")


if __name__ == "__main__":
    main()
