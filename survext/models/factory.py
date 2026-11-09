"""Build the upstream models (unchanged) and run a forward pass from a survext batch.

The model classes come straight from models/ so R0 here is the same network as main.py.
Extensions (clinical tokens, modality dropout, ...) will be added as new names here.
"""
from __future__ import annotations

import pandas as pd
import torch

from models.model_ABMIL import ABMIL
from models.model_SNNOmics import SNNOmics
from models.model_SurvPath import SurvPath
from survext.models.survpath_ext import SurvPathExt

MODELS = ("survpath", "abmil", "snn", "survpath_ext")
NEEDS_WSI = {"survpath": True, "abmil": True, "snn": False, "survpath_ext": True}
# config keys passed to SurvPathExt (all off by default; see survext/utils/run.py)
EXT_KEYS = ("clin_mode", "clin_vars", "clin_mask_p", "mod_drop_p", "mod_drop_fill", "single_branch", "attn_heads", "attn_blocks")


def build_model(name: str, omic_sizes: list, n_genes: int, n_classes: int = 4,
                wsi_dim: int = 1024, composition_file: str | None = None, **kw):
    if name == "survpath":
        return SurvPath(omic_sizes=omic_sizes, wsi_embedding_dim=wsi_dim, num_classes=n_classes,
                        dropout=kw.get("dropout", 0.1), wsi_projection_dim=kw.get("wsi_projection_dim", 256))
    if name == "abmil":
        # ABMIL reads the number of pathways from df_comp even when fusion is off
        df_comp = pd.read_csv(composition_file, index_col=0).sort_index()
        return ABMIL(omic_input_dim=n_genes, fusion=None, df_comp=df_comp, n_classes=n_classes,
                     wsi_dim=wsi_dim, dim_per_path_1=kw.get("dim_per_path_1", 8),
                     dim_per_path_2=kw.get("dim_per_path_2", 16), device="cpu")
    if name == "snn":
        return SNNOmics(omic_input_dim=n_genes, n_classes=n_classes)
    if name == "survpath_ext":
        return SurvPathExt(omic_sizes=omic_sizes, wsi_embedding_dim=wsi_dim, num_classes=n_classes,
                           dropout=kw.get("dropout", 0.1), wsi_projection_dim=kw.get("wsi_projection_dim", 256),
                           **{k: kw[k] for k in EXT_KEYS if k in kw})
    raise ValueError(f"unknown model {name}; choose from {MODELS}")


def forward(model, name: str, batch: dict, device, drop: str | None = None) -> torch.Tensor:
    """Return logits of shape [1, n_classes]. drop="wsi"/"rna" (survpath_ext only) removes
    that modality, for the missing-modality test."""
    if drop is not None and name != "survpath_ext":
        raise ValueError("drop is only supported for survpath_ext")
    if name == "survpath":
        args = {"x_path": batch["wsi"].to(device), "return_attn": False}
        for i, p in enumerate(batch["pathways"]):
            args[f"x_omic{i + 1}"] = p.to(device)
        out = model(**args)
    elif name == "abmil":
        out = model(data_WSI=batch["wsi"].to(device), data_omics=batch["rna"].to(device), mask=None)
    elif name == "snn":
        out = model(data_omics=batch["rna"].to(device))
    elif name == "survpath_ext":
        out = model(x_path=batch["wsi"].to(device), x_omic=[p.to(device) for p in batch["pathways"]],
                    clinical=batch["clinical"], drop=drop)
    else:
        raise ValueError(name)
    return out.view(1, -1)
