"""A2 RNA augmentations, applied in training only, after the fold's RNA scaling.

  gene_dropout_p   A2.2  set each gene to 0 with this probability
  rna_noise_std    A2.3  add Gaussian noise with this std (in scaled units)
  pathway_mask_p   A2.1  set each pathway token's input to 0 with this probability
                         (SurvPath only; applied to the token inputs, not the shared vector)
A2.4 / A2.5 (rank / per-gene z-score scaling) are the existing `scaling` key.
Gene dropout and noise act on the one gene vector before it is cut into pathways, so a
gene shared by two pathways gets the same value in both.
"""
from __future__ import annotations

import torch


def augment_genes(x: torch.Tensor, gene_dropout_p: float = 0.0, rna_noise_std: float = 0.0) -> torch.Tensor:
    if gene_dropout_p <= 0 and rna_noise_std <= 0:
        return x
    x = x.clone()
    if rna_noise_std > 0:
        x = x + torch.randn_like(x) * rna_noise_std
    if gene_dropout_p > 0:
        x[torch.rand(x.shape[0]) < gene_dropout_p] = 0.0
    return x


def mask_pathways(pathways: list, pathway_mask_p: float = 0.0) -> list:
    if pathway_mask_p <= 0:
        return pathways
    keep = torch.rand(len(pathways)) >= pathway_mask_p
    return [p if k else torch.zeros_like(p) for p, k in zip(pathways, keep.tolist())]
