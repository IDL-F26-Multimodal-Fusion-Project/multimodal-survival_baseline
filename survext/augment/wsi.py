"""A1 slide augmentations, applied in training only to a patient's sampled patch bag.

All of them act on frozen tile features (no re-extraction). Defaults are off.
  patch_mask_p    A1.2  zero out each sampled patch with this probability
  feat_noise_std  A1.3  add Gaussian noise, scaled per feature by its spread in the bag
  feat_dropout_p  A1.5  element-wise dropout on the features (inverted scaling)
  slide_drop_p    A1.4  for patients with several slides, drop each slide with this
                        probability (at least one is always kept); see select_slides
A1.1 (fewer patches per epoch) is the existing n_patches key.
"""
from __future__ import annotations

import numpy as np
import torch


def select_slides(slides: list, slide_drop_p: float, rng: np.random.Generator | None = None) -> list:
    if slide_drop_p <= 0 or len(slides) < 2:
        return slides
    draw = rng.random if rng is not None else np.random.random
    keep = [s for s in slides if draw() >= slide_drop_p]
    if keep:
        return keep
    k = rng.integers(len(slides)) if rng is not None else np.random.randint(len(slides))
    return [slides[k]]


def augment_bag(feats: torch.Tensor, patch_mask_p: float = 0.0, feat_noise_std: float = 0.0,
                feat_dropout_p: float = 0.0) -> torch.Tensor:
    """feats [n_patches, dim] -> same shape. Zero-padding rows (main.py style) stay zero
    under masking and dropout; noise is added only to real (non-zero) rows."""
    if patch_mask_p <= 0 and feat_noise_std <= 0 and feat_dropout_p <= 0:
        return feats
    feats = feats.clone()
    real = feats.abs().sum(dim=1) > 0
    if feat_noise_std > 0 and real.any():
        scale = feats[real].std(dim=0, keepdim=True).nan_to_num(0.0)
        feats[real] = feats[real] + torch.randn_like(feats[real]) * feat_noise_std * scale
    if patch_mask_p > 0:
        feats[torch.rand(feats.shape[0]) < patch_mask_p] = 0.0
    if feat_dropout_p > 0:
        feats = torch.nn.functional.dropout(feats, p=feat_dropout_p, training=True)
    return feats
