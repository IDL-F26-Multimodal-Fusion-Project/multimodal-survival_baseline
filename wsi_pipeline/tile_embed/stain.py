"""A4: Macenko stain normalisation, fit once per slide, applied to every tile before embedding.

Macenko et al. (ISBI 2009), as in common implementations (e.g. torchstain): RGB -> optical
density (OD); drop near-transparent pixels (OD < beta in any channel); the two stain vectors
are the extreme angles (alpha / 100 - alpha percentiles) of the OD pixels projected on the
plane of the two largest eigenvectors; concentrations by least squares, scaled so their 99th
percentile matches the reference. The reference stain matrix and maximum concentrations are
the standard Macenko values, so every slide (TCGA and CPTAC) is mapped to the same stain.

Fitting per slide (on a fixed sample of its tissue tiles) rather than per tile keeps one
colour transform per slide and avoids unstable fits on tiles with little stain.
"""
from __future__ import annotations

import numpy as np

IO = 240.0
ALPHA = 1.0
BETA = 0.15
HE_REF = np.array([[0.5626, 0.2159],
                   [0.7201, 0.8012],
                   [0.4062, 0.5581]])
MAXC_REF = np.array([1.9705, 1.0308])


def _od(rgb: np.ndarray) -> np.ndarray:
    return -np.log((rgb.reshape(-1, 3).astype(np.float64) + 1.0) / IO)


def fit(tiles: list, max_pixels: int = 2_000_000, seed: int = 0):
    """tiles: uint8 [H, W, 3] arrays from one slide -> (HE [3, 2], maxC [2])."""
    od = np.concatenate([_od(t) for t in tiles])
    tissue = od[~np.any(od < BETA, axis=1)]
    if len(tissue) < 10_000:
        raise ValueError(f"too few stained pixels to fit ({len(tissue)})")
    if len(tissue) > max_pixels:
        tissue = tissue[np.random.default_rng(seed).choice(len(tissue), max_pixels, replace=False)]
    _, vecs = np.linalg.eigh(np.cov(tissue.T))
    plane = vecs[:, 1:3]
    proj = tissue @ plane
    phi = np.arctan2(proj[:, 1], proj[:, 0])
    lo, hi = np.percentile(phi, ALPHA), np.percentile(phi, 100 - ALPHA)
    v1 = plane @ np.array([np.cos(lo), np.sin(lo)])
    v2 = plane @ np.array([np.cos(hi), np.sin(hi)])
    he = np.stack([v1, v2], axis=1) if v1[0] > v2[0] else np.stack([v2, v1], axis=1)  # haematoxylin first
    he = he * np.sign(he.sum(axis=0, keepdims=True))      # eigenvector signs are arbitrary: make both positive
    he = he / np.linalg.norm(he, axis=0, keepdims=True)
    conc = np.linalg.lstsq(he, tissue.T, rcond=None)[0]
    maxc = np.percentile(conc, 99, axis=1)
    if np.any(maxc <= 0):
        raise ValueError("degenerate stain concentrations")
    return he, maxc


def apply(tile: np.ndarray, he: np.ndarray, maxc: np.ndarray) -> np.ndarray:
    """uint8 [H, W, 3] -> uint8 [H, W, 3] in the reference stain."""
    conc = np.linalg.pinv(he) @ _od(tile).T
    conc *= (MAXC_REF / maxc)[:, None]
    out = IO * np.exp(-HE_REF @ conc)
    return np.clip(out.T, 0, 255).reshape(tile.shape).astype(np.uint8)
