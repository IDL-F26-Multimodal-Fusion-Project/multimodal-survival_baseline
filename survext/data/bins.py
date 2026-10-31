"""Discrete-time survival bins.

main.py computes the bin edges once on the whole cohort, so test-fold death times leak
into the training labels. Here edges come from the training patients of each fold only
(mode="fold"); mode="global" reproduces the old behaviour for ablation S2.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def compute_bin_edges(times, events, n_bins: int = 4, eps: float = 1e-6) -> np.ndarray:
    """Quantiles of the observed death times, then the first and last edges are stretched
    to cover every patient given (same rule as dataset_survival._discretize_survival_months)."""
    times = np.asarray(times, dtype=float)
    events = np.asarray(events, dtype=float)
    death_times = times[events == 1]
    if len(death_times) < n_bins:
        raise ValueError(f"only {len(death_times)} deaths; cannot make {n_bins} bins")
    _, edges = pd.qcut(death_times, q=n_bins, retbins=True, labels=False)
    edges = edges.astype(float)
    edges[0] = times.min() - eps
    edges[-1] = times.max() + eps
    return edges


def assign_bins(times, edges: np.ndarray) -> np.ndarray:
    """Bin index for each time, using [left, right) intervals. Times outside the edges
    (possible for test patients when edges come from the training fold) go to the
    first or last bin."""
    times = np.asarray(times, dtype=float)
    idx = np.searchsorted(edges, times, side="right") - 1
    return np.clip(idx, 0, len(edges) - 2).astype(int)
