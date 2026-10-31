"""RNA scaling, always fit on the training fold only.

"minmax_global" reproduces main.py exactly: ONE min and ONE max over every gene and
every training patient (the matrix is flattened before MinMaxScaler), mapped to [-1, 1].
It is not per-gene. "zscore_gene" and "rank" are variants for ablations A2.4 / A2.5.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


class RNAScaler:
    def __init__(self, method: str = "minmax_global"):
        if method not in ("minmax_global", "zscore_gene", "rank"):
            raise ValueError(f"unknown scaling method {method}")
        self.method = method

    def fit(self, train: pd.DataFrame) -> "RNAScaler":
        x = train.values.astype(np.float64)
        if self.method == "minmax_global":
            self.lo, self.hi = float(x.min()), float(x.max())
        elif self.method == "zscore_gene":
            self.mu = x.mean(axis=0)
            self.sd = x.std(axis=0)
            self.sd[self.sd == 0] = 1.0
        return self

    def transform(self, df: pd.DataFrame) -> pd.DataFrame:
        x = df.values.astype(np.float64)
        if self.method == "minmax_global":
            y = (x - self.lo) / (self.hi - self.lo) * 2.0 - 1.0
        elif self.method == "zscore_gene":
            y = (x - self.mu) / self.sd
        else:
            # within-patient ranks scaled to [-1, 1]: needs no training statistics
            r = np.argsort(np.argsort(x, axis=1), axis=1).astype(np.float64)
            y = r / max(x.shape[1] - 1, 1) * 2.0 - 1.0
        return pd.DataFrame(y.astype(np.float32), index=df.index, columns=df.columns)
