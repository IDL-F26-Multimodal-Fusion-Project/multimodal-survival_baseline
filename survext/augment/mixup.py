"""A3 within-bin mixup for one patient bag (training only).

With probability mixup_p a training patient is mixed with a random partner from the same
(survival bin, censorship) class, so the label is unchanged: the discrete-time NLL loss
uses only the bin and the censorship. lambda ~ Beta(alpha, alpha), folded to >= 0.5 so the
patient stays the majority:
  RNA     lambda * x_i + (1 - lambda) * x_j
  slides  a lambda share of patient i's sampled patches plus the rest from patient j
          (patch sets are mixed, not averaged: MIL bags have no patch correspondence)
  time    lambda * t_i + (1 - lambda) * t_j (recorded only; not used by the loss)
"""
from __future__ import annotations

import numpy as np
import torch


def draw_lambda(alpha: float, rng=np.random) -> float:
    lam = float(rng.beta(alpha, alpha))
    return max(lam, 1.0 - lam)


def mix_bags(a: torch.Tensor, b: torch.Tensor, lam: float) -> torch.Tensor:
    """a, b [n, dim] (same n after sampling/padding) -> [n, dim]."""
    n = a.shape[0]
    k = int(round(lam * n))
    ia = torch.randperm(n)[:k]
    ib = torch.randperm(b.shape[0])[: n - k]
    return torch.cat([a[ia], b[ib]], dim=0)
