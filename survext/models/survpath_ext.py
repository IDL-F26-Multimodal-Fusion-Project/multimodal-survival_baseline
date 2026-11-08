"""SurvPath with extensions, built on the upstream class (models/ is not edited).

With every switch off, SurvPathExt is the same network as models/model_SurvPath.SurvPath,
created in the same order (so the same seed gives the same initial weights): the E1.0
check. Extensions:

E1 clinical data (clin_mode):
  "tokens": one token per clinical variable (age, stage, grade), joined to the pathway
            group, so they attend to pathways and patches, and patches attend to them
            (SurvPath's MMAttention treats the first `num_pathways` tokens as that group).
            Their post-attention mean is a third input to the risk head.
  "late":   the same clinical tokens skip attention; their mean, projected, is concatenated
            to the head input (late fusion).
  clin_vars picks the variables (leave-one-variable-out); clin_mask_p replaces each
  variable by its "unknown" value with that probability during training.

E2 modality dropout (mod_drop_p, mod_drop_fill):
  During training, with probability p the slide is removed, and with another p the RNA
  is removed (never both). A removed slide becomes one "missing slide" token; removed RNA
  becomes one "missing" token per pathway. fill "token": learned tokens (start at zero);
  fill "zero": fixed zeros. forward(drop="wsi" | "rna") removes a modality at test time
  (S4 missing-modality test); models trained without learned tokens use zeros there.
"""
from __future__ import annotations

import torch
from torch import nn

from models.layers.cross_attention import FeedForward, MMAttentionLayer
from models.model_SurvPath import SurvPath

CLIN_VARS = ("age", "stage", "grade")
N_CODES = 5  # stage / grade codes 0-3, 4 = unknown (survext.data.cohort)


class ClinicalEncoder(nn.Module):
    """One d-dim token per variable. Age: linear on (age - 60) / 10, learned token when
    missing. Stage, grade: embedding tables whose code 4 is "unknown"."""

    def __init__(self, dim: int, variables=CLIN_VARS, mask_p: float = 0.0):
        super().__init__()
        unknown = set(variables) - set(CLIN_VARS)
        if unknown:
            raise ValueError(f"unknown clinical variables {sorted(unknown)}")
        self.variables, self.mask_p = list(variables), mask_p
        if "age" in self.variables:
            self.age_proj = nn.Linear(1, dim)
            self.age_missing = nn.Parameter(torch.zeros(dim))
        self.emb = nn.ModuleDict({v: nn.Embedding(N_CODES, dim) for v in self.variables if v != "age"})

    def forward(self, clinical: list, device) -> torch.Tensor:
        vals = clinical[0]  # batch size 1
        toks = []
        for v in self.variables:
            masked = self.training and self.mask_p > 0 and float(torch.rand(())) < self.mask_p
            if v == "age":
                a = float(vals["age"])
                if masked or a != a:  # NaN = missing
                    toks.append(self.age_missing)
                else:
                    toks.append(self.age_proj(torch.tensor([(a - 60.0) / 10.0], device=device)))
            else:
                code = 4 if masked else int(vals[v])
                toks.append(self.emb[v](torch.tensor(code, device=device)))
        return torch.stack(toks).unsqueeze(0)  # [1, V, dim]


class SurvPathExt(SurvPath):
    def __init__(self, omic_sizes, wsi_embedding_dim=1024, num_classes=4, dropout=0.1,
                 wsi_projection_dim=256, clin_mode: str = "none", clin_vars=CLIN_VARS,
                 clin_mask_p: float = 0.0, mod_drop_p: float = 0.0, mod_drop_fill: str = "token",
                 single_branch: str | None = None, attn_heads: int = 1, attn_blocks: int = 1):
        super().__init__(omic_sizes=omic_sizes, wsi_embedding_dim=wsi_embedding_dim, dropout=dropout,
                         num_classes=num_classes, wsi_projection_dim=wsi_projection_dim)
        if clin_mode not in ("none", "tokens", "late"):
            raise ValueError(f"clin_mode {clin_mode}")
        if mod_drop_fill not in ("token", "zero") or not 0 <= mod_drop_p <= 0.5:
            raise ValueError(f"mod_drop_p {mod_drop_p} / mod_drop_fill {mod_drop_fill}")
        d, half = wsi_projection_dim, wsi_projection_dim // 2
        self.n_path, self.clin_mode = len(omic_sizes), clin_mode
        self.n_clin_tok = len(clin_vars) if clin_mode == "tokens" else 0
        if clin_mode != "none":
            self.clin = ClinicalEncoder(d, clin_vars, clin_mask_p)
            if clin_mode == "tokens":
                # pathway group = pathways + clinical tokens
                self.cross_attender = MMAttentionLayer(dim=d, dim_head=half, heads=1, residual=False,
                                                       dropout=0.1, num_pathways=self.n_path + self.n_clin_tok)
            else:
                self.clin_proj = nn.Sequential(nn.Linear(d, half), nn.ReLU())
            self.to_logits = nn.Sequential(nn.Linear(d + half, d // 4), nn.ReLU(), nn.Linear(d // 4, num_classes))
        if attn_heads not in (1, 2, 4) or attn_blocks not in (1, 2, 3):
            raise ValueError(f"attn_heads {attn_heads} / attn_blocks {attn_blocks}")
        n_group = self.n_path + self.n_clin_tok
        if attn_heads != 1:
            # D4a: same total width (heads x dim_head = 128) split over several heads
            self.cross_attender = MMAttentionLayer(dim=d, dim_head=half // attn_heads, heads=attn_heads,
                                                   residual=False, dropout=0.1, num_pathways=n_group)
        # D4b: extra attention + feed-forward blocks on the 128-wide tokens, with a residual
        self.extra_blocks = nn.ModuleList([
            nn.ModuleList([MMAttentionLayer(dim=half, dim_head=half // attn_heads, heads=attn_heads, residual=False,
                                            dropout=0.1, num_pathways=n_group),
                           FeedForward(half, dropout=dropout), nn.LayerNorm(half)])
            for _ in range(attn_blocks - 1)])
        if single_branch not in (None, "rna", "wsi"):
            raise ValueError(f"single_branch {single_branch}")
        # D3: train and test on one branch only; the other is always removed (zeros)
        self.keep_only = single_branch
        self.mod_drop_p = mod_drop_p
        self.learned_missing = mod_drop_p > 0 and mod_drop_fill == "token"
        if self.learned_missing:  # zero init: no random draws, so the other weights match R0's init
            self.miss_wsi = nn.Parameter(torch.zeros(1, 1, d))
            self.miss_path = nn.Parameter(torch.zeros(1, self.n_path, d))

    def _remove(self, which: str, x: torch.Tensor) -> torch.Tensor:
        if which == "wsi":
            return self.miss_wsi if self.learned_missing else x.new_zeros(1, 1, x.shape[-1])
        return self.miss_path if self.learned_missing else torch.zeros_like(x)

    def forward(self, x_path, x_omic, clinical=None, drop=None):
        h_path = torch.stack([net(x.float()) for net, x in zip(self.sig_networks, x_omic)]).unsqueeze(0)
        wsi = self.wsi_projection_net(x_path)
        if self.keep_only is not None:
            drop = "wsi" if self.keep_only == "rna" else "rna"
        elif drop is None and self.training and self.mod_drop_p > 0:
            u = float(torch.rand(()))
            drop = "wsi" if u < self.mod_drop_p else ("rna" if u < 2 * self.mod_drop_p else None)
        if drop == "wsi":
            wsi = self._remove("wsi", wsi)
        elif drop == "rna":
            h_path = self._remove("rna", h_path)
        elif drop is not None:
            raise ValueError(f"drop {drop}")
        c = self.clin(clinical, x_path.device) if self.clin_mode != "none" else None

        group = [h_path, c] if self.clin_mode == "tokens" else [h_path]
        tokens = self.identity(torch.cat(group + [wsi], dim=1))
        mm = self.cross_attender(x=tokens, mask=None, return_attention=False)
        mm = self.layer_norm(self.feed_forward(mm))
        for attn, ff, ln in self.extra_blocks:
            mm = mm + ln(ff(attn(x=mm, mask=None, return_attention=False)))

        P, G = self.n_path, self.n_path + self.n_clin_tok
        parts = [mm[:, :P].mean(dim=1)]
        if self.clin_mode == "tokens":
            parts.append(mm[:, P:G].mean(dim=1))
        elif self.clin_mode == "late":
            parts.append(self.clin_proj(c.mean(dim=1)))
        parts.append(mm[:, G:].mean(dim=1))
        return self.to_logits(torch.cat(parts, dim=1))
