"""TransMeth: the PMS subtype from tumor RNA.

Score s = mean over the two training platforms (TCGA RNA-seq, Sato microarray) of
sigmoid(gene-pair log-ratios @ coef). Labels: PMS-Low if s < 0.47, PMS-High if s >= 0.68,
PMS-Int otherwise.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import _assets

PAIR_SEP = "__vs__"
LABELS = {"High": "PMS-High", "Intermediate": "PMS-Int", "Low": "PMS-Low"}


def _sigmoid(x):
    return 1.0 / (1.0 + np.exp(-x))


def to_log2(expr: pd.DataFrame) -> pd.DataFrame:
    """log2(x + 1) when the matrix looks linear-scale (max > 30); otherwise unchanged."""
    return np.log2(expr.clip(lower=0) + 1) if bool(np.nanmax(expr.values) > 30) else expr


def is_log_scale(expr: pd.DataFrame) -> bool:
    return not bool(np.nanmax(expr.values) > 30)


def pair_genes(pairs) -> list[str]:
    return sorted({g for p in pairs for g in p.split(PAIR_SEP)})


def all_pairs(expr_log: pd.DataFrame, genes) -> pd.DataFrame:
    """Every pairwise log-ratio among `genes` (samples x pairs, float32 as in the fitted model)."""
    gc = sorted(genes)
    A = expr_log[gc].values
    idx = {g: i for i, g in enumerate(gc)}
    combos = list(itertools.combinations(gc, 2))
    out = np.empty((len(expr_log), len(combos)), dtype=np.float32)
    for k, (a, b) in enumerate(combos):
        out[:, k] = A[:, idx[a]] - A[:, idx[b]]
    return pd.DataFrame(out, index=expr_log.index, columns=[f"{a}{PAIR_SEP}{b}" for a, b in combos])


def pair_matrix(expr: pd.DataFrame, pairs, fill_missing: bool = False) -> pd.DataFrame:
    """Log-ratios of `pairs` (samples x genes input, linear or log2). A pair with an unmeasured gene
    raises, unless `fill_missing`: it is then 0 (equal expression, no evidence either way)."""
    pairs = list(pairs)
    ok = [p for p in pairs if all(g in expr.columns for g in p.split(PAIR_SEP))]
    if len(ok) == len(pairs):
        genes = pair_genes(pairs)
        return all_pairs(to_log2(expr[genes]), genes)[pairs]
    if not fill_missing:
        miss = sorted(set(pair_genes(pairs)) - set(expr.columns))
        raise KeyError("model genes absent from the expression data: " + ", ".join(miss))
    out = pd.DataFrame(0.0, index=expr.index, columns=pairs)
    if ok:
        genes = pair_genes(ok)
        out[ok] = all_pairs(to_log2(expr[genes]), genes)[ok].values
    return out


@dataclass
class TransMeth:
    pairs: list[str]
    coef: dict[str, list[float]]
    intercept: dict[str, float] = field(default_factory=dict)
    cutoffs: tuple[float, float] = (0.47, 0.68)

    @property
    def genes(self) -> list[str]:
        return pair_genes(self.pairs)

    def score(self, expr: pd.DataFrame, fill_missing: bool = False) -> pd.Series:
        """P(PMS-High) of each sample (expr: samples x genes, linear or log2)."""
        Z = pair_matrix(expr, self.pairs, fill_missing).values
        p = [_sigmoid(Z @ np.asarray(self.coef[k]) + self.intercept.get(k, 0.0)) for k in self.coef]
        return pd.Series(sum(p) / len(p), index=expr.index, name="score")

    def label(self, score) -> pd.Series:
        t1, t2 = self.cutoffs
        s = pd.Series(score)
        return pd.Series(np.where(s >= t2, "High", np.where(s < t1, "Low", "Intermediate")),
                         index=s.index, name="subtype")

    @classmethod
    def from_dict(cls, d: dict) -> TransMeth:
        return cls(pairs=d["pairs"], coef=d["coef"], intercept=d.get("intercept", {}),
                   cutoffs=tuple(d["cutoffs"]))


def load_transmeth() -> TransMeth:
    """The fitted TransMeth model shipped with the package."""
    return TransMeth.from_dict(_assets.load_json("transmeth.json"))
