"""PMS subtype from DNA methylation.

Probe beta -> gene beta (median of the gene's PLS-promoter probes) -> pathway methylation scores
(fraction of the pathway's genes with beta >= 0.2, on the model's locked gene set) -> one-versus-rest
classifier: StandardScaler, then PMS-High vs rest and PMS-Low vs rest logistic regressions, fused at
0.5 (only P_High >= 0.5 -> High; only P_Low >= 0.5 -> Low; neither -> Intermediate; both -> the
larger probability).
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import cache

import numpy as np
import pandas as pd

from . import _assets

THR = 0.2
MIN_GENES = 5


@cache
def pathway_members() -> dict[str, list[str]]:
    """Member genes of each model pathway, restricted to the locked model gene set."""
    return _assets.load_json("kegg186_members.json")


@cache
def model_genes() -> frozenset[str]:
    return frozenset(g for m in pathway_members().values() for g in m)


def probes_to_genes(beta: pd.DataFrame, genes=None) -> pd.DataFrame:
    """Gene-level beta (genes x samples): median of each gene's promoter probes, NaN ignored.
    `genes` restricts the output (default: the model gene set)."""
    genes = model_genes() if genes is None else set(genes)
    pmap = _assets.probe_gene_map()
    m = pmap[pmap.probe_id.isin(beta.index) & pmap.gene_symbol.isin(genes)]
    vals = beta.loc[m.probe_id.values]
    vals.index = m.gene_symbol.values
    return vals.groupby(level=0).median()


def pathway_scores(gene_beta: pd.DataFrame, thr: float = THR, min_genes: int = MIN_GENES) -> pd.DataFrame:
    """Samples x pathways: fraction of each pathway's present genes with beta >= thr.
    A pathway with fewer than `min_genes` present genes scores 0."""
    present = set(gene_beta.index)
    rec = {}
    for name, members in pathway_members().items():
        g = [x for x in members if x in present]
        rec[name] = (gene_beta.loc[g] >= thr).mean(axis=0) if len(g) >= min_genes else 0.0
    return pd.DataFrame(rec, index=gene_beta.columns)


def _sigmoid(x):
    return 1.0 / (1.0 + np.exp(-x))


@dataclass
class PMSClassifier:
    features: list[str]
    mean: np.ndarray
    scale: np.ndarray
    coef_high: np.ndarray
    b_high: float
    coef_low: np.ndarray
    b_low: float
    threshold: float = 0.5

    def proba(self, X: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
        Xs = (X[self.features].values.astype(float) - self.mean) / self.scale
        return _sigmoid(Xs @ self.coef_high + self.b_high), _sigmoid(Xs @ self.coef_low + self.b_low)

    def fuse(self, p_high, p_low) -> np.ndarray:
        hi, lo = p_high >= self.threshold, p_low >= self.threshold
        return np.where(hi & ~lo, "High", np.where(lo & ~hi, "Low", np.where(~hi & ~lo, "Intermediate",
                        np.where(p_high >= p_low, "High", "Low")))).astype(object)

    @classmethod
    def from_dict(cls, d: dict) -> PMSClassifier:
        return cls(features=d["features"], mean=np.array(d["scaler_mean"]), scale=np.array(d["scaler_scale"]),
                   coef_high=np.array(d["c_high"]["coef"]), b_high=float(d["c_high"]["intercept"]),
                   coef_low=np.array(d["c_low"]["coef"]), b_low=float(d["c_low"]["intercept"]),
                   threshold=float(d["threshold"]))


def load_pms() -> PMSClassifier:
    """The fitted PMS one-versus-rest classifier shipped with the package."""
    return PMSClassifier.from_dict(_assets.load_json("pms_ovr.json"))
