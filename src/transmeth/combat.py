"""ComBat against a reference batch, exactly as the trials were harmonized in the paper.

neuroCombat with the reference cohort as `ref_batch` (empirical Bayes, parametric, mean and
variance adjusted), on the genes shared by the reference and the input. The reference samples are
left unchanged; only the input is adjusted.
"""
from __future__ import annotations

import contextlib
import io

import numpy as np
import pandas as pd

from . import _assets

REFERENCES = {"rnaseq": "tcga", "microarray": "sato"}
PARAMS = dict(batch_col="batch", ref_batch=1, eb=True, parametric=True, mean_only=False)


def safe_log2(df: pd.DataFrame) -> pd.DataFrame:
    """log2(x + 1) when the maximum is above 100, as before ComBat in the paper."""
    return np.log2(df.clip(lower=0) + 1) if float(np.nanmax(df.values)) > 100 else df.copy()


def _numpy_aliases():
    # neuroCombat 0.2.12 still uses np.int / np.float / np.bool, removed from recent numpy
    for name, typ in (("int", int), ("float", float), ("bool", bool)):
        if not hasattr(np, name):
            setattr(np, name, typ)


def shared_genes(expr: pd.DataFrame, platform: str = "rnaseq") -> list[str]:
    ref = _assets.reference(REFERENCES[platform])
    present = set(expr.columns)
    return [g for g in ref.columns if g in present]


def combat_to_reference(expr: pd.DataFrame, platform: str = "rnaseq") -> pd.DataFrame:
    """expr: samples x genes on the log2 scale. Returns the adjusted samples x shared genes."""
    _numpy_aliases()
    from neuroCombat import neuroCombat

    ref = _assets.reference(REFERENCES[platform])
    genes = shared_genes(expr, platform)
    dat = np.vstack([ref[genes].values, expr[genes].values.astype(float)]).T
    covars = pd.DataFrame({"batch": [1] * len(ref) + [2] * len(expr)})
    with contextlib.redirect_stdout(io.StringIO()):
        res = neuroCombat(dat=dat, covars=covars, **PARAMS)
    return pd.DataFrame(res["data"][:, len(ref):].T, index=expr.index, columns=genes)
