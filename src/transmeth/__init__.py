"""TransMeth: pathway methylation subtypes (PMS) of clear cell renal cell carcinoma.

Two models:
- `predict_rna`: TransMeth, the PMS subtype inferred from tumor RNA;
- `predict_pms`: the PMS subtype from DNA methylation (processed probe beta values).

For research use only. The models were validated retrospectively; they are not a medical device and
must not be used to make treatment decisions.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import combat as _combat
from . import io as _io
from . import pms as _pms
from . import qc as _qc
from . import rna as _rna
from ._assets import load_json as _load_json
from .pms import load_pms
from .rna import LABELS, load_transmeth

__version__ = "0.1.0"
__all__ = ["predict_rna", "predict_pms", "load_transmeth", "load_pms", "Prediction", "LABELS"]


@dataclass
class Prediction:
    """Per-sample results (`table`) and a quality-control report (`qc`)."""
    table: pd.DataFrame
    qc: dict = field(default_factory=dict)

    @property
    def warnings(self) -> list[str]:
        return self.qc.get("warnings", [])

    def __repr__(self) -> str:
        counts = self.table["subtype"].value_counts().to_dict()
        return f"Prediction({len(self.table)} samples, {counts}, {len(self.warnings)} warnings)"


def _numeric(df: pd.DataFrame) -> pd.DataFrame:
    return df.apply(pd.to_numeric, errors="coerce")


def predict_rna(expr, platform: str = "rnaseq", batch_correction: bool = False, allow_missing: bool = False,
                samples_in_rows: bool | None = None) -> Prediction:
    """TransMeth score and PMS label of each tumor from its RNA expression.

    Parameters
    ----------
    expr : DataFrame, Series or path
        Gene symbols x samples (TPM/FPKM for RNA-seq, normalized values for microarray), linear or
        log2; raw read counts raise an error (convert them to TPM first). A Series is one sample.
        Orientation is detected unless `samples_in_rows` is given.
    platform : "rnaseq" or "microarray"
        Selects the ComBat reference: TCGA for RNA-seq, Sato (Agilent) for microarray.
    batch_correction : bool, default False
        Off by default: each sample is scored on its own, as for the validation cohort (CPTAC) in the
        paper. If True, the cohort is first harmonized to the reference with ComBat, as for the
        clinical trials in the paper; this needs genome-wide expression and is reliable from about
        50 tumors (benchmarks/02).
    allow_missing : bool
        If True, gene pairs with an unmeasured gene are set to 0 instead of raising an error.
    """
    if platform not in _combat.REFERENCES:
        raise ValueError('platform must be "rnaseq" or "microarray"')
    model = load_transmeth()
    df = _numeric(_io.collapse_duplicates(_io.orient(_io.as_frame(expr), model.genes, samples_in_rows)))
    df, renamed = _io.apply_aliases(df, _load_json("gene_aliases.json"))
    X = df.T
    qc: dict = {"model": "TransMeth", "platform": platform, "n_samples": len(X),
                "renamed_genes": renamed, "warnings": []}

    missing = [g for g in model.genes if g not in X.columns]
    qc["missing_model_genes"] = missing
    if missing and not allow_missing:
        raise ValueError("Model genes not found in the data: " + ", ".join(missing)
                         + ". Check gene symbols, or pass allow_missing=True to score without them.")

    # Raw read counts are refused (same rule as the offline app, web/src/core.js): checked on the model genes.
    vals = X[[g for g in model.genes if g in X.columns]].values
    vals = vals[np.isfinite(vals)]
    if vals.size and np.all(vals == np.round(vals)) and vals.max() > 1000:
        raise ValueError("These values look like raw read counts (whole numbers, large values). TransMeth needs TPM "
                         "or FPKM for RNA-seq, or normalized intensities for microarray. Convert the counts to TPM "
                         "over the whole transcriptome, then score again.")

    if batch_correction not in (True, False):
        raise ValueError("batch_correction must be True or False")
    use = bool(batch_correction)
    if use:
        if len(X) < 2:
            raise ValueError("Batch correction needs at least two samples.")
        if len(X) < _qc.N_MIN:
            _qc.warn(qc, "Batch correction on fewer than 50 tumors: ComBat estimates are unstable and can "
                         "remove real biological differences between samples.")
        if len(_combat.shared_genes(X, platform)) < _qc.G_MIN:
            _qc.warn(qc, "Batch correction needs genome-wide expression; too few genes are shared with the "
                         "reference for stable estimates.")
    reason = None if use else "not requested"

    if use:
        Xs = _combat.combat_to_reference(_combat.safe_log2(X), platform)
        qc["batch_correction"] = {"applied": True, "reference": _combat.REFERENCES[platform].upper()}
        qc["scale"] = "log2 (ComBat-adjusted)"
    else:
        Xs = X
        qc["batch_correction"] = {"applied": False, "reason": reason}
        qc["scale"] = "log2 as supplied" if _rna.is_log_scale(X[[g for g in model.genes if g in X]]) \
            else "linear, transformed to log2(x + 1)"

    Z = _rna.pair_matrix(Xs, model.pairs, fill_missing=allow_missing)
    nan = Z.isna()
    if nan.values.any():
        if not allow_missing:
            raise ValueError("Some samples have missing values in model genes. "
                             "Pass allow_missing=True to score them without these genes.")
        Z = Z.fillna(0.0)
    n_filled = nan.sum(axis=1) + sum(any(g in missing for g in p.split(_rna.PAIR_SEP)) for p in model.pairs)
    p = [_rna._sigmoid(Z.values @ np.asarray(model.coef[k]) + model.intercept.get(k, 0.0)) for k in model.coef]
    score = pd.Series(sum(p) / len(p), index=Z.index)
    if (n_filled > 0).any():
        _qc.warn(qc, "Some gene pairs could not be computed and were set to 0. Scores keep their ranking, "
                     "but labels change for about one tumor in four even when a single model gene is missing; "
                     "treat the labels of the affected samples with caution.")
    table = pd.DataFrame({"score": score, "subtype": model.label(score).map(LABELS),
                          "n_pairs_filled": n_filled.astype(int)})
    table.index.name = "sample"
    return Prediction(table, qc)


def predict_pms(beta, level: str = "auto", samples_in_rows: bool | None = None) -> Prediction:
    """PMS subtype of each tumor from DNA methylation.

    Parameters
    ----------
    beta : DataFrame or path
        Processed (quality-controlled, normalized) beta values, probes x samples (Illumina 450K,
        EPIC or EPIC v2 IDs) or gene symbols x samples (gene-level beta).
    level : "auto", "probe" or "gene"
        "auto" (default) counts the row IDs that are Illumina probe IDs and those that are model gene
        symbols, and takes the probe level when probes are at least as many (as the offline app does).
    """
    if level not in ("auto", "probe", "gene"):
        raise ValueError('level must be "auto", "probe" or "gene"')
    clf = load_pms()
    df = _io.as_frame(beta)
    if level == "auto":
        probe_ids, genes = set(_pms._assets.probe_gene_map().probe_id), _pms.model_genes()
        df = _io.orient(df, probe_ids | genes, samples_in_rows)
        ids = [_io._EPIC_V2.sub("", i) for i in df.index]
        n_probe, n_gene = sum(i in probe_ids for i in ids), sum(i in genes for i in ids)
        level = "probe" if n_probe > 0 and n_probe >= n_gene else "gene"
        samples_in_rows = False  # already oriented
    qc: dict = {"model": "PMS", "level": level, "warnings": []}
    if level == "probe":
        pmap = _pms._assets.probe_gene_map()
        df = _io.orient(df, set(pmap.probe_id), samples_in_rows)
        df = _numeric(_io.clean_probe_ids(df))
        have = set(df.index)
        all_probes = set(pmap.probe_id)
        model_probes = set(pmap.loc[pmap.gene_symbol.isin(_pms.model_genes()), "probe_id"])
        qc["promoter_probes_matched"] = len(all_probes & have) / len(all_probes)
        qc["model_probes_matched"] = len(model_probes & have) / len(model_probes)
        gb = _pms.probes_to_genes(df)
    else:
        gb = _numeric(_io.collapse_duplicates(_io.orient(df, _pms.model_genes(), samples_in_rows)))
        gb = gb.loc[[g for g in gb.index if g in _pms.model_genes()]]
    qc["n_samples"] = gb.shape[1]
    v = gb.values[np.isfinite(gb.values)]
    if v.size == 0:
        raise ValueError("None of the model's promoter probes or genes were found in the data.")
    if v.min() < 0 or v.max() > 1:
        raise ValueError("Values outside [0, 1]: predict_pms expects beta values, not M-values.")

    qc["gene_coverage"] = len(gb) / len(_pms.model_genes())
    present = set(gb.index)
    qc["pathway_coverage"] = float(np.mean([sum(g in present for g in m) >= _pms.MIN_GENES
                                            for m in _pms.pathway_members().values()]))
    if qc["gene_coverage"] < _qc.MIN_GENE_COVERAGE or qc["pathway_coverage"] < _qc.MIN_PATHWAY_COVERAGE:
        _qc.warn(qc, "Low coverage of the model's genes or pathways; PMS labels may be unreliable.")

    X = _pms.pathway_scores(gb)
    ph, pl = clf.proba(X)
    table = pd.DataFrame({"P_High": ph, "P_Low": pl,
                          "subtype": pd.Series(clf.fuse(ph, pl)).map(LABELS).values,
                          "conflict": (ph >= clf.threshold) & (pl >= clf.threshold)}, index=X.index)
    table.index.name = "sample"
    return Prediction(table, qc)
