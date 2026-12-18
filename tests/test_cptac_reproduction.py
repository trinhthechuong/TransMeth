"""CPTAC, the external cohort of both models: the package must reproduce the published results."""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import transmeth as tm
from transmeth import pms

BACK = {v: k for k, v in tm.LABELS.items()}


def test_transmeth_scores_and_labels(cptac_rna, published):
    t = tm.predict_rna(cptac_rna).table
    ref = published["cohort_scores"].loc[t.index]
    assert np.abs(t.score - ref.score).max() < 1e-12
    assert (t.subtype.map(BACK) == ref.transmeth_subtype).all()


def test_transmeth_confusion_and_auc(cptac_rna, published):
    t = tm.predict_rna(cptac_rna).table
    ref = published["cohort_scores"].loc[t.index]
    order = ["Low", "Intermediate", "High"]
    conf = pd.crosstab(ref.methylation_subtype, t.subtype.map(BACK)).reindex(index=order, columns=order)
    assert (conf.values == published["confusion"].loc[order, order].values).all()
    hl = ref.methylation_subtype.isin(["High", "Low"])
    auc = roc_auc_score(ref.methylation_subtype[hl] == "High", t.score[hl])
    m = published["metrics"]
    expected = m[(m.metric == "AUC") & m.group.str.startswith("PMS-High vs PMS-Low")].value.iloc[0]
    assert abs(auc - expected) < 1e-12 and round(auc, 2) == 0.94


def test_pms_gene_beta(cptac_probes, cptac_gene_beta_expected):
    gb = pms.probes_to_genes(cptac_probes)
    exp = cptac_gene_beta_expected
    assert set(gb.index) == set(exp.index)
    assert np.abs(gb.loc[exp.index, exp.columns].values - exp.values).max() < 1e-6


def test_pms_pathway_scores(cptac_probes, published):
    X = pms.pathway_scores(pms.probes_to_genes(cptac_probes))
    ref = published["pathway_scores"]
    assert np.abs(X.loc[ref.index, ref.columns].values - ref.values).max() < 1e-12


def test_pms_probabilities_and_labels(cptac_probes, published):
    t = tm.predict_pms(cptac_probes).table
    ref = published["pms_labels"].loc[t.index]
    assert np.abs(t.P_High - ref.P_High_OVR).max() < 1e-9
    assert np.abs(t.P_Low - ref.P_Low_OVR).max() < 1e-9
    assert (t.subtype.map(BACK) == ref.OVR_subtype).all()
