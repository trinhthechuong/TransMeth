import numpy as np
import pytest
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

import transmeth as tm
from transmeth import _assets, pms


def test_numpy_ovr_equals_sklearn(published):
    d = _assets.load_json("pms_ovr.json")
    X = published["pathway_scores"][d["features"]]
    sc = StandardScaler()
    sc.mean_, sc.scale_ = np.array(d["scaler_mean"]), np.array(d["scaler_scale"])
    sc.var_, sc.n_features_in_ = sc.scale_ ** 2, len(d["features"])
    Xs = sc.transform(X.values)
    clf = tm.load_pms()
    ph, pl = clf.proba(X)
    for key, p in (("c_high", ph), ("c_low", pl)):
        lr = LogisticRegression()
        lr.coef_, lr.intercept_ = np.array([d[key]["coef"]]), np.array([d[key]["intercept"]])
        lr.classes_, lr.n_features_in_ = np.array([0, 1]), len(d["features"])
        assert np.allclose(lr.predict_proba(Xs)[:, 1], p, atol=1e-12)


def test_epic_v2_suffix(cptac_probes):
    x = cptac_probes.iloc[:, :5]
    v2 = x.copy()
    v2.index = [f"{p}_TC21" for p in x.index]
    a, b = tm.predict_pms(x).table, tm.predict_pms(v2).table
    assert np.allclose(a.P_High, b.P_High) and (a.subtype == b.subtype).all()


def test_extra_genes_are_ignored(cptac_probes):
    gb = pms.probes_to_genes(cptac_probes.iloc[:, :10])
    extra = gb.copy()
    extra.loc["NOT_A_MODEL_GENE"] = 0.9
    a, b = tm.predict_pms(gb, level="gene").table, tm.predict_pms(extra, level="gene").table
    assert np.allclose(a.P_High, b.P_High)


def test_gene_level_equals_probe_level(cptac_probes):
    x = cptac_probes.iloc[:, :10]
    a = tm.predict_pms(x).table
    b = tm.predict_pms(pms.probes_to_genes(x), level="gene").table
    assert np.allclose(a.P_High, b.P_High, atol=1e-12)


def test_level_detected_automatically(cptac_probes):
    x = cptac_probes.iloc[:, :10]
    gb = pms.probes_to_genes(x)
    auto_p, auto_g = tm.predict_pms(x), tm.predict_pms(gb.T)  # genes given with tumors in rows
    assert auto_p.qc["level"] == "probe" and auto_g.qc["level"] == "gene"
    assert np.allclose(auto_p.table.P_High, tm.predict_pms(x, level="probe").table.P_High, atol=0)
    assert np.allclose(auto_g.table.P_High, tm.predict_pms(gb, level="gene").table.P_High, atol=0)


def test_m_values_rejected(cptac_probes):
    m = np.log2(cptac_probes.iloc[:, :3] / (1 - cptac_probes.iloc[:, :3]))
    with pytest.raises(ValueError, match="M-values"):
        tm.predict_pms(m)


def test_low_coverage_warns(cptac_probes):
    with pytest.warns(tm.qc.QCWarning):
        tm.predict_pms(cptac_probes.iloc[::5, :3])
