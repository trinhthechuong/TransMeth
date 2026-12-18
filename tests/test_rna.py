import numpy as np
import pandas as pd
import pytest

import transmeth as tm


def test_linear_and_log_input_agree(cptac_rna):
    linear = 2 ** cptac_rna - 1
    a = tm.predict_rna(cptac_rna, batch_correction=False).table
    b = tm.predict_rna(linear, batch_correction=False).table
    assert np.allclose(a.score, b.score, atol=1e-6)
    assert (a.subtype == b.subtype).all()


def test_orientation_detected(cptac_rna):
    a = tm.predict_rna(cptac_rna).table
    b = tm.predict_rna(cptac_rna.T).table
    pd.testing.assert_frame_equal(a, b)


def test_single_sample_series(cptac_rna):
    s = cptac_rna.iloc[:, 0]
    one = tm.predict_rna(s)
    full = tm.predict_rna(cptac_rna).table
    assert one.table.score.iloc[0] == pytest.approx(full.score.iloc[0], abs=1e-12)
    assert one.qc["batch_correction"]["applied"] is False


def test_previous_symbol_is_renamed(cptac_rna):
    old = cptac_rna.rename(index={"PLPP3": "PPAP2B"})
    r = tm.predict_rna(old)
    assert r.qc["renamed_genes"] == {"PPAP2B": "PLPP3"}
    assert np.allclose(r.table.score, tm.predict_rna(cptac_rna).table.score)


def test_missing_gene_raises_or_fills(cptac_rna):
    drop = cptac_rna.drop(index="KDR")
    with pytest.raises(ValueError, match="KDR"):
        tm.predict_rna(drop)
    with pytest.warns(tm.qc.QCWarning):
        r = tm.predict_rna(drop, allow_missing=True)
    assert (r.table.n_pairs_filled == 2).all()


def test_labels_follow_cutoffs(cptac_rna):
    t = tm.predict_rna(cptac_rna).table
    assert (t.loc[t.score >= 0.68, "subtype"] == "PMS-High").all()
    assert (t.loc[t.score < 0.47, "subtype"] == "PMS-Low").all()
    assert set(t.subtype) <= {"PMS-High", "PMS-Int", "PMS-Low"}


def test_bad_platform():
    with pytest.raises(ValueError):
        tm.predict_rna(pd.DataFrame({"a": [1.0]}), platform="nanostring")


def test_raw_counts_rejected(cptac_rna):
    with pytest.raises(ValueError, match="raw read counts"):
        tm.predict_rna(np.round(2 ** cptac_rna * 300))
