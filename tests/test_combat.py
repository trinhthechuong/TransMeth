import numpy as np
import pytest

import transmeth as tm
from transmeth import _assets, combat


def test_parameters_as_in_the_paper():
    assert combat.PARAMS == dict(batch_col="batch", ref_batch=1, eb=True, parametric=True, mean_only=False)
    assert combat.REFERENCES == {"rnaseq": "tcga", "microarray": "sato"}


def test_reference_samples_are_left_in_place():
    """Reference samples passed as the new batch come back (almost) unchanged."""
    ref = _assets.reference("tcga")
    x = ref.iloc[:, :2000]
    out = combat.combat_to_reference(x)
    assert list(out.index) == list(x.index) and list(out.columns) == list(x.columns)
    assert np.abs(out.values - x.values).max() < 0.05


def test_combat_moves_a_shifted_batch_onto_the_reference():
    ref = _assets.reference("tcga").iloc[:, :3000]
    shifted = ref.iloc[:60] + 1.5
    out = combat.combat_to_reference(shifted)
    gap_before = (shifted.mean() - ref.mean()).abs().mean()
    gap_after = (out.mean() - ref.mean()).abs().mean()
    assert gap_before > 1.4 and gap_after < 0.1


def test_combat_is_off_by_default_and_opt_in():
    ref = _assets.reference("tcga").iloc[:60] + 0.3
    assert tm.predict_rna(ref.T).qc["batch_correction"]["applied"] is False
    r = tm.predict_rna(ref.T, batch_correction=True)
    assert r.qc["batch_correction"] == {"applied": True, "reference": "TCGA"} and not r.warnings
    with pytest.raises(ValueError):
        tm.predict_rna(ref.T, batch_correction="auto")


def test_forced_on_small_cohort_warns(cptac_rna):
    with pytest.warns(tm.qc.QCWarning, match="fewer than 50"):
        r = tm.predict_rna(cptac_rna.iloc[:, :5], batch_correction=True)
    assert r.qc["batch_correction"]["applied"] is True
    with pytest.raises(ValueError):
        tm.predict_rna(cptac_rna.iloc[:, :1], batch_correction=True)
