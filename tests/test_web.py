"""The offline app (web/transmeth.html) gives the same results as the package.

The JavaScript core is run under Node on the CPTAC fixtures, written as the full tables a user
would load (extra genes or probes, other layouts and delimiters), and compared with the package.
"""
import importlib.util
import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import transmeth as tm

ROOT = Path(__file__).resolve().parents[1]
HTML = ROOT / "web/transmeth.html"
HARNESS = ROOT / "web/test/run.cjs"
NODE = shutil.which("node")
needs_node = pytest.mark.skipif(NODE is None, reason="Node.js is not installed")


def _build_module():
    spec = importlib.util.spec_from_file_location("build_html", ROOT / "web/build.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run_js(kind, path, **opts):
    out = subprocess.run([NODE, str(HARNESS), str(HTML), kind, str(path), json.dumps(opts)],
                         capture_output=True, text=True, check=True)
    res = json.loads(out.stdout)
    if "error" in res:
        return res
    res["table"] = pd.DataFrame(res["table"]).set_index("sample")
    return res


def test_html_is_up_to_date():
    assert HTML.read_text() == _build_module().build(), "run: python web/build.py"


def _decoys(n_rows, columns, prefix, rng, low, high):
    return pd.DataFrame(rng.uniform(low, high, (n_rows, len(columns))), columns=columns,
                        index=[f"{prefix}{i:05d}" for i in range(n_rows)])


@needs_node
def test_rna_full_matrix_matches_package(tmp_path, cptac_rna, published):
    rng = np.random.default_rng(1)
    full = pd.concat([_decoys(300, cptac_rna.columns, "DECOY", rng, 0, 12), cptac_rna])
    path = tmp_path / "expression.csv.gz"
    full.to_csv(path)
    py = tm.predict_rna(path).table
    js = run_js("rna", path)
    t = js["table"].loc[py.index]
    assert np.abs(t.score - py.score).max() < 1e-12
    assert (t.subtype == py.subtype).all()
    assert (t.n_pairs_filled == py.n_pairs_filled).all()
    ref = published["cohort_scores"]
    ref = ref[ref.cohort == "CPTAC"].loc[t.index]
    assert np.abs(t.score - ref.score).max() < 1e-12
    assert (t.subtype == ref.transmeth_subtype.map(tm.LABELS)).all()
    assert js["qc"]["missing_model_genes"] == [] and js["qc"]["scale"] == "log2 as supplied"


@needs_node
def test_rna_transposed_linear_semicolon_decimal_comma(tmp_path, cptac_rna):
    linear = (2 ** cptac_rna - 1).rename(index={"PLPP3": "PPAP2B"})  # old symbol, linear TPM
    path = tmp_path / "expression.txt"
    linear.T.to_csv(path, sep=";", decimal=",", quoting=1)
    py = tm.predict_rna(linear).table
    js = run_js("rna", path)
    t = js["table"].loc[py.index]
    assert np.abs(t.score - py.score).max() < 1e-12
    assert (t.subtype == py.subtype).all()
    assert js["qc"]["renamed_genes"] == {"PPAP2B": "PLPP3"}


@needs_node
def test_rna_missing_gene(tmp_path, cptac_rna):
    path = tmp_path / "expression.tsv"
    cptac_rna.drop(index="KDR").to_csv(path, sep="\t")
    assert "KDR" in run_js("rna", path)["error"]
    with pytest.warns(tm.qc.QCWarning):
        py = tm.predict_rna(cptac_rna.drop(index="KDR"), allow_missing=True)
    js = run_js("rna", path, allowMissing=True)
    t = js["table"].loc[py.table.index]
    assert np.abs(t.score - py.table.score).max() < 1e-12
    assert (t.subtype == py.table.subtype).all() and (t.n_pairs_filled == py.table.n_pairs_filled).all()
    assert js["qc"]["warnings"]


@needs_node
def test_rna_raw_counts_rejected(tmp_path, cptac_rna):
    path = tmp_path / "counts.csv"
    np.round(2 ** cptac_rna * 300).to_csv(path)
    assert "raw read counts" in run_js("rna", path)["error"]


@needs_node
def test_pms_full_array_matches_package(tmp_path, cptac_probes):
    rng = np.random.default_rng(2)
    beta = cptac_probes.copy()
    beta.index = [p + "_TC21" if i % 7 == 0 else p for i, p in enumerate(beta.index)]  # EPIC v2 IDs
    full = pd.concat([_decoys(2000, beta.columns, "cg9", rng, 0, 1), beta])
    path = tmp_path / "beta.tsv.gz"
    full.to_csv(path, sep="\t", float_format="%.9g")
    py = tm.predict_pms(path)
    js = run_js("pms", path)
    t = js["table"].loc[py.table.index]
    for col in ("P_High", "P_Low"):
        assert np.abs(t[col] - py.table[col]).max() < 1e-12
    assert (t.subtype == py.table.subtype).all() and (t.conflict == py.table.conflict).all()
    for k in ("gene_coverage", "pathway_coverage", "model_probes_matched"):
        assert js["qc"][k] == pytest.approx(py.qc[k], abs=1e-12)
    # the package itself is checked against the published labels in test_cptac_reproduction.py


@needs_node
def test_pms_gene_level_and_m_values(tmp_path, cptac_gene_beta_expected):
    path = tmp_path / "gene_beta.csv"
    cptac_gene_beta_expected.T.to_csv(path, float_format="%.17g")
    py = tm.predict_pms(cptac_gene_beta_expected, level="gene").table
    js = run_js("pms", path)
    assert js["qc"]["level"] == "gene"
    t = js["table"].loc[py.index]
    assert np.abs(t.P_High - py.P_High).max() < 1e-12 and (t.subtype == py.subtype).all()
    m_path = tmp_path / "m_values.csv"
    np.log2(cptac_gene_beta_expected / (1 - cptac_gene_beta_expected)).to_csv(m_path)
    assert "M-values" in run_js("pms", m_path)["error"]
