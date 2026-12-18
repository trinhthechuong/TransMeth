import hashlib
import json

from transmeth import _assets, load_pms, load_transmeth, pms


def test_hashes_match():
    hashes = json.loads(_assets.path("hashes.json").read_text())
    for name, digest in hashes.items():
        assert hashlib.sha256(_assets.path(name).read_bytes()).hexdigest() == digest, name


def test_transmeth_model():
    m = load_transmeth()
    assert len(m.pairs) == 13 and len(m.genes) == 20
    assert set(m.coef) == {"TCGA", "Sato"} and m.cutoffs == (0.47, 0.68)


def test_pms_model_and_gene_set():
    clf = load_pms()
    assert len(clf.features) == 186 and clf.threshold == 0.5
    assert list(pms.pathway_members()) == clf.features
    assert len(pms.model_genes()) == 3595


def test_probe_map():
    pmap = _assets.probe_gene_map()
    assert pmap.probe_id.nunique() == 50867
    assert pmap.loc[pmap.gene_symbol.isin(pms.model_genes()), "probe_id"].nunique() == 11529


def test_references_cover_model_genes():
    genes = load_transmeth().genes
    for name, shape in (("tcga", (301, 16981)), ("sato", (101, 20823))):
        ref = _assets.reference(name)
        assert ref.shape == shape and set(genes) <= set(ref.columns)
