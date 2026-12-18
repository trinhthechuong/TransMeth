from pathlib import Path

import numpy as np
import pandas as pd
import pytest

CPTAC = Path(__file__).parent / "data" / "cptac"


def _npz(path):
    z = np.load(path, allow_pickle=False)
    return pd.DataFrame(z["values"].astype("float64"), index=z["rows"], columns=z["cols"])


@pytest.fixture(scope="session")
def cptac_rna():
    """20 TransMeth genes x 191 CPTAC tumors (log2 TPM, as scored in the paper)."""
    return pd.read_csv(CPTAC / "rna.csv.gz", index_col=0)


@pytest.fixture(scope="session")
def cptac_probes():
    """Model promoter probes x 191 CPTAC tumors (BMIQ beta)."""
    return _npz(CPTAC / "probe_beta.npz")


@pytest.fixture(scope="session")
def cptac_gene_beta_expected():
    return _npz(CPTAC / "gene_beta_expected.npz")


@pytest.fixture(scope="session")
def published():
    return {
        "cohort_scores": pd.read_csv(CPTAC / "cohort_scores.csv").set_index("sample_id"),
        "pms_labels": pd.read_csv(CPTAC / "pms_labels.csv").set_index("sample"),
        "pathway_scores": pd.read_csv(CPTAC / "pathway_scores.csv.gz", index_col=0),
        "metrics": pd.read_csv(CPTAC / "cptac_metrics.csv"),
        "confusion": pd.read_csv(CPTAC / "cptac_confusion.csv", index_col=0),
    }
