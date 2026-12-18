"""Package data: fitted models, the probe-promoter map and the ComBat reference batches."""
from __future__ import annotations

import json
from functools import cache
from importlib.resources import files

import numpy as np
import pandas as pd

DATA = files("transmeth") / "data"


def path(name: str):
    return DATA.joinpath(name)


@cache
def load_json(name: str):
    return json.loads(path(name).read_text())


@cache
def probe_gene_map() -> pd.DataFrame:
    with path("probe_gene_map.csv.gz").open("rb") as fh:
        return pd.read_csv(fh, compression="gzip")


@cache
def reference(name: str) -> pd.DataFrame:
    """ComBat reference batch, samples x genes ('tcga' for RNA-seq, 'sato' for microarray)."""
    with path(f"reference/{name}_log2.npz").open("rb") as fh:
        z = np.load(fh, allow_pickle=False)
        return pd.DataFrame(z["values"], index=z["rows"], columns=z["cols"])
