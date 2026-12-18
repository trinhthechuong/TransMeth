"""Reading user tables and cleaning gene symbols and probe IDs."""
from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

_EPIC_V2 = re.compile(r"_(TC|BC|TO|BO)\d+$")


def read_table(source, sheet_name=0) -> pd.DataFrame:
    """Read a CSV, TSV, TXT (optionally .gz) or XLSX table with feature IDs in the first column.

    `source` is a path or a file-like object with a `.name` (e.g. a Streamlit upload).
    """
    name = str(getattr(source, "name", source)).lower()
    if name.endswith((".xlsx", ".xls")):
        df = pd.read_excel(source, sheet_name=sheet_name, index_col=0)
    else:
        gz = name.endswith(".gz")
        stem = name[:-3] if gz else name
        sep = "," if stem.endswith(".csv") else "\t"
        df = pd.read_csv(source, sep=sep, index_col=0, compression="gzip" if gz else None)
    df.index = df.index.astype(str)
    df.columns = df.columns.astype(str)
    return df


def as_frame(data) -> pd.DataFrame:
    """DataFrame or Series (one sample) or a path -> DataFrame with string labels."""
    if isinstance(data, (str, Path)):
        return read_table(data)
    if isinstance(data, pd.Series):
        data = data.to_frame(name=data.name if data.name is not None else "sample")
    if not isinstance(data, pd.DataFrame):
        raise TypeError("expected a pandas DataFrame, a Series or a path to a table")
    out = data.copy()
    out.index = out.index.astype(str).str.strip()
    out.columns = out.columns.astype(str).str.strip()
    return out


def orient(df: pd.DataFrame, features, samples_in_rows: bool | None = None) -> pd.DataFrame:
    """Return features x samples. With `samples_in_rows=None` the side holding more of
    `features` is taken as the feature axis."""
    if samples_in_rows is None:
        f = set(features)
        samples_in_rows = sum(c in f for c in df.columns) > sum(i in f for i in df.index)
    return df.T if samples_in_rows else df


def collapse_duplicates(df: pd.DataFrame) -> pd.DataFrame:
    """Average rows that share a feature ID."""
    return df.groupby(level=0, sort=False).mean() if df.index.duplicated().any() else df


def clean_probe_ids(df: pd.DataFrame) -> pd.DataFrame:
    """Strip EPIC v2 replicate suffixes (cg00000029_TC21 -> cg00000029) and average duplicates."""
    out = df.copy()
    out.index = [_EPIC_V2.sub("", i) for i in out.index]
    return collapse_duplicates(out)


def apply_aliases(df: pd.DataFrame, aliases: dict[str, str]) -> tuple[pd.DataFrame, dict[str, str]]:
    """Rename previous gene symbols to the current one, only when the current one is absent."""
    present = set(df.index)
    ren = {old: new for old, new in aliases.items() if old in present and new not in present}
    return (df.rename(index=ren) if ren else df), ren
