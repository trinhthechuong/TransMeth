# TransMeth

Pathway methylation subtypes (PMS-High, PMS-Int, PMS-Low) of clear cell renal cell carcinoma, from tumor RNA or DNA methylation.

| Function | Input | Output |
|---|---|---|
| `predict_rna` (TransMeth) | Tumor RNA expression (RNA-seq or microarray) | TransMeth score (probability of PMS-High) and subtype |
| `predict_pms` (PMS classifier) | DNA methylation beta values (450K, EPIC, EPIC v2) | P(High), P(Low) and subtype |

> For research use only. The models were validated retrospectively and are not a medical device.

## Installation

```bash
pip install "transmeth @ git+https://github.com/trinhthechuong/TransMeth"          # package
pip install "transmeth[app] @ git+https://github.com/trinhthechuong/TransMeth"     # with the Streamlit app
```

## Usage

```python
import transmeth as tm

tm.predict_rna("expression.csv", platform="rnaseq").table   # genes x samples
tm.predict_pms("beta.csv").table                            # probes (or genes) x samples
```

See [docs/python.md](docs/python.md) for input formats and batch correction.

## Graphical app

- **HTML app (no installation):** open [`web/transmeth.html`](web/transmeth.html) in a browser. Your data stay on your computer.
- **Streamlit app (with the package):** `python -m transmeth.app`, also runs on your computer.

See [docs/app.md](docs/app.md).

## Tests

`pytest` checks that the package and the HTML app reproduce the published CPTAC results of both models.

## Citation and license

Please cite the paper (reference to be added). Code and data of the paper: Zenodo (DOI to be added). License: MIT.
