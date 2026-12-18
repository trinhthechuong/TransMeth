<h1 align="center">TransMeth</h1>

<p align="center">
  Pathway methylation subtypes of clear cell renal cell carcinoma, from tumor RNA expression or DNA methylation.
</p>

<p align="center">
  <a href="https://github.com/trinhthechuong/TransMeth/actions/workflows/ci.yml"><img src="https://github.com/trinhthechuong/TransMeth/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <img src="https://img.shields.io/badge/python-%E2%89%A53.10-blue" alt="Python 3.10+">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-green" alt="MIT license"></a>
  <img src="https://img.shields.io/badge/use-research%20only-lightgrey" alt="Research use only">
</p>

![TransMeth workflow](docs/asset/Figure1.png)

TransMeth assigns a ccRCC tumor to one of three pathway methylation subtypes: **PMS-High**, **PMS-Int** or **PMS-Low**.

| Function | Input | Output |
|---|---|---|
| `predict_rna` (TransMeth) | Tumor RNA expression (RNA-seq or microarray) | TransMeth score (probability of PMS-High) and subtype |
| `predict_pms` (PMS classifier) | DNA methylation beta values (450K, EPIC, EPIC v2) | P(High), P(Low) and subtype |

> **Research use only.** The models were validated retrospectively and are not a medical device.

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

![TransMeth app](docs/asset/app.png)

- **HTML app (no installation):** open [`web/transmeth.html`](web/transmeth.html) in a browser. Your data stay on your computer.
- **Streamlit app (with the package):** `python -m transmeth.app`, also runs on your computer.

See [docs/app.md](docs/app.md).

## Citation and license

Please cite the paper (reference to be added). Code and data of the paper: Zenodo (DOI to be added). License: [MIT](LICENSE).
