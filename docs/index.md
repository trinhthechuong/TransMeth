# TransMeth

TransMeth assigns clear cell renal cell carcinomas to a pathway methylation subtype (PMS): PMS-High, PMS-Int or PMS-Low.

- **From tumor RNA:** `predict_rna`, a ridge classifier on 13 gene pairs (20 genes).
- **From DNA methylation:** `predict_pms`, the classifier on 186 KEGG pathway methylation scores.

!!! warning "Research use only"
    The models were validated retrospectively and are not a medical device. Do not use them to make treatment decisions.

## Installation

```bash
pip install "transmeth @ git+https://github.com/trinhthechuong/TransMeth"          # package
pip install "transmeth[app] @ git+https://github.com/trinhthechuong/TransMeth"     # with the Streamlit app
```

Python 3.10 or later. Or use the [HTML app](app.md), which needs no installation.

## Citation

Please cite the paper (reference to be added on publication). The analysis code and data of the paper are on Zenodo (DOI to be added).
