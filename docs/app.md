# Graphical app

## HTML app (no installation)

Download [`web/transmeth.html`](https://github.com/trinhthechuong/TransMeth/raw/main/web/transmeth.html) and open it in a recent browser. Nothing to install, and nothing leaves your computer: the page blocks all network connections.

Load your whole expression or methylation table (CSV, TSV or TXT, optionally `.gz`); the page keeps only the rows the models need. The inputs are the same as for the [Python package](python.md). Batch correction is not available here.

## Streamlit app

```bash
pip install "transmeth[app] @ git+https://github.com/trinhthechuong/TransMeth"
python -m transmeth.app
```

The app runs on your computer. Choose RNA or DNA methylation, upload a table or load the example data, run, then download the results and the QC report.
