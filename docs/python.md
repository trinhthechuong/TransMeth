# Python package

## From RNA

```python
import transmeth as tm

res = tm.predict_rna("expression.csv", platform="rnaseq")   # or platform="microarray"
res.table   # sample, score, subtype, n_pairs_filled
res.qc      # scale, batch correction, missing genes, warnings
```

- **Input:** gene symbols × samples (the transpose is detected). TPM or FPKM for RNA-seq, normalized intensities for microarray, linear or log2. Raw read counts are refused.
- **Genes:** all 20 model genes are needed; a missing gene raises an error. With `allow_missing=True` the affected pairs are set to 0 and reported.
- **Score:** the probability of PMS-High. PMS-Low below 0.47, PMS-High from 0.68, PMS-Int in between.

## From DNA methylation

```python
res = tm.predict_pms("beta.csv")
res.table   # sample, P_High, P_Low, subtype, conflict
```

- **Input:** beta values (0–1) after your usual QC and normalization (the paper used BMIQ), as Illumina probes × samples (450K, EPIC, EPIC v2) or genes × samples. The level is detected from the row IDs; set it with `level="probe"` or `level="gene"`.
- **Label:** PMS-High if only `P_High` ≥ 0.5, PMS-Low if only `P_Low` ≥ 0.5, PMS-Int if neither; if both, the larger (`conflict = True`).
- At least 95% of the model genes should be present; `res.qc` reports the coverage.

## Batch correction (RNA)

Each tumor is scored on its own by default. For a cohort with genome-wide expression, `batch_correction=True` first runs ComBat against the training data (TCGA for RNA-seq, Sato et al. for microarray), as was done for the clinical trials in the paper. The package warns when the cohort has fewer than 50 tumors or fewer than 120 genes in common with the reference.

Inputs can be a DataFrame, a Series (one sample) or a CSV, TSV, TXT (optionally gzipped) or XLSX file.
