# Benchmarks

These notebooks set the quality-control thresholds of the package (`src/transmeth/qc.py`). They read the Zenodo release of the paper:

```bash
export TRANSMETH_ZENODO=/path/to/Zenodo
jupyter nbconvert --to notebook --execute --inplace 01_rna_gene_dropout.ipynb
```

They need pyreadr, scikit-learn and matplotlib. `results/` holds aggregate tables and figures only, with no sample identifiers.

## 01: missing TransMeth genes

Cohorts: CPTAC, JAVELIN Renal 101 and CheckMate-025, scored as in the paper. The test removes 1 to 10 model genes and sets the gene pairs that involve them to 0.

- **Labels are sensitive to missing genes.** With one gene missing, the median agreement with the complete labels is 75–80%, and only 45% for the most influential genes (ACHE, GPD1L).
- **The ranking of tumors is not.** The median score Spearman correlation is 0.98, and the CPTAC AUC is 0.93 against 0.94 with all genes.

So: missing genes raise an error by default. With `allow_missing=True`, the package warns that labels of the affected tumors are unreliable.

## 02: when to apply ComBat

Data: CPTAC, all genes, against the TCGA reference. The raw trial expression is not part of the Zenodo release; the notebook can be rerun on the trials where it is available.

- **ComBat on the whole cohort versus no ComBat.** The AUC for PMS-High vs PMS-Low methylation subtypes is the same (0.94 with ComBat, 0.94 without), and 86% of labels agree. Batch correction mostly moves tumors that are close to a cut-off.
- **Sample size.** ComBat on random subsets agrees with ComBat on the whole cohort as follows:

  | Tumors in the subset | Agreement, worst 5% of draws | Agreement, median |
  |---|---|---|
  | 50 | ≥ 89% | 96% |
  | 100 | 93% | 97% |
  | Fewer than 30 | 60–80% | — |

  Scoring without ComBat agrees about 88% of the time. **N_MIN = 50.**
- **Genes.** About a hundred genes besides the model genes already give the same labels as all genes. **G_MIN** is set to that.

## 03: missing methylation probes

Data: the six methylation cohorts of the paper, probe level. The test removes 10% to 90% of the model's promoter probes at random. It also simulates platform content: EPIC tumors restricted to probes measured on 450K, and the reverse.

- **Random loss.** Agreement with the complete labels drops as gene coverage falls:

  | Coverage of the model genes | Median agreement |
  |---|---|
  | 96% | 96% |
  | 92% | 92% |
  | 77% | 81% |

  The 5th percentile is lower. **MIN_GENE_COVERAGE = 95%.** Any pathway that cannot be scored also triggers a warning.
- **Platform content (450K vs EPIC).** Gene coverage stays at about 97%, and labels agree in 97.5–99.5% of tumors. Both arrays are supported.
