# Changelog

## 0.1.0 (unreleased)
- First version: `predict_rna` (TransMeth) and `predict_pms` (PMS classifier), with ComBat against the TCGA and Sato reference batches.
- Offline app `web/transmeth.html`: a single HTML file that runs both models in the browser, without installation or network access. It reads whole tables, keeps only the model features, and has no ComBat. Built by `web/build.py`. `tests/test_web.py` checks it against the package on CPTAC.
- `predict_rna` refuses raw read counts (error instead of a warning), as the offline app does.
- No Hugging Face Space: the offline app replaces the public demo, so patient data never leave the user's computer.
