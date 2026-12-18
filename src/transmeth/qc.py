"""QC thresholds and messages. Each threshold comes from a benchmark in benchmarks/ (results/ tables)."""
from __future__ import annotations

import warnings

# Batch correction (benchmarks/02, CPTAC against the TCGA reference).
# N_MIN: ComBat run on random subsets of 50 tumors agreed with ComBat on the whole cohort in at least
# 89% of tumors in 95% of draws (02_combat_sample_size.csv), more than scoring without ComBat did (88%).
# With fewer than 30 tumors the agreement fell to 60-80% in the worst 5% of draws.
N_MIN = 50
# G_MIN: 100 genes besides the model genes already gave the same labels as all genes
# (02_combat_gene_coverage.csv); below that a warning is given.
G_MIN = 120
# Methylation coverage (benchmarks/03, random probe loss in six cohorts).
# At >= 95% of the model genes the median label agreement with complete data was >= 96%
# (03_pms_probe_dropout.csv); scoring a pathway with too few genes changes its meaning.
MIN_GENE_COVERAGE = 0.95
MIN_PATHWAY_COVERAGE = 1.0


class QCWarning(UserWarning):
    """A warning about input quality or coverage."""


def warn(qc: dict, message: str) -> None:
    qc.setdefault("warnings", []).append(message)
    warnings.warn(message, QCWarning, stacklevel=3)
