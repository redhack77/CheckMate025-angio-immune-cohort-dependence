# CheckMate025 Angio-Immune Subtype Cohort-Dependence Reanalysis

Reproducible Python and base R code and non-identifying aggregate verification outputs accompanying:

> **Angio-immune subtype assignments in CheckMate025 are sensitive to the cohort used for clustering: a reanalysis of archived enrichment scores** (*PLOS ONE* submission, Manuscript v16)

## Repository Contents

| Path | Description |
| :--- | :--- |
| `REVIEWER_REPRODUCTION.md` | Step-by-step reproduction commands, pinned package versions, and expected SHA-256 verification summary |
| `base/` | Primary pipeline (`run_all.py`), clinical ID bridge verification (`verify_clinical_bridge.py`), primary and perturbation analyses, independent base R checks, and figure companion scripts |
| `r3/` | Patient-paired tree comparison, tree-branch audit, arm-matched random draws, 100-draw resampling series, C2 destination summaries, and independent R verification scripts |
| `sensitivity_20261126/` | Standalone Python (`extra_review_analyses_20261126.py`) and independent base R (`extra_review_check_20261126.R`) scripts for treatment-arm balance, Rousseeuw silhouette/PC1 geometry, and seven alternative distance/linkage clustering rules |
| `sensitivity_20261130/` | Standalone Python (`mentor_review_analyses_20261130.py`) and independent base R (`mentor_review_check_20261130.R`) scripts for full-cohort reproduction metrics, Wilson and paired-table bootstrap 95% CIs, Holm-adjusted Fisher checks, `k = 2–6` silhouette diagnostics, and descriptive unadjusted CheckMate025 OS/PFS sensitivity checks |
| `aggregates/` | Non-identifying aggregate tables (`S1_table.csv`, `S2_table.csv`, `CM025_transition_counts.csv`), verified JSON summaries (including `mentor_review_aggregate_20261130.json`), and independent R TSV outputs |
| `SHA256_MANIFEST.tsv` | Exact byte sizes and SHA-256 checksums for every file in this repository |

## Data Governance & Required Public Inputs

To avoid redistributing third-party patient-level clinical or expression tables outside their authoritative repositories, this repository contains **only analysis scripts and non-identifying aggregate outputs**. Download the three official public inputs locally into an `inputs/` directory (ignored by `.gitignore`) before running:

1. **Braun enrichment scores & archived labels** (`Enrichment-Angio-Immune-Clusters-Braun.txt`): Zenodo DOI `10.5281/zenodo.11942459` (SHA-256: `615d55b5c42caa2e010af3532b07b388d833ff040e00b92a13b483858f5f6398`)
2. **JAVELIN Renal 101 enrichment scores & archived labels** (`Javelin-Renal-Enrichment-and-Cluster-Results.txt`): Zenodo DOI `10.5281/zenodo.11942459` (SHA-256: `d6a06c34f7f2304e8a7fd4b7a2501b78707a5419bbe516b9411eda65fb003d8f`)
3. **Braun et al. clinical supplement** (`41591_2020_839_MOESM2_ESM.xlsx`): *Nature Medicine* 2020, DOI `10.1038/s41591-020-0839-y` (SHA-256: `a1f8683676d416b255291dcaa007aa0fa48c736c23e6a7a566664ba528bf205b`)

For provenance, the original investigators' historical clustering R script is archived separately at Zenodo DOI `10.5281/zenodo.7317331` (not required as a runtime input).

## Quick Start

See [`REVIEWER_REPRODUCTION.md`](REVIEWER_REPRODUCTION.md) for the pinned conda-forge environment (`Python 3.11.18`, `NumPy 2.4.6`, `SciPy 1.17.1`, `R 4.5.3`, `Pillow 13.0.0`) and end-to-end execution commands.
