# Bounded Q4 descriptive refinement

Authorization and protocol: `../../EDITORIAL_SCOPE.md`, item 4, read before any new summary execution. This is a post-hoc editorial refinement with prospectively declared summary scope, not a clinical preregistration. Only saved Q4 results are used; no clustering, model fitting, survival analysis, inferential test, clinical threshold or patient risk class is added.

## Definitions
- Unit: patient–collection row; 1,287 rows do not imply 1,287 independent people. CM025 is nested in Braun.
- Numerator: number of saved perturbations in which aligned membership disagrees with that collection's baseline. Denominator: number of saved perturbations actually including the patient, not automatically 20.
- Categories: zero, exactly one, or multiple (two or more) observed disagreements, descriptive counts only. They are not longitudinal changes or misclassifications.
- Labels: 0=C1, 1=C2, 2=C3. CM025 uses its own saved reclustered baseline, not the publication labels. The baseline differs from publication labels for 56 CM025 rows; none in JAVELIN or Braun.
- Quantiles: type 7 linear interpolation. Python computes using exact rational arithmetic; base R independently recomputes using `quantile(type=7)` with 1e-14 numerical comparison tolerance.
- Groups: collection overall and C1/C2/C3 baseline classes, each all-patient and positive-only distributions. Positive-only is explicitly conditional on at least one observed disagreement, not a newly discovered subgroup.
- Frequency grouping: reduced numerator/denominator fractions; the full joint table additionally preserves original numerators and denominators. Coverage tables enumerate all possible denominators 0–20, including zero-count cells. No uncovered patients occur.

## Reconstruction and source checks
`frequency.py` uses no legacy analysis imports, only the Python standard library. It reconstructs every coverage, disagreement, C3-entry and C3-exit count directly from saved Q4 case memberships; checks case index/sample-ID linkage, label mapping and consistent reference baselines; compares saved score-file baselines; checks publication labels and all three signature values against original input matrices (3,861 values). This is independent summary reconstruction, not an independent clustering reanalysis. Signature values are unchanged inputs, not new association analyses. Source code and data under `analysis/` are SHA-256 hashed before and after; bytecode caches are excluded. `source_hashes.json` includes the exact source CSV hash.

## Reproduction
From any location, use a standard Python 3 interpreter and base R with Cairo PNG support:

```sh
python3 /path/to/renal-editorial-v11/editorial/frequency/frequency.py
Rscript /path/to/renal-editorial-v11/editorial/frequency/verify_plot.R
cd /path/to/renal-editorial-v11/editorial/frequency
python3 -m unittest test_frequency -v
```

All data/output paths are relative to the scripts' v11 location. Nothing is written outside `editorial/frequency/`. The R executable may be supplied as an `RSCRIPT` environment-variable command (including a wrapper); tests invoke it with the R script path. No network or non-base R package is required. The R verification reads the original Q4 CSV, not reconstructed Python patient rows; checks all category counts, all quantiles, full coverage counts, rational-frequency counts, cumulative counts/ECDFs and all nonempty joint numerator/denominator cells, for 24 combinations. The PNG is 3,600 × 1,500 pixels, 300 dpi (12 × 5 inches); tests check PNG signature, dimensions and physical-resolution metadata.

## Real execution / test history
- `01_RED.log` / `02_GREEN.log`: exact distribution/quantile/category slice, including identical rational frequencies with unequal coverage and an empty positive group.
- `03_RED.log` / `04_GREEN.log`: full real-data reconstruction slice. Initial resource warnings were corrected by reading through in-memory text streams; later full suites are clean.
- `05_RED.log`: full export + independent-R + PNG acceptance slice fails before implementation.
- `06_GREEN.log` records an actual failed intermediate attempt: decimal CSV rounding at ECDF jump boundaries. Corrected by evaluating R's ECDF at ratios parsed from exact fraction keys, not rounded decimal fields.
- `07_GREEN.log` records an actual failed intermediate attempt: macOS Quartz omitted PNG physical-resolution metadata despite `res=300`. Corrected by explicitly using the R Cairo device.
- `08_GREEN.log`: all three slices passed, including independent R and physical PNG checks. Later `09_FINAL.log` records the final rerun. Filenames containing GREEN do not override their recorded failed intermediate status.
- `10_ISOLATED_VERIFICATION.json`: actual isolated-directory rerun with only the seven required source inputs and the two scripts, no inherited derived editorial outputs. The JSON summary, six primary CSV outputs, and PNG were byte-identical; 78 archived analysis files remained unchanged. The temporary isolated tree was removed after verification. This is summary/figure reproducibility from saved memberships, not end-to-end clustering reproduction.
- Figure visually inspected: three correctly labeled collections, all/conditional denominators visible, no patient identifiers or clipped labels.

## Deliverables
`summary.json`; `summary_statistics.csv`; `change_counts.csv`; `coverage_counts.csv`; `frequency_distribution.csv`; `joint_counts.csv`; `reconstructed_counts.csv`; `source_hashes.json`; `R_verified_statistics.csv`; `R_VERIFIED.txt`; `S5_Fig_frequency.png`; `SUMMARY_ZH.md`; `MANUSCRIPT_EN.md`; source scripts/tests and execution logs.

No claim is made that these overlapping perturbations estimate independent-binomial probabilities, a persistent biological instability phenotype, clinical harm, diagnostic correctness, or predictive utility. No pooling across overlapping collections is interpreted as independent evidence.
