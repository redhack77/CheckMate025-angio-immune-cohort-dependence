# Reviewer's guide to reproducing the fixed-score renal cancer analysis

**Manuscript:** Angio-immune subtype assignments in CheckMate025 are sensitive to the cohort used for clustering: a reanalysis of archived enrichment scores

**Access status, 30 November 2026 (synced with Manuscript v16, end-to-end local verification on macOS arm64, and mechanistic/sensitivity checks).** All Python and base R reproduction scripts and non-identifying aggregate outputs are organized directly in this repository under `base/`, `r3/`, `sensitivity_20261126/`, `sensitivity_20261130/`, and `aggregates/` (matching main Tables 1–6, Figs 1–3, and S2 Text Tables A–I of Manuscript v16).

## 1. Obtain and verify the analysis code

Clone or download this repository (or its archived Zenodo release) into a working directory. Verify repository file checksums against `SHA256_MANIFEST.tsv`, then create an `inputs/` directory (ignored by `.gitignore`) for the three official public inputs listed in Section 2.

```sh
shasum -a 256 -c SHA256_MANIFEST.tsv
mkdir -p inputs private/scratch
export TMPDIR="$PWD/private/scratch"
export PYTHONDONTWRITEBYTECODE=1
```

In the commands below, `base/` corresponds to the primary pipeline root (`run_all.py`), `r3/` contains the tree/resampling/C2-destination scripts, `sensitivity_20261126/` contains the treatment-arm balance, silhouette/PC1, and seven alternative clustering scripts, and `sensitivity_20261130/` contains the v16 uncertainty-interval, `k = 2–6` silhouette, and descriptive CheckMate025 survival sensitivity scripts (`mentor_review_analyses_20261130.py` and `mentor_review_check_20261130.R`, producing `aggregates/mentor_review_aggregate_20261130.json`). On systems providing GNU coreutils, use `sha256sum -c SHA256_MANIFEST.tsv`.

## 2. Download three inputs directly from their original sources

Save all three in `../inputs/`, under the exact filenames below. Keep their original bytes, including line endings. The two score files are individual downloads in the same versioned record. The Braun workbook is the complete publisher-supplied XLSX. The runner reads its worksheet `S1_Clinical_and_Immune_Data` and reconstructs the linkage locally.

| Required file | SHA-256 | Official download |
|---|---|---|
| `Enrichment-Angio-Immune-Clusters-Braun.txt` | `615d55b5c42caa2e010af3532b07b388d833ff040e00b92a13b483858f5f6398` | [Braun fixed scores](https://zenodo.org/records/11942459/files/Enrichment-Angio-Immune-Clusters-Braun.txt?download=1) |
| `Javelin-Renal-Enrichment-and-Cluster-Results.txt` | `d6a06c34f7f2304e8a7fd4b7a2501b78707a5419bbe516b9411eda65fb003d8f` | [JAVELIN fixed scores](https://zenodo.org/records/11942459/files/Javelin-Renal-Enrichment-and-Cluster-Results.txt?download=1) |
| `41591_2020_839_MOESM2_ESM.xlsx` | `a1f8683676d416b255291dcaa007aa0fa48c736c23e6a7a566664ba528bf205b` | [Braun supplementary workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-020-0839-y/MediaObjects/41591_2020_839_MOESM2_ESM.xlsx) |

From `audit/`, check all three downloads before starting. A byte-identical official file can also be linked under the listed name.

```sh
(cd ../inputs && shasum -a 256 -c - <<'INPUT_SHA256'
615d55b5c42caa2e010af3532b07b388d833ff040e00b92a13b483858f5f6398  Enrichment-Angio-Immune-Clusters-Braun.txt
d6a06c34f7f2304e8a7fd4b7a2501b78707a5419bbe516b9411eda65fb003d8f  Javelin-Renal-Enrichment-and-Cluster-Results.txt
a1f8683676d416b255291dcaa007aa0fa48c736c23e6a7a566664ba528bf205b  41591_2020_839_MOESM2_ESM.xlsx
INPUT_SHA256
)
```

For provenance, the original clustering script is archived separately. The JAVELIN trial workbook documents the S11, S13 and S16 identifier and population checks. Neither is a fourth runtime input. An extracted clinical CSV is unnecessary. [Score archive](https://doi.org/10.5281/zenodo.11942459) · [Original clustering code](https://doi.org/10.5281/zenodo.7317331) · [JAVELIN biomarker report](https://doi.org/10.1038/s41591-020-1044-8)

## 3. Rebuild the results and export the primary comparison

Use Python 3.11.18 with NumPy 2.4.6 and SciPy 1.17.1 for computation. The runner checks NumPy, SciPy and R versions. For conda users, `conda env create -f environment.yml` followed by `conda activate renal-fixed-score-reproduction` requests the numerical dependencies; a fresh install on each platform has not been tested. Fig 1 TIFF export also needs a Python interpreter with Pillow/libtiff. The revised Fig 2 is written directly by R with Cairo and Arial.

The defaults below use the active Python and the Rscript on PATH. To use separate environments, set `NUMERIC_PYTHON` and/or `FIGURE_PYTHON` to the corresponding executable paths before this block. If R needs a wrapper, export a JSON array, for example `export RSCRIPT_COMMAND_JSON='["micromamba","run","-n","your-r-environment","Rscript"]'`. The helper below and the base runner will then use the same R installation.

```sh
NUMERIC_PYTHON="${NUMERIC_PYTHON:-python3}"
FIGURE_PYTHON="${FIGURE_PYTHON:-$NUMERIC_PYTHON}"
review_r() {
  "$NUMERIC_PYTHON" -c 'import json, os, sys
raw = os.environ.get("RSCRIPT_COMMAND_JSON")
cmd = json.loads(raw) if raw else ["Rscript"]
os.execvp(cmd[0], cmd + sys.argv[1:])' "$@"
}
"$NUMERIC_PYTHON" -c 'import numpy, scipy, sys
if not __debug__ or (numpy.__version__, scipy.__version__) != ("2.4.6", "1.17.1"):
    sys.exit("Select NumPy 2.4.6 and SciPy 1.17.1 and run without -O or PYTHONOPTIMIZE.")
print(sys.version.split()[0], numpy.__version__, scipy.__version__)'
review_r --vanilla -e 'stopifnot(as.character(getRversion()) == "4.5.3", all(capabilities(c("png","cairo","tiff"))))'
"$FIGURE_PYTHON" -c 'from PIL import Image, features
if not features.check("libtiff"): raise SystemExit("Select a Pillow build with libtiff.")
print("Pillow", Image.__version__)'
```

If the Pillow check fails, select a Python with Pillow/libtiff and repeat that check. The tested rendering setup used Python 3.12 and Pillow 13.0.0.

```sh
"$NUMERIC_PYTHON" run_all.py \
  --braun-workbook ../inputs/41591_2020_839_MOESM2_ESM.xlsx \
  --braun-scores ../inputs/Enrichment-Angio-Immune-Clusters-Braun.txt \
  --javelin-scores ../inputs/Javelin-Renal-Enrichment-and-Cluster-Results.txt \
  --output ../private/run
```

After a successful exit, obtain the aggregate table from this run and compare its bytes with the reference table delivered in the code archive.

```sh
"$NUMERIC_PYTHON" aggregate/export_aggregate.py ../private/run ../private/aggregate
cmp aggregate/CM025_transition_counts.csv ../private/aggregate/CM025_transition_counts.csv
```

A successful `cmp` exits with status 0 and prints nothing. For a separate check, open the regenerated CSV. Rows are the full-Braun labels for the same 250 trial patients, and columns are aligned trial-restricted labels. Exclude the Total row and the row_total column. Within the three aligned label columns, sum the off-diagonal cells for any change, and sum the off-diagonal cells in the C3 row and C3 column for boundary crossings.

| Construction in the retained trial population | Any change | Entered C3 | Left C3 | Crossed C3 |
|---|---:|---:|---:|---:|
| Recomputed correlation-profile distances | 56/250 | 24 | 1 | 25/250 |
| Retained distances from the full collection | 34/250 | 28 | 0 | 28/250 |

The three output directories `run`, `aggregate` and `figures` must be new. If a stage fails, inspect the error or the stage log, preserve the failed run, and choose a new output directory for the retry. A source-file digest mismatch calls for checking the download, version and filename before proceeding.

## 4. Reproduce the revised results from the private run

Run the addendum in the same Python environment used for the numerical workflow. This step reads the sample-keyed outputs in your private run and writes an aggregate JSON. Choose a new output filename.

```sh
"$NUMERIC_PYTHON" ../revision/post_review_analysis_20261120.py \
  --run ../private/run \
  --output ../private/post_review_aggregates_20261120.json
cmp ../revision/post_review_aggregates_20261120.json ../private/post_review_aggregates_20261120.json
```

The expected aggregate JSON has SHA-256 `80211c1507295acbe2f0cd943943a370170e2e74ea16889e983841ffedaeb3c1`. A successful `cmp` is silent. This script was separately checked with Python 3.12.14 and NumPy 2.3.5. If bytes differ, compare each field in the two JSONs. Use exact comparisons for counts. For table display, round the correlations and ARIs to the precision printed in the revised text.

| Result | Expected comparison |
|---|---|
| Table 2B, matching patients across the dynamic and fixed-distance restrictions | Ordered as neither path, dynamic only, fixed-distance only, both: any label change 171, 45, 23, 11; crossing C3 204, 18, 21, 7. The two paths directly disagree for 68/250 three-class labels and 39/250 C3 memberships. |
| Table 1B and Table B in S2 Text, full mean-profile correlation matrix | Rows correspond to the mixed-cohort labels on the same 250 patients; columns to the aligned restricted labels. In C1/C2/C3 order the three rows are (0.9761, 0.0947, −0.9878), (0.0181, −0.5530, 0.1151), (−0.9910, 0.0422, 0.9829). The earlier phase-specific plan specified this matrix. The separate comparison between 24 C3 entrants and 72 retained C3 members was added after internal review (r = 0.4369). |
| Table 5, within-reference rule comparison added after internal review | Assign each existing reference member to its nearest stored medoid using the same reference coordinates, then compare with its tree label. The numbers differing for references 0, 1 and 2 are JAVELIN 82, 61, 82 (each of 580), Braun 22, 23, 41 (each of 248) and CheckMate025 24, 18, 23 (each of 200). The denominator is reference members, distinct from the denominator for query additions. |

When comparing the manuscript with your output, open the regenerated JSON under `../private/`. Table 1B uses `primary.mean_profile_correlations_original_rows_restricted_columns`. Table 2B uses `primary.three_class_paired` and `primary.c3_paired`; its patient pairs cannot be recovered from the two marginal 3 × 3 tables alone. For Table 5, select the collection and reference index in `frozen_rule.references`. The last column uses `tree_vs_nearest_medoid_different` over `reference_n`; the query column uses `query_dynamic_vs_frozen_different` among `query_n` additions. The other columns come from `extended/analysis/outputs/Q5_summary.json`. For example, in `collections.CM025.references["0"]`, `cases` gives 50 additions, `any_reference_change` gives 40 and `changed` gives a median of 4.5 (range 0–59).

### Analyses added after the second internal review on 25 November

Continue in `audit/`, keeping all extracted revision scripts together. The arm-matched analysis imports the 20 November script from that directory. Each command below reads the base run created in step 3 and writes a new aggregate file. Check for exit status 0 after each command. The R command independently reconstructs both trees from the score file and reconstructed linkage.

```sh
review_json() {
  "$NUMERIC_PYTHON" "../revision/$1" --run ../private/run --output "../private/$2" &&
    cmp "../revision/$2" "../private/$2"
}
review_json arm_matched.py arm_matched.json
review_json tree_diagnostics.py tree.json
review_json review_profiles_and_naming.py profiles_and_naming.json
review_json repeat_resampling.py repeat_resampling.json
review_r --vanilla ../revision/independent_tree_check.R ../private/run ../private/independent_R.tsv
cmp ../revision/independent_R.tsv ../private/independent_R.tsv
```

| Output | What to check |
|---|---|
| `arm_matched.json` | Each of 100 draws retains 130 everolimus and 120 nivolumab patients. There are 33–46 other-trial participants per draw. The median number of label changes is 41.5 (range 10–102), with 23 draws above the actual trial count of 56. |
| `tree.json`, `independent_R.tsv` | The trees share 148 of their 248 proper internal clades by exact membership. The largest contains 13 patients. Of the 39 C3 disagreements, 22 are dynamic C2/fixed C3 and 17 dynamic C3/fixed C2. The largest shared clade moving together across C3 has 12 members. |
| `profiles_and_naming.json` | See `profiles.groups` for quartiles on the three input signatures. For C3, the centered mean-profile correlation is the sum of a 0.8940 term from the 72 shared members and 0.0889 from the remaining cross-products (r = 0.9829). In `reference_naming`, the query agreement indicators agree under both naming schemes for all 777 additions. |
| `repeat_resampling.json` | For the two 100-draw series, use `collections.<collection>.two_new_series_100_each.all`. The counts with different “ever changed” status are 59/726 (JAVELIN), 26/311 (Braun) and 14/250 (CheckMate025). Each denominator counts patients in that collection. |

### Post hoc comparison of original C2 patients by destination (Table D in S2 Text)

Continue in `audit/`. The R script reads the official Braun scores and the trial linkage reconstructed in step 3. It rebuilds the three trial-only groups, matches them to the inherited names using all 250 patients, and selects the 94 original C2 members. It calculates type-7 first quartiles, medians and third quartiles for the three previously selected scores within the three disjoint destinations. Use a new output path.

```sh
review_r --vanilla ../revision/c2_destinations.R ../private/run ../private/c2_destinations.tsv
cmp ../revision/c2_destinations.tsv ../private/c2_destinations.tsv
```

The TSV has one row per destination and signature. The denominators are 28 (restricted C1), 42 (restricted C2) and 24 (restricted C3). For GO_T_CELL_ACTIVATION, the corresponding medians round to −0.080, 0.036 and 0.081. Match all nine rows to Table D in S2 Text at its displayed precision. A successful `cmp` confirms the aggregate file, including all 27 quartiles and medians, matches the packaged reference.

## 5. Check the saved summaries and redraw the manuscript figures

| What to verify | Where to look, relative to `../private/run/` |
|---|---|
| Workbook linkage | `OFFICIAL_SOURCE_VERIFICATION.json` records 311 rows, 86 exact matches and 225 matches after native R name transformation. |
| Completion and validation | `VERIFICATION.json` should show `complete: true`, 322 earlier R partition checks, 1,102 extended R checks and 777 medoid checks. These are overlapping computational checks. `OUTPUT_COMPARISON.json` gives expected and actual digests per output. |
| Main Tables 1–2 and random-250 benchmark | The regenerated aggregate CSV above contains both 3 × 3 matrices. `extended/analysis/outputs/Q2_cases.json` supplies the paired rows for step 4. `Q2_summary.json` and `Q3_summary.json` (in the same directory) cover the marginal and random-subset results. |
| Main Table 3 and patient frequencies | `extended/editorial/frequency/change_counts.csv` and `summary_statistics.csv` in that directory give counts and frequency summaries. `extended/analysis/outputs/Q4_patients.csv` contains the sensitive underlying rows. |
| Main Tables 4–5 | `extended/analysis/outputs/Q5_summary.json` summarizes retention fractions and additions for the nine reference configurations. Step 4 supplies the new reference-member column. For the reporting checklist (Table 6), consult its stated evidence basis. |
| Analytical plots | The base run checks seven archived analytical plots. The two commands below generate the base 3x3 transition plot (whose counts and Table 1B correlations are combined in v4 Fig 1B) and the revised 80%-subset figure (numbered Fig 3 in v4; file Fig3_v4.tif is byte-identical to Fig2.tif). |

Check `environment_sensitive_differences` in `VERIFICATION.json`. The base run permits rendering and R session/verification record hashes to vary and checks the numerical outputs separately. Use the interpreters selected in step 3 for both figure commands.

```sh
"$FIGURE_PYTHON" figure_companion/run_figures.py --source-run ../private/run --output ../private/figures
review_r --vanilla ../revision/redraw_Fig2_20261120.R \
  ../private/run/s1/reproducibility/analysis/subsets.csv ../private/Fig2.tif
shasum -a 256 -c - <<'FIG2_SHA256'
6cc148ba76a4952955299aa4c35673f582a8d65301c33c1de0094a1cf001a947  ../private/run/s1/reproducibility/analysis/subsets.csv
9a6dc751afcb7d62c2af89cc281e6f7416b2d54617c50d62e27ee67d86a21592  ../private/Fig2.tif
FIG2_SHA256
```

Use `../private/Fig2.tif` for v4 Fig 3 (identical SHA-256 `9a6dc751afcb7d62c2af89cc281e6f7416b2d54617c50d62e27ee67d86a21592`); v4 Fig 1 combines the study workflow with the verified Table 1A counts and Table 1B correlations, and v4 Fig 2 promotes the dynamic/fixed and random-250 benchmark plot. The base command also exports the historical Fig 2 in the Fig 1 directory. The revised script reads the 60-row subset summary (identical in bytes to S1 Table), checks its denominators and plots both percentages using all retained patients in each subset. It requires R with a Cairo TIFF device and Arial. The tested revised figure is a 2,250 × 1,500 RGB TIFF at 300 dpi, LZW-compressed (SHA-256 `9a6dc751afcb7d62c2af89cc281e6f7416b2d54617c50d62e27ee67d86a21592`). Graphics and R session records can vary by environment. Check the plotted counts and denominators separately if rendering bytes differ.

On 20 November 2026, the base archive and the 20 November addendum passed a fresh end-to-end run using the three official input digests above. All seven base stages completed. The aggregate JSON and revised Fig 2 TIFF matched the stated digests. This check used existing installations of the specified software. On 25 November, the cumulative addendum was extracted into a fresh private directory. Using the verified 20 November base-run outputs, the earlier and four new Python analyses reproduced all five packaged JSON files byte for byte. The independent R tree check reproduced the packaged TSV, and the figure script reproduced the revised Fig 2 TIFF. In a separate fresh private rehearsal of revision 3, all five JSON files, both aggregate TSVs (including the new C2 destination summary), and the revised Fig 2 TIFF matched their references byte for byte. This rehearsal reused the verified base-run outputs. A separate Python check confirmed all 27 C2 destination quantiles against the saved trial labels and scores. A journal reviewer link still awaits approval and guest testing.

Keep generated linkage, patient-level results, case files and logs in the private working directory. The analysis starts with 91 archived enrichment scores. It does not rerun RNA preprocessing or GSVA and does not estimate treatment or survival effects.
### Post hoc sensitivity checks added on 26 November 2026 (Tables E–G in S2 Text)

From the same private base run (`../private/run`), the standalone scripts `04_Reproduction/extra_review_analyses_20261126.py` and `04_Reproduction/extra_review_check_20261126.R` reproduce (1) CheckMate025 treatment-arm balance across transitions (Table E in S2 Text), (2) Rousseeuw silhouette widths and PC1 geometry in Braun and JAVELIN (Table F in S2 Text), and (3) seven alternative distance/linkage combinations on the 311-to-250 restriction (Table G in S2 Text):

```sh
"$NUMERIC_PYTHON" extra_review_analyses_20261126.py \
  --run ../private/run \
  --output ../private/extra_review_analyses_aggregate_20261126.json
cmp extra_review_analyses_aggregate_20261126.json ../private/extra_review_analyses_aggregate_20261126.json
review_r --vanilla extra_review_check_20261126.R ../private/run
```

**End-to-end local verification note (26 November 2026, Apple Silicon `macOS arm64`).** Using Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1, R 4.5.3 (with PNG/Cairo/TIFF), and Pillow 13.0.0 from the three SHA-256-verified official inputs, all seven base pipeline stages passed; all 322 S1 R partition checks, 1,102 extended R checks, and 777 medoid checks passed (`TRUE`); 15/15 `analysis_numeric` files, 9/9 `frequency_product` data/plot files, 7/7 analytical figures, all five r3 JSONs, both r3 R TSVs, `subsets.csv` (`6cc148ba...`), and the re-rendered `Fig2.tif` (`9a6dc751...`, numbered Fig 3 in v7) matched their packaged references byte for byte. On `macOS arm64` OpenBLAS, `s1/reproducibility/analysis/results.json` differed in its canonical SHA-256 due to 1-ULP IEEE-754 float64 rounding in unrounded 16-digit floats (transition counts identical; 3×3 correlation matrix matched r3 to `4.6e-11`); reviewers on ARM64 architectures should verify numerical fields in `results.json` directly if its SHA-256 differs. The three 26 November 2026 post hoc sensitivity checks matched identically between Python 3.11.18 and base R 4.5.3 (aggregate JSON SHA-256 `40b563d562f6e58f94e202014c0709924a10328903781c537fe4cb322a5eb4de`).
