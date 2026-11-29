# Local candidate | source-first fixed-score renal audit
This ZIP contains code, attribution/source metadata, expected output digests and instructions, not the published score matrices or a derived clinical extract. It is not an archival release. Do not distribute locally generated subject-keyed outputs until rights and relevant permissions are confirmed.

1. From [the original score archive](https://doi.org/10.5281/zenodo.11942459), obtain `Enrichment-Angio-Immune-Clusters-Braun.txt` and `Javelin-Renal-Enrichment-and-Cluster-Results.txt`.
2. Obtain the official [Braun supplementary workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-020-0839-y/MediaObjects/41591_2020_839_MOESM2_ESM.xlsx). Motzer's workbook is used for provenance notes only and is not required by this runner. See `source_index.tsv`.
3. Use Python with NumPy 2.4.6, SciPy 1.17.1, and R 4.5.3 with Cairo and PNG. The dependencies are declared but are not downloaded or installed by the runner. Prefer a pre-existing environment with those versions.
4. Start a new run outside this unpacked code folder:
```
python3 run_all.py --braun-workbook /path/to/braun.xlsx --braun-scores /path/to/braun.txt --javelin-scores /path/to/javelin.txt --output /path/to/new/private-run
```
Set `RSCRIPT_COMMAND_JSON` if Rscript requires a wrapper. A wrong source digest or existing output directory intentionally stops the run. The code builds the fixed 311-row bridge locally, verifies bytes, runs the unmodified numerical scripts in a private temporary staging directory, and writes the aggregate receipt `OFFICIAL_SOURCE_VERIFICATION.json` alongside the other outputs. Private results and logs may contain study IDs or machine paths; do not upload the run directory. The nested manifests may name exact files created or supplied at runtime; neither those files nor private outputs are bundled. The analysis starts from published immutable enrichment scores, not sequencing or GSVA, and does not estimate survival or treatment effect.
