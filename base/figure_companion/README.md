# Figure rendering companion, local candidate
No expression matrices, patient labels, subset results, rendered files, host paths, or run logs are distributed in this ZIP. Generate the two private input CSVs with S1 first. This code does not refit any model or recluster; it only redraws manuscript Figures 1 and 2.

Requires R with Cairo PNG and Arial installed, and Python with Pillow (a normal installation from its standard package registry is not performed by the runner). Use an empty target, not the source folder:
```
python3 run_figures.py --source-run /path/to/completed-S1/run --output /path/to/new/private-figure-run
```
If needed, supply the same RSCRIPT_COMMAND_JSON as S1. The companion checks the two generated inputs against the expected hashes, checks numerical drawing arguments, draws a presentation PNG and export-proofs an equivalent 300 dpi LZW TIFF per figure. Font libraries may change rendering; do not treat cross-platform graphical bytes as numerical failures. Retain all run outputs locally. The renderer does not upload anything. Match the journal and review licensing before releasing any material.
