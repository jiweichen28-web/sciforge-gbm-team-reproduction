# Publication files

[Report and appendix](report.md) · [Figure index](figure-index.tsv) · [Figure provenance and source keys](figure-sources.tsv)

Each topic has a standalone PDF, editable-text SVG, 320 dpi PNG and exact plotting TSV. The figure index records the assigned research owner. Plots were assembled from the reviewed role tables. S06 uses C's independent recalculation of the B and C masks and their boundary harmonization.

From the repository root, use the locked environment and run:

```sh
.venv/bin/python full-reproduction/publication-v1/plot_A.py
.venv/bin/python full-reproduction/publication-v1/plot_reviewed.py
.venv/bin/python full-reproduction/publication-v1/plot_S06.py
shasum -a 256 -c full-reproduction/publication-v1/source-files.sha256
shasum -a 256 -c full-reproduction/publication-v1/output-files.sha256
```

The source manifest includes local sealed handoffs under `full-reproduction/incoming/`. Keep those inputs with the workspace to regenerate figures. The plotted TSVs travel with the publication files. Set `ARIAL_FONT` to the Arial font file on systems where the macOS default path is unavailable.
