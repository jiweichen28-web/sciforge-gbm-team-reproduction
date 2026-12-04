# C publication delivery for A | 4468d2a

Seven standalone figures follow A's frozen `figure-index.tsv`. Figures 05–08 were generated first. Each figure has a one-page PDF, editable SVG, 320 dpi PNG and long TSV with panel ID. All have a 183 mm canvas and black Arial labels at 9 pt or larger. The shared palette is #69A9BA, #E3A767, #AD93C5 and #84B88A, with neutral gray and distinct markers for additional categories. See `captions.md` for the English captions and science limits. B and A's independent S06 tables are under `S06-independent/`.

| Figure | Frozen source and row keys |
|---|---|
| 05 | `../atlas-prep-v1/plot-data/l05-axis-[0–3]-loadings.tsv` uses exact axis keys in `../L05-formal-v1/axis-[0–3]-loadings.tsv`. Join `l05-author-matches.tsv` by axis and fitted factor to the globally assigned author factor. Workbook path, member and hashes are in `../L05-formal-v1/author-source.json`. |
| 06 | `../atlas-prep-v1/plot-data/l02-spp1-cd44.tsv`, from `../communication-v1/L02_selected_direct_umi.tsv`. Key donor × edge × arm for the sources, donor × target state × gene for shared CD44 after verifying equivalent denominators and counts. Panel B is 100 × positive_cells/n_cells. |
| 07 | `../atlas-prep-v1/plot-data/g04-main.tsv`, from `../figures-v1/gbo_state_input.tsv`. Key specimen × state under gfp=All and ratio=0.05. |
| 08 | Panels A–B use the hash-verified raw UMI and position columns from all 16 E25 `../gbo/verified-sections/<specimen>/cells.tsv.gz` extracts, keyed by specimen × organoid × cell_id. C–F retain the previous section correlations. `../atlas-prep-v1/plot-data/g05-sensitivity.tsv`, from `../figures-v1/gbo_marker_input.tsv`. Key specimen × day × gene × hull ratio × UMI quantile. Denominators and section median independently cross-checked against the defined organoid-level rows in `../gbo/G05_marker_radial_all.tsv` at the same keys plus organoid. |
| S03 | `../atlas-prep-v1/plot-data/k05-roi.tsv`, from `../special/K05_roi_correlations.tsv`; key clone × state grouping. Roots and tips refer to the released parent vector. |
| S04 | `../atlas-prep-v1/plot-data/k01-same-site.tsv`, from repo-root `roles/C/tables/clone_composition.tsv`; key site × clone × coarse state within the joint filter. Zero-denominator fractions are represented as NA. |
| S05 | `../atlas-prep-v1/plot-data/t01-paired-strata.tsv` from `../figures-v1/t01_unique_nuclear_site.tsv`; key patient × Patient_Clone × site_id with the released diversity flag. Both states are required. Panel B repeats the three negative rows keyed in `../figures-v2/t01-exception-keys.tsv`. |
| S06 audit | `data/frozen_inputs.tsv`, `config/analysis.yaml` and `roles/C/inputs/A-state-dictionary-v1.tsv` resolve the source files, rule and state columns. The independent directory lists input hashes, arm-specific numerator and denominator, eligibility and contrasts, and full changed spot keys. |

Replay from the C repository root with Python 3.12.14 and `../L05-search-portable-v1/plot-requirements.lock` relative to this directory. Set `ARIAL_FONT` if Arial lives outside the default macOS location. Tested font SHA-256 is `525979822591a3447cfc49d943d6f7683508e25543407871c0ed8fed05fd2bd9`.

```sh
p=full-reproduction/C/publication-4468d2a
out=$(mktemp -d)
python -B "$p/plot.py" --out "$out/figures"
python -B "$p/recalculate_s06.py" --out "$out/S06-independent"
diff -qr "$p/figures" "$out/figures"
diff -qr "$p/08-radial-audit" "$out/08-radial-audit"
diff -qr -x README.md "$p/S06-independent" "$out/S06-independent"
python -B "$p/verify.py"  # Requires Poppler command-line tools
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c delivery.sha256)
```

For 08 A–B, a cell enters exactly one of five intervals (0, 0.2], (0.2, 0.4], (0.4, 0.6], (0.6, 0.8] or (0.8, 1]. Rank is the percentile rank of distance from the 0.05 concave-hull boundary among geometrically eligible cells in each organoid. Binning preserves the released engrafted flag, rank and raw UMI values. Curves pool cells within day and bin. `08-radial-audit/organoid-bins.tsv` gives the breakdown by specimen, organoid, gene and bin, including zeros. `08-radial-audit/cell-position-keys.tsv.gz` gives the contributing cell IDs, original centroid and hull distance, radial rank, bin and both genes' raw UMIs. Unbinned organoid totals and positive counts match the reviewed G05 table exactly.

The figure package contains no Other panel or data. Reproduction commands above read frozen inputs and write to the specified replay directory.
