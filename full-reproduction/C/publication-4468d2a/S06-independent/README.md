# S06 | Independent Hypoxic 1 spot-level reconciliation for B and A

The replay used the exact pinned tissue spot inputs listed in `frozen-sources.tsv` with verified SHA-256 and bytes. The spot join key is patient, site, section, spot_id, array_row, array_col. Six malignant state columns are resolved through the frozen dictionary. Keep tissue spots with six finite nonnegative amounts and a positive sum. At each spot compute q = Hypoxic 1 amount / sum of six malignant amounts. Use exclusive membership among the eight preset histopathology regions at coverage ≥0.90. B masks coverage outside [0,1]. C applies the same threshold to all finite values. The tolerant rule clips within 10⁻¹² of the bounds and masks outside that tolerance.

For each patient and arm, the numerator of the arm mean is Σq and the denominator is the valid spot count n. The contrast in percentage points is 100 × [(Σq/n) pseudopalisade − (Σq/n) cellular tumor]. The raw summed Hypoxic 1 amounts and six-state denominators are separate columns for audit. For the same-section comparison, each section must first contribute at least five valid spots per arm. Both scopes then require at least 20 valid spots per arm per patient.

| Scope | Rule | AT15 pseudopalisade Σq / n | AT15 cellular tumor Σq / n | Difference (pp) |
|---|---|---:|---:|---:|
| All sections | B strict | 5.365092110953 / 26 | 388.811025366292 / 14,435 | +17.941440 |
| All sections | C finite and tolerant | 5.365092110953 / 26 | 694.077187511502 / 21,522 | +17.410004 |
| Same section | B strict | 5.365092110953 / 26 | 0.094699490118 / 4 | Undefined |
| Same section | C finite and tolerant | 5.365092110953 / 26 | 1.885850148949 / 33 | +14.920272 |

The same-section rows show the observed arms of AT15-BRA-4-FO-C3-S33. B excludes the entire section at eligibility. C and tolerant admit 7,087 additional valid AT15 cellular tumor spots across sections and 29 additional cellular tumor spots within S33. The all-section C minus B contrast is −0.531436 pp. Patient-equal results equal AT15 because it is the sole eligible patient in each defined analysis. Excluding AT15 leaves no eligible patient. All C and tolerant memberships agree. See the spot keys and eight overlap fields in `changed-spot-keys.tsv` and the full arm and contrast tables for every section and patient.
