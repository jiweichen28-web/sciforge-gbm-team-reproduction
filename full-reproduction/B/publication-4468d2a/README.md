# B publication figures · 4468d2a

Seven independent 183 mm wide figures indexed by A. The PDF embeds pure-black Arial at 9 pt or larger, the SVG retains editable Arial labels, and the PNG is 320 dpi. The series use the shared palette (#69A9BA, #E3A767, #AD93C5, #84B88A) with neutral gray and distinct markers or line styles. All seven plot TSVs match the first delivery (0053053) byte for byte. The exact input rows, panel keys, source paths and physical source line numbers appear in each corresponding TSV. Supplemental rows carry patient/section keys and denominators. See captions.md for scientific scope.

Replay from B's repository root, with the C worktree adjacent. Arial defaults to the macOS supplemental font and can be supplied with --font.

```sh
d=full-reproduction/B/publication-4468d2a
shasum -a 256 -c "$d/figures/sources.sha256"
out=$(mktemp -d)
data/cache/b-full-env/bin/python "$d/plot.py" "$out/figures"
data/cache/b-full-env/bin/python "$d/verify.py" "$out/figures"
(cd "$d" && shasum -a 256 -c output.sha256)
```

AT14 abundance and ordering were already delivered independently in A's incoming/B-S06-300-recompare-4ef36fa/validated. They include the full 89-state relationships, the 40-round auxiliary and the four-section spot TSV. The figure uses 40 and exact 300 as the same-reference trajectory comparison. The publication package does not require refitting any posterior.

S06 uses C's independently recomputed rows from C's atlas-prep-v1 (a1f807f), derived from reconciliation 65dd807. The original B mask, independent C recomputation and boundary-tolerant harmonization are documented in C's roles/C/review, including changed_spot_keys.tsv.gz keyed by section, spot_id, threshold, rule and arm.
