# Spatial organization and malignant cell states in glioblastoma

**Regional state heterogeneity and coexistence within selected inferred clones were reproduced, alongside direct molecular evidence for hypoxia-associated organization in tumour tissue and engrafted organoids.** Pathology contrasts and the survival association were sensitive to weighting or cohort. The proposed direction of state transitions and intercellular signalling remain model-based inferences.

**The study design allowed regional, genetic and molecular explanations of heterogeneity to be tested together.** In *A spatiotemporal cancer cell trajectory underlies glioblastoma heterogeneity* (*Nature* **660**, 244–254 (2026)), Grant de Jong and colleagues combined multiregion sampling of 12 glioblastomas with transcriptional, epigenomic and genomic profiling, spatial transcriptomics, pathology and organoid engraftment. They proposed a trajectory from developmental-like states towards glial injury responses and hypoxia, associated with distinct tissue regions and recurring across subclones. Three research entities used a versioned state dictionary to align labels. A recomputed nuclear composition and reviewed cross-modal evidence, B evaluated spatial pathology, and C analysed clones, latent time, organoids and communication. [Nature article](https://www.nature.com/articles/s41586-026-11234-8) · [Public data portal](https://www.gbmspace.org/) · [Author code](https://github.com/BayraktarLab/GBM_space_paper)

## Regional composition and genetic structure

**Dominant malignant states changed across sites in 8 of 12 patients even after excluding sites with fewer than 100 malignant nuclei.** AT13 lost its coarse-state switch after its 16-nucleus site was excluded (Fig. S01).

**Genetic structure was associated with state composition, and individual inferred clones could contain several states.** Across 34 AT3 regions of interest the root clone was positively associated with OPC–NPC-like abundance and negatively associated with AC–gliosis–hypoxia abundance. A terminal clone showed the reverse pattern and clone 3 had near-zero correlations. AT10 clones 1 and 2 each supported multiple malignant states separately in FO-1 and FO-2. Clones 3 and 4 failed to support two states under the same-site restriction.

**Published latent time favoured the proposed developmental-to-injury ordering, with identifiable exceptions.** Gliosis–hypoxia was later than developmental-like states in 87 of 90 patient–clone–site strata containing both groups. Only two of four AT5 strata supported that direction. The spliced and unspliced measurements needed for independent trajectory fitting were unavailable.

## Hypoxia and tissue pathology

**Perinecrotic enrichment was more stable to pooling than enrichment in the necrotic core.** Among four evaluable patients, the Hypoxic 1 share of the six-state abundance was higher in perinecrotic tissue than in cellular tumour under both weighting schemes (Fig. 01). Only AT15 met the strict pseudopalisade comparison criteria, where enrichment was 17.41 percentage points overall and 14.92 within one section. In the necrotic core the difference changed from −5.56 points with pooled spots to +27.48 with equal patient weighting.

**Direct measurements supported several hypoxia markers, with differences between assays and contrasts.** AT15 pseudopalisades had 52.40 more VEGFA UMIs per 10,000 total UMIs than cellular tumour, while ANXA2 was lower. In a separate within-site cell-type comparison using Xenium, HILPDA, BNIP3L and VEGFA were higher in Hypoxic than in AC-progenitor-like cells in eight of eight evaluable patients (Figs. 02–03). HILPDA agreed in the matched RNA and ATAC analyses in all 12 patients. Gliosis-like AQP4 had opposite RNA and ATAC effects in five patients (Fig. 04).

**Against the published layer, the exact 300-epoch fit lowered mean absolute error in all eight section–state comparisons with the 35-epoch fit, improved Hypoxic 1 ranking in all four sections while its mean abundance remained low, and reduced Hypoxic 2 rank agreement in both FO-4 sections (Fig. 11).** The 35→300 comparison changed both reference and spatial training. The same-reference 40→300 contrast showed the same directional pattern. At fixed rank 16 and within the same four AT14 sections, the 300-epoch layer improved average restart agreement and mean agreement with the published Fig. 2b loadings, while the weakest factor match fell.

![Hypoxic 1 by pathology and pooling](figures/01-hypoxia-pathology.png)

**Figure 01.** Hypoxic 1 share relative to cellular tumour under pooled and equal-patient weighting. The second panel compares core spots with same-section controls within 250 µm.

![Pseudopalisade marker differences](figures/02-pseudopalisade-umi.png)

**Figure 02.** AT15 pseudopalisade minus cellular tumour marker counts per 10,000 UMIs. The expanded panel excludes VEGFA (+52.40) to show smaller differences, including ANXA2 (−0.029).

![Patient-level Xenium marker contrasts](figures/03-xenium.png)

**Figure 03.** Same-site patient contrasts relative to AC-progenitor-like cells. The 315-plex panel covers eight patients; the 460-plex panel covers AT6. Absent targets are labelled.

![Matched RNA and ATAC contrasts](figures/04-rna-atac.png)

**Figure 04.** Patient-level RNA expression and ATAC gene-score differences for HILPDA and AQP4. Separate panels retain each assay’s native units and scale.

![AT14 same-reference comparison](figures/11-at14.png)

**Figure 11.** Rank agreement, signed mean bias and mean absolute error against the published layer by section and state. The 35-epoch fit used a short-trained reference. The 40- and 300-epoch fits share the formal reference.

## Organoids and extended evidence

**Engrafted organoids independently supported radial organization of malignant states.** Hypoxic labels were shifted inward in 38 of 40 sections and Proliferative labels outward in all 40 (Fig. 07). E30 D7-S8-A1 reversed the hypoxic direction. In E25, direct HILPDA counts were more internal in 15 of 16 sections and OLIG1 counts more external in all 16 (Figs. 07–08). All 45 post-engraftment state fractions matched the publication when calculated among labelled positive cells (Fig. 09).

![Organoid radial label contrasts](figures/07-organoid-labels.png)

**Figure 07.** Each point is a section-level mean inward-rank contrast against other annotated cells. The 40 sections use a hull ratio of 0.05 and require at least ten cells in each group.

![Organoid radial transcript contrasts](figures/08-organoid-counts.png)

**Figure 08.** A–B show the percentage of labelled engrafted cells with at least one raw HILPDA or OLIG1 UMI in each of five radial bins, pooled across eight E25 sections per time point. C–F show section-level medians of untrimmed per-organoid Spearman correlations for four markers across 16 sections.

![Organoid state fractions](figures/09-organoid-proportions.png)

**Figure 09.** Published and recomputed state fractions among labelled positive cells in the five post-engraftment groups (45 group–state pairs). Baseline groups are tabulated separately in the [Day 0 appendix table](fig5d-day0.tsv).

**Gliosis-associated tensor structure was recovered, while the survival association depended on cohort.** Independent rank selection gave five gliosis-associated factors, all matched to the authors' displayed loadings across donor, ligand–receptor, source and target axes (Fig. 05). Expression of SPP1 and CD44 in the respective cell populations was detected in all seven donors (Fig. 06). The survival difference observed in TCGA was not reproduced with the published Wang CPTAC endpoints (Fig. S07).

![Gliosis factor correspondence](figures/05-gliosis-tensor.png)

**Figure 05.** Five paired gliosis factors across the author loading axes for seven donors, 687 ligand–receptor pairs, four sender states and three receiver states.

![Observed donor SPP1 and CD44 expression](figures/06-spp1-cd44.png)

**Figure 06.** Summed UMIs and percentages of cells with detected SPP1 in the two TAM groups or CD44 in Gliosis-like cells, across seven donors.

**The strongest evidence is for spatial state organization and coexistence within selected inferred clones.** Figure 10 aligns these conclusions with the observed measurements and separates them from the inferred ordering and signalling.

![Evidence by observation and claim](figures/10-evidence.png)

**Figure 10.** Claim-level judgments distinguish the measurement layer from its source and scope. A, B and C refer to the independent research entities described above.

## Appendix

**The regional analysis counted 1,025,329 nuclei from 155 libraries and 57 sites.** Among them, 657,275 were malignant. Coarse and fine composition were computed at each site using malignant nuclei as denominator. The site-pair total variation was half the sum of absolute differences in state fractions. Each patient contributed one median per resolution to the cross-patient summary. The RNA–Visium comparison used 49 matched sites and the states shared by each comparison. AT13 FO-4 gave Jensen–Shannon distances of 0.753 to its own Visium site and 0.452 to FO-3.

| Regional result | Denominator | Estimate |
|---|---|---:|
| Coarse median total variation | 12 patient-specific medians across 166 site pairs | 32.78 pp |
| Fine median total variation | Same two-stage median | 42.61 pp |
| Coarse dominant-state switch, all sites | Patients with eligible pairs | 9/12 |
| Coarse switch, ≥100 malignant nuclei per site | 12 patients, 161 site pairs | 8/12 |
| RNA–Visium agreement favouring same site | 164 directed contrasts across 49 matched sites | 109/164 |

![Composition and nuclear depth by site](figures/S01-composition.png)

**Figure S01.** Patient medians of pairwise total variation, site depth, and dominant-state switches before and after excluding sites with fewer than 100 malignant nuclei. A circle marks at least one switching pair and a cross marks none. AT13 lost its coarse-state switch after the 16-nucleus site was excluded.

**The same-site clone result depended on support and sampling.** AT10 clones 1 and 2 supported seven and five coarse states among 537 and 182 eligible nuclei at FO-1, and four and five states among 731 and 399 nuclei at FO-2. A state needed at least ten nuclei and a 3% fraction. For AT3, the root-clone correlations were +0.603 for OPC–NPC-like and −0.660 for AC–gliosis–hypoxia. The terminal-clone correlations were −0.608 and +0.637. In the latent-time comparison, AT5 clone at5_2 at FO-1 had a median gliosis–hypoxia minus developmental difference of −0.10827, with 102 and 452 nuclei respectively.

### Clone and latent-time strata

| Patient and site | Inferred clone | Eligible nuclei | Supported coarse states |
|---|---:|---:|---:|
| AT10 FO-1 | 1 | 537 | 7 |
| AT10 FO-1 | 2 | 182 | 5 |
| AT10 FO-2 | 1 | 731 | 4 |
| AT10 FO-2 | 2 | 399 | 5 |

| Patient, clone and site | Developmental nuclei | Gliosis–hypoxia nuclei | Median latent-time difference |
|---|---:|---:|---:|
| AT5 at5_2 FO-1 | 452 | 102 | −0.10827 |
| AT5 at5_2 FO-4 | 12 | 3 | −0.02186 |
| AT15 at15_3 FO-D2 | 12 | 13 | −0.02308 |

### Pathology weighting and independent denominator checks

**Pathological effect sizes depended on the unit of analysis.** The strict AT15 pseudopalisade contrast used 26 target and 21,522 reference spots across sections, and 26 and 33 within S33. The perinecrotic Hypoxic 1 differences were +1.81 and +29.34 percentage points for pooled spots and equal patient weights. Three of four patients showed positive core effects, with AT10 negative. Direct marker rates used positive-depth spots and summed UMIs. Xenium cell-type contrasts were matched by sampling site and did not register cells to Visium pathology masks.

**Leave-one-patient-out results distinguish within-patient direction from pooling effects.** Relative to cellular tumour, the four-patient core comparison included 10,515 core and 60,738 reference spots. The table recalculates the pooled contrast using the remaining spot counts and the patient-equal contrast using the remaining patient differences.

| Region | Patient omitted | Region / reference spots for omitted patient | Patient contrast (pp) | Pooled contrast after omission (pp) | Equal-patient contrast after omission (pp) |
|---|---|---:|---:|---:|---:|
| Necrosis | AT10 | 1,173 / 18,767 | -0.59 | -9.57 | +36.83 |
| Necrosis | AT15 | 9,160 / 21,522 | +3.12 | -4.69 | +35.60 |
| Necrosis | AT3 | 111 / 7,686 | +59.88 | -3.19 | +16.68 |
| Necrosis | AT4 | 71 / 12,763 | +47.50 | -1.28 | +20.80 |
| Perinecrotic | AT10 | 638 / 18,767 | +3.30 | +0.71 | +38.02 |
| Perinecrotic | AT15 | 1,392 / 21,522 | +4.91 | +7.25 | +37.48 |
| Perinecrotic | AT3 | 92 / 7,686 | +61.65 | +1.57 | +18.57 |
| Perinecrotic | AT4 | 113 / 12,763 | +47.51 | +3.18 | +23.28 |

**Independent pseudopalisade estimates agreed in direction, with a numerical-boundary difference in eligibility.** At 0.90 exclusive overlap, B discarded coverages outside [0,1]; C used finite values when applying the threshold. Values just above 1 explain the denominator discrepancy. Clipping within 10⁻¹² of the physical bounds reproduced C’s memberships. The within-section rule required five valid spots per arm per section; both scopes required at least 20 per arm per patient. The arm numerator is the sum of spot-level Hypoxic 1 fractions and the denominator is the number of valid spots.

| Scope | Mask | Pseudopalisade sum / spots | Cellular tumour sum / spots | Difference (pp) |
|---|---|---:|---:|---:|
| All AT15 sections | B strict | 5.36509 / 26 | 388.81103 / 14,435 | +17.94 |
| All AT15 sections | C finite and harmonized | 5.36509 / 26 | 694.07719 / 21,522 | +17.41 |
| AT15 S33 | B strict | 5.36509 / 26 | 0.09470 / 4 | Ineligible |
| AT15 S33 | C finite and harmonized | 5.36509 / 26 | 1.88585 / 33 | +14.92 |

Removing AT15 leaves no eligible patient. The [patient](appendix-bc-patients.tsv), [section](appendix-bc-sections.tsv) and [changed-spot](appendix-bc-spot-keys.tsv.gz) tables provide the audit keys behind Fig. S06.

**The AT14 refit comparison preserved four section keys and 89 states.** The same-reference contrast used seed 0 and a 400-epoch reference with 32 draws. The 35-epoch spatial model used a different, three-epoch reference. The 310-epoch checkpoint came from the earlier spatial trajectory and supplies supplemental evidence. The exact 300 comparison is restricted to posterior abundance and ordering. Its four sections contained 13,387 aligned tissue spots.

### AT14 comparison with the 35-epoch fit

Both the reference signature and the spatial training budget differ between fits. Bias is the fitted mean minus the published mean. MAE is the mean absolute difference across aligned spots.

| Section | State | Spots | Spearman at 35 → 300 | Mean bias at 35 → 300 | MAE at 35 → 300 |
|---|---|---:|---:|---:|---:|
| FO-2_1 | Hypoxic 1 | 3,534 | 0.321 → 0.602 | -2.603 → -2.549 | 2.713 → 2.656 |
| FO-2_1 | Hypoxic 2 | 3,534 | 0.606 → 0.682 | +0.108 → +0.078 | 0.235 → 0.183 |
| FO-2_2 | Hypoxic 1 | 3,192 | 0.720 → 0.875 | -5.043 → -4.993 | 5.128 → 5.034 |
| FO-2_2 | Hypoxic 2 | 3,192 | 0.859 → 0.925 | -0.031 → -0.074 | 0.238 → 0.191 |
| FO-4_1 | Hypoxic 1 | 2,746 | 0.655 → 0.788 | -0.124 → -0.183 | 0.464 → 0.399 |
| FO-4_1 | Hypoxic 2 | 2,746 | 0.580 → 0.418 | +0.226 → +0.132 | 0.227 → 0.132 |
| FO-4_2 | Hypoxic 1 | 3,915 | 0.443 → 0.768 | -0.320 → -0.398 | 0.599 → 0.543 |
| FO-4_2 | Hypoxic 2 | 3,915 | 0.414 → 0.324 | +0.217 → +0.116 | 0.217 → 0.117 |

### AT14 same-reference comparison

| Section | Spots | Hypoxic 1 Spearman at 40 → 300 | Hypoxic 1 bias at 300 | Hypoxic 2 Spearman at 40 → 300 | Hypoxic 2 MAE at 40 → 300 |
|---|---:|---:|---:|---:|---:|
| FO-2_1 | 3,534 | 0.337 → 0.602 | −2.549 | 0.608 → 0.682 | 0.232 → 0.183 |
| FO-2_2 | 3,192 | 0.733 → 0.875 | −4.993 | 0.859 → 0.925 | 0.237 → 0.191 |
| FO-4_1 | 2,746 | 0.669 → 0.788 | −0.183 | 0.517 → 0.418 | 0.222 → 0.132 |
| FO-4_2 | 3,915 | 0.464 → 0.768 | −0.398 | 0.348 → 0.324 | 0.211 → 0.117 |

### AT14 fixed-rank spatial factors

The three input layers each used rank 16, ten prescribed starts and a 20,000-iteration limit. Restart stability is the average symmetric best-loading correlation over 45 restart pairs. Author agreement uses the predeclared seed 0 with one-to-one factor matching on 37 shared Fig. 2b states.

| Input | Restart correlation | Mean author cosine | Minimum author cosine | Fits at iteration limit |
|---|---:|---:|---:|---:|
| Published abundance | 0.974 | 0.932 | 0.585 | 0/10 |
| 35-epoch posterior | 0.532 | 0.568 | 0.340 | 0/10 |
| Exact 300-epoch posterior | 0.874 | 0.662 | 0.312 | 4/10 |

The exact-300 seed 0 reached the iteration limit. Its loading comparison is conditional on that budget. The [numerical summary](tables/at14-rank16-summary.tsv), [seed diagnostics](tables/at14-joint-300-fit-diagnostics.tsv), [factor matches](tables/at14-loading-match.tsv) and [analysis script](tables/at14-compare-4ef36fa.py) retain the fit and matching keys.

### Paired RNA and ATAC marker directions

Each entry counts patients with a strictly positive Hypoxic contrast against the other malignant states in both expression and accessibility gene scores. The [patient-level effects](tables/hypoxic-paired-effects.tsv) retain both denominators. Figure 04 also shows AQP4 in Gliosis-like cells, a separate contrast.

| Marker | Patients positive in both modalities |
|---|---:|
| HILPDA | 12/12 |
| VEGFA | 12/12 |
| NDRG1 | 12/12 |
| SLC2A1 | 12/12 |
| BNIP3L | 11/12 |
| ANXA2 | 10/12 |
| SERPINE1 | 6/12 |

**Organoid positivity and state composition used different denominators.** The 40-section public table contained 52,940 labelled positive cells among 915,398 cells. The 45 state fractions used positive cells within each post-engraftment group. The 16-section molecular comparison was restricted to E25 and used direct transcript counts. Original image segmentation and EGFP classification were outside the independent reanalysis.

**The gliosis match concerns displayed loadings.** Five factors paired one to one across four axes, with the minimum best-fit axis cosine exceeding 0.99999999. A different restart changed the highest-ranked ligand–receptor label for one matched factor from SDC2–PTPRJ to PDGFC–PDGFRB. Author CP weights were unavailable.

**The survival comparison used separate cohorts and endpoint definitions.** There were 71 patients per group in TCGA and 24 per group in the Wang published-endpoint comparison. Log-rank P values were 0.040 and 0.493. Substituting GDC endpoints for the same Wang cohort gave P = 0.518. The exact inclusion rules for the paper's joint cohort were unavailable.

![Survival by state module and cohort](figures/S07-survival.png)

**Figure S07.** Kaplan–Meier estimates for NPC–OPC-like 1 and Gliosis–hypoxia, with cohort-specific log-rank tests. Numbers at risk are shown below.

| Cohort | State module | Day 0 | Day 250 | Day 500 | Day 750 | Day 1,000 |
|---|---|---:|---:|---:|---:|---:|
| TCGA-CDR | NPC–OPC-like 1 | 71 | 50 | 23 | 13 | 8 |
| TCGA-CDR | Gliosis–hypoxia | 71 | 36 | 15 | 9 | 5 |
| Wang published | NPC–OPC-like 1 | 24 | 19 | 12 | 6 | 1 |
| Wang published | Gliosis–hypoxia | 24 | 19 | 11 | 6 | 2 |

### Supplementary figure guide

The [figure data and analysis keys](figure-sources.tsv) cover each standalone figure. Additional results are shown in the figures below.

| Figure | Comparison and denominator |
|---|---|
| [02](figures/02-pseudopalisade-umi.png) | AT15 marker contrasts in pseudopalisades and cellular tumour per 10,000 total UMIs. |
| [03](figures/03-xenium.png) | Three markers in Hypoxic versus AC-progenitor-like cells from matched sites in eight patients. |
| [05](figures/05-gliosis-tensor.png) | Five paired gliosis factors across four loading axes, with one point per shared axis key and factor. |
| [06](figures/06-spp1-cd44.png) | Total observed UMIs and fraction of cells with detection in the source and target populations for seven donors. |
| [07](figures/07-organoid-labels.png) | Radial position differences for published labelled states relative to other cells, by section. |
| [08](figures/08-organoid-counts.png) | Untrimmed HILPDA and OLIG1 count correlations with radial position, retaining individual organoid and section keys. |
| [S02](figures/S02-rna-visium.png) | Same-site and off-site Jensen–Shannon distances for directed within-patient comparisons. |
| [S03](figures/S03-at3-roi.png) | Spearman correlations between inferred clone and state fractions across 34 matched AT3 regions. |
| [S04](figures/S04-at10-clones.png) | Four AT10 sites, with states marked by support among concordantly assigned malignant nuclei at clone probability >0.90. Support requires ten nuclei and a 3% fraction. |
| [S05](figures/S05-pseudotime.png) | Median gliosis–hypoxia minus developmental latent time across 90 strata, with both nuclear denominators for the three reversals. |
| [S06](figures/S06-pseudopalisade.png) | Independent B and C results at exclusive overlap ≥0.90 across AT15 sections and within S33. The original B strict mask and independent C recomputation differ at the overlap boundary. The harmonized tolerance reproduces C’s counts and effects. |
| [S08](figures/S08-sensitivity.png) | Effects of pathology overlap and minimum spot count on both pooling estimates. |

Factor recovery is evaluated for the gliosis tensor and for the fixed-rank spatial analysis of four sections from one patient, AT14.
