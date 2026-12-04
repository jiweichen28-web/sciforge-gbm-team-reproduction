# Spatial organization and malignant cell states in glioblastoma

**Regional state heterogeneity and coexistence within selected inferred clones were reproduced.** The association between hypoxia and tissue pathology was reproducible within defined comparisons, with its magnitude and sometimes its direction depending on the denominator. The direction of cell-state transitions and communication between cell populations remain model-based inferences. These distinctions also hold when tumour sections are compared with engrafted organoids.

**The study design allowed regional, genetic and molecular explanations of heterogeneity to be tested together.** Grant de Jong and colleagues combined multiregion sampling of 12 glioblastomas with transcriptional, epigenomic and genomic profiling, spatial transcriptomics, pathology and organoid engraftment. They proposed a trajectory from developmental-like states towards glial injury responses and hypoxia, associated with distinct tissue regions and recurring across subclones. Three research entities used a versioned state dictionary to align labels. A recomputed nuclear composition and reviewed cross-modal evidence, B evaluated spatial pathology, and C analysed clones, latent time, organoids and communication. Independent result tables were sealed before cross-checking and integration. [Nature article](https://www.nature.com/articles/s41586-026-11234-8) · [Public data portal](https://www.gbmspace.org/) · [Author code](https://github.com/BayraktarLab/GBM_space_paper)

## Regional composition and genetic structure

**Malignant state composition varied across sites in all 12 patients.** The median of each patient's median site-pair total variation was 32.78 percentage points for coarse states and 42.61 for fine states. Nine patients changed dominant coarse state across sites. Eight still did after requiring 100 malignant nuclei per site, with AT13 losing its switch after exclusion of a 16-nucleus site. RNA and published Visium profiles were closer within the same site than across sites in 109 of 164 directed within-patient comparisons. AT13 FO-4 RNA was closer to FO-3 Visium than to its own site.

**Genetic structure was associated with state composition, and individual inferred clones could contain several states.** Across 34 AT3 regions of interest the root clone was positively associated with OPC–NPC-like abundance and negatively associated with AC–gliosis–hypoxia abundance. A terminal clone showed the reverse pattern and clone 3 had near-zero correlations. AT10 clones 1 and 2 each supported multiple malignant states separately in FO-1 and FO-2. Clones 3 and 4 failed to support two states under the same-site restriction. These are cross-sectional observations within specific inferred clones.

**Published latent time favoured the proposed developmental-to-injury ordering, with identifiable exceptions.** Gliosis–hypoxia was later than developmental-like states in 87 of 90 patient–clone–site strata containing both groups. Only two of four AT5 strata supported that direction. The spliced and unspliced measurements needed for independent trajectory fitting were unavailable.

## Hypoxia and tissue pathology

**Perinecrotic enrichment was more stable to pooling than enrichment in the necrotic core.** Among four evaluable patients, the Hypoxic 1 share of the six-state abundance was higher in perinecrotic tissue than in cellular tumour under both weighting schemes (Fig. 01). Only AT15 met the strict pseudopalisade comparison criteria, where enrichment was 17.41 percentage points overall and 14.92 within one section. In the necrotic core the difference changed from −5.56 points with pooled spots to +27.48 with equal patient weighting.

**Direct measurements supported several hypoxia markers, with differences between assays and contrasts.** AT15 pseudopalisades had 52.40 more VEGFA UMIs per 10,000 total UMIs than cellular tumour, while ANXA2 was lower. In a separate within-site cell-type comparison using Xenium, HILPDA, BNIP3L and VEGFA were higher in Hypoxic than in AC-progenitor-like cells in eight of eight evaluable patients. HILPDA agreed in the matched RNA and ATAC analyses in all 12 patients. Gliosis-like AQP4 had opposite RNA and ATAC effects in five patients (Fig. 04).

**Against the published layer, the exact 300-epoch fit lowered mean absolute error in all eight section–state comparisons with the 35-epoch fit, improved Hypoxic 1 ranking in all four sections while its mean abundance remained low, and reduced Hypoxic 2 rank agreement in both FO-4 sections (Fig. 11).** The 35→300 comparison changed both reference and spatial training. The same-reference 40→300 contrast showed the same directional pattern.

![Hypoxic 1 by pathology and pooling](figures/01-hypoxia-pathology.png)

**Figure 01.** Hypoxic 1 fraction relative to cellular tumour for three pathological regions under two weighting schemes.

![Matched RNA and ATAC contrasts](figures/04-rna-atac.png)

**Figure 04.** Patient-level RNA expression and ATAC gene-score differences for HILPDA and AQP4. Separate panels retain each assay’s native units and scale.

![AT14 same-reference comparison](figures/11-at14.png)

**Figure 11.** Rank agreement, signed mean bias and mean absolute error against the published layer by section and state. The 35-epoch fit used a short-trained reference. The 40- and 300-epoch fits share the formal reference.

## Organoids and extended evidence

**Engrafted organoids independently supported radial organization of malignant states.** Hypoxic labels were shifted inward in 38 of 40 sections and Proliferative labels outward in all 40. E30 D7-S8-A1 reversed the hypoxic direction. In E25, direct HILPDA counts were more internal in 15 of 16 sections and OLIG1 counts more external in all 16. All 45 post-engraftment state fractions matched the publication when calculated among labelled positive cells (Fig. 09). These cross-sectional comparisons leave individual cell histories unresolved.

![Organoid state fractions](figures/09-organoid-proportions.png)

**Figure 09.** Published and recomputed state fractions among labelled positive cells in the five post-engraftment groups (45 group–state pairs). Baseline groups are tabulated separately in the [Day 0 appendix table](fig5d-day0.tsv).

**Gliosis-associated tensor structure was recovered, while the survival association depended on cohort.** Independent rank selection gave five gliosis-associated factors, all matched to the authors' displayed loadings across donor, ligand–receptor, source and target axes. Expression of SPP1 and CD44 in the respective cell populations was detected in all seven donors. This supports expression of both partners. The survival difference observed in TCGA was not reproduced with the published Wang CPTAC endpoints (Fig. S07).

**The strongest evidence is for spatial state organization and coexistence within selected inferred clones.** Recounts test published labels and assignments, direct counts provide a molecular measurement, and refits test recovery from public count matrices (Fig. 10). None supplies a longitudinal observation of a cell changing state.

![Evidence by observation and claim](figures/10-evidence.png)

**Figure 10.** Claim-level judgments distinguish the measurement layer from its source and scope. A, B and C refer to the independent research entities described above.

## Appendix

**The regional analysis counted 1,025,329 nuclei from 155 libraries and 57 sites.** Among them, 657,275 were malignant. Coarse and fine composition were computed at each site using malignant nuclei as denominator. The site-pair total variation was half the sum of absolute differences in state fractions. Each patient contributed one median per resolution to the cross-patient summary. The RNA–Visium comparison used 49 matched sites and the states shared by each comparison. AT13 FO-4 gave Jensen–Shannon distances of 0.753 to its own Visium site and 0.452 to FO-3.

![Composition and nuclear depth by site](figures/S01-composition.png)

**Figure S01.** Patient medians of pairwise total variation, site depth, and dominant-state switches before and after excluding sites with fewer than 100 malignant nuclei. A circle marks at least one switching pair and a cross marks none. AT13 lost its coarse-state switch after the 16-nucleus site was excluded.

**The same-site clone result depended on support and sampling.** AT10 clones 1 and 2 supported seven and five coarse states among 537 and 182 eligible nuclei at FO-1, and four and five states among 731 and 399 nuclei at FO-2. A state needed at least ten nuclei and a 3% fraction. For AT3, the root-clone correlations were +0.603 for OPC–NPC-like and −0.660 for AC–gliosis–hypoxia. The terminal-clone correlations were −0.608 and +0.637. In the latent-time comparison, AT5 clone at5_2 at FO-1 had a median gliosis–hypoxia minus developmental difference of −0.10827, with 102 and 452 nuclei respectively.

**Pathological effect sizes depended on the unit of analysis.** The strict AT15 pseudopalisade contrast used 26 target and 21,522 reference spots across sections, and 26 and 33 within S33. The perinecrotic Hypoxic 1 differences were +1.81 and +29.34 percentage points for pooled spots and equal patient weights. Three of four patients showed positive core effects, with AT10 negative. Direct marker rates used positive-depth spots and summed UMIs. Xenium cell-type contrasts were matched by sampling site and did not register cells to Visium pathology masks.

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

**Organoid positivity and state composition used different denominators.** The 40-section public table contained 52,940 labelled positive cells among 915,398 cells. The 45 state fractions used positive cells within each post-engraftment group. The 16-section molecular comparison was restricted to E25 and used direct transcript counts. Original image segmentation and EGFP classification were outside the independent reanalysis.

**The gliosis match concerns displayed loadings.** Five factors paired one to one across four axes, with the minimum best-fit axis cosine exceeding 0.99999999. A different restart changed the highest-ranked ligand–receptor label for one matched factor from SDC2–PTPRJ to PDGFC–PDGFRB. Author CP weights were unavailable. The report's factor conclusions are limited to the gliosis tensor and do not establish factor recovery for Other or rank selection across all patients.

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
| [S03](figures/S03-at3-roi.png) | Inferred clone and state correlations across 34 shared AT3 regions. |
| [S04](figures/S04-at10-clones.png) | Supported coarse states in concordantly assigned AT10 clone nuclei at FO-1 and FO-2. |
| [S05](figures/S05-pseudotime.png) | Median latent-time differences in 90 patient–clone–site strata containing both states. |
| [S06](figures/S06-pseudopalisade.png) | B's pseudopalisade result and A's independent spot-level recount, with identical target and reference denominators. |
| [S08](figures/S08-sensitivity.png) | Effects of pathology overlap and minimum spot count on both pooling estimates. |
