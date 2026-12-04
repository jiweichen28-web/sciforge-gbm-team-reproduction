# Spatial organization and malignant cell states in glioblastoma

## Main-text Results

Multiregion state heterogeneity, coexistence of multiple malignant states within selected inferred clones, direct molecular hypoxia signatures in tumour tissue, radial state organization in engrafted organoids, and the five-factor gliosis communication tensor were reproduced across independent analyses. Quantitative pathology enrichments and survival contrasts depended strongly on spot-versus-patient weighting, overlap-mask boundaries, patient eligibility, or clinical cohort. Directional cell-state transitions, their recurrence across genetic subclones, and intercellular signalling remain model-based inferences rather than directly verified dynamics.

We tested these claims against A spatiotemporal cancer cell trajectory underlies glioblastoma heterogeneity (Nature 660, 244–254 (2026)), in which Grant de Jong, Fani Memi, Tannia Gracia and colleagues profiled 12 human glioblastomas across multiple regions using transcriptional, epigenomic, genomic, spatial, histopathological, and cerebral organoid assays. The authors proposed that malignant cells progress from developmental-like states toward glial injury responses and hypoxia along a spatially patterned trajectory conserved across genetic subclones. To audit these claims without relying on a single analytical path, three research entities coordinated through a frozen, versioned cell-state dictionary: Entity A led single-nucleus composition, cross-modal integration, and editorial synthesis; Entity B evaluated spatial pathology, weighting sensitivity, and spatial model refitting; and Entity C analysed inferred clones, published latent time, engrafted organoids, intercellular communication, and an independent recomputation of the pseudopalisade hypoxia contrast. [Nature article](https://doi.org/10.1038/s41586-026-11234-8) · [Public data portal](https://www.gbmspace.org/) · [Author code](https://github.com/BayraktarLab/GBM_space_paper) · [Figure index](figure-index.md) · [Collaboration record](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/publication/collaboration/scientist-feedback.md)

### Regional heterogeneity and genetic structure

Malignant cell-state composition shifted substantially across sampled regions within nearly all tumours, even after excluding low-depth sites. Recounting public malignant-nucleus labels across 12 patients showed large site-to-site variation in both coarse and fine state definitions, and dominant coarse states switched across regions in 8 of 12 patients once sites with fewer than 100 malignant nuclei were excluded (Fig. S01). AT13 was the only tumour whose coarse-state switch disappeared after filtering a 16-nucleus site. Cross-platform comparison between paired single-nucleus RNA and Visium profiles similarly favoured same-site over off-site matches in two-thirds of directed within-patient comparisons (109 of 164), with isolated mismatches such as AT13 FO-4 (Fig. S02).

Genetic subclones exhibited clear regional associations and could contain multiple malignant states within the same tissue site, but static coexistence does not demonstrate single-cell state transitions over time. Across 34 matched regions of interest in AT3, the root clone tracked OPC–NPC-like abundance positively and AC–gliosis–hypoxia abundance negatively, a terminal clone showed the reverse pattern, and clone 3 showed little association with either programme (Fig. S03). At AT10, inferred clones 1 and 2 each supported multiple coarse states separately within FO-1 and FO-2 under strict support thresholds, whereas clones 3 and 4 failed to reach two supported states at the same site (Fig. S04). Published latent-time estimates placed gliosis–hypoxia later than developmental-like states in 87 of 90 patient–clone–site strata containing both groups, yet only two of four AT5 strata followed that ordering (Fig. S05). Because spliced and unspliced count matrices were unavailable in the public release, directional trajectory models could not be refit from raw inputs.

### Tissue pathology, cross-modal hypoxia, and AT14 spatial refitting

Hypoxia enrichment across histopathological compartments depended on the tissue region evaluated, the unit of weighting, and overlap-mask boundaries (Fig. 01; Fig. S08). Relative to cellular tumour across four evaluable patients, perinecrotic tissue showed consistent Hypoxic 1 enrichment under both spot-pooled (+1.81 percentage points) and equal-patient (+29.34 percentage points) weighting. In contrast, the necrotic-core estimate flipped sign from −5.56 percentage points under pooled spots to +27.48 percentage points under equal patient weighting. That reversal reflects severe spot-count imbalance across patients rather than negative within-patient effects: three of four patients showed positive core enrichment, but AT15 supplied 87.1% of all necrotic-core spots alongside a modest +3.12-point difference while AT3 and AT4 carried large enrichments across far fewer core spots, allowing patient baseline differences to dominate the pooled average (Appendix Table A5). Strict pseudopalisade comparisons depended on a single eligible patient, AT15, where Hypoxic 1 enrichment held both across sections (+17.41 points) and within section S33 (+14.92 points) after Entities B and C reconciled a floating-point boundary discrepancy in published overlap masks (Fig. S06).

Direct molecular assays corroborated hypoxia elevation independently of spatial deconvolution, while exposing marker- and assay-specific differences. In AT15 pseudopalisades, raw Visium transcript counts showed a sharp increase in VEGFA (+52.40 UMIs per 10,000 total UMIs) relative to cellular tumour, whereas ANXA2 edged slightly lower (Fig. 02). In a separate within-site cell-type comparison using Xenium spatial transcriptomics, HILPDA, BNIP3L, and VEGFA were higher in Hypoxic than in AC-progenitor-like cells in all eight evaluable patients on the 315-plex panel (Fig. 03). Across matched single-nucleus RNA and ATAC metacells, core hypoxia markers including HILPDA, VEGFA, NDRG1, and SLC2A1 increased consistently in both expression and chromatin accessibility across all 12 patients, whereas the separate Gliosis-like AQP4 contrast pointed in opposite directions between RNA and ATAC in five patients (Fig. 04; Appendix Table A7).

Independent spatial refitting across all four AT14 sections improved overall accuracy and Hypoxic 1 spatial ranking over short-trained runs, while leaving abundance underestimation, section-specific Hypoxic 2 rank losses, and downstream NMF convergence limits unresolved (Fig. 11). Relative to the published layer, the exact 300-epoch fit reduced mean absolute error across all eight section–state comparisons versus the 35-epoch fit and improved Hypoxic 1 Spearman rank agreement across all four sections under both the 35-to-300 comparison and the same-reference 40-to-300 contrast. Despite better ordering, Hypoxic 1 mean abundance remained systematically lower than the published layer in every section. Hypoxic 2 revealed a clear counterexample: although mean absolute error fell across all four sections and rank agreement rose in both FO-2 sections, Spearman correlation declined in both FO-4 sections under both training contrasts (Appendix Tables A8–A9). Passing the four-section 300-epoch posterior into fixed-rank 16 NMF improved average restart stability (0.874 vs. 0.532) and mean cosine agreement with published Fig. 2b loadings (0.662 vs. 0.568) relative to the 35-epoch fit, but lowered the weakest factor match (0.312 vs. 0.340) and reached the 20,000-iteration limit in 4 of 10 starts, including the predeclared seed 0 (Appendix Table A10).

![Figure 01](figures/01-hypoxia-pathology.png)

**Fig. 01** | Hypoxic 1 enrichment by pathology compartment and weighting scheme. Hypoxic 1 share relative to cellular tumour under spot-pooled and equal-patient weighting across four evaluable patients, paired with within-250 µm same-section necrotic-core controls. [Data](figures/01-hypoxia-pathology.tsv)

![Figure 02](figures/02-pseudopalisade-umi.png)

**Fig. 02** | Direct Visium marker counts in AT15 pseudopalisades. Pseudopalisade minus cellular tumour counts per 10,000 UMIs across hypoxia-associated markers, with an inset omitting VEGFA (+52.40) to resolve smaller contrasts including ANXA2 (−0.029). [Data](figures/02-pseudopalisade-umi.tsv)

![Figure 03](figures/03-xenium.png)

**Fig. 03** | Same-site Xenium hypoxia contrasts across patients. Within-site marker differences between Hypoxic and AC-progenitor-like cells across eight patients on the 315-plex panel and AT6 on the 460-plex panel, with absent targets labelled. [Data](figures/03-xenium.tsv)

![Figure 04](figures/04-rna-atac.png)

**Fig. 04** | Matched single-nucleus RNA and ATAC contrasts. Patient-level expression and gene-score differences for Hypoxic HILPDA and Gliosis-like AQP4, plotted in each assay's native units across all 12 patients. [Data](figures/04-rna-atac.tsv)

![Figure 11](figures/11-at14.png)

**Fig. 11** | AT14 spatial refitting across four sections. Spearman rank agreement, signed mean bias, and mean absolute error against the published layer for Hypoxic 1 and Hypoxic 2 across the 35-epoch (short reference) and shared-reference 40- and 300-epoch fits. [Data](figures/11-at14.tsv)

### Organoid validation and gliosis-associated communication

Engrafted cerebral organoids independently reproduced the inward–outward spatial partitioning of hypoxic and proliferative malignant states across both published annotations and raw transcripts. Across 40 organoid sections, published Hypoxic labels shifted inward in 38 sections—with only E30 D7-S8-A1 reversing direction—while Proliferative labels shifted outward in all 40 sections (Fig. 07). Direct transcript counts across 16 E25 sections corroborated this radial gradient without relying on cell-type labels, placing raw HILPDA counts inward in 15 of 16 sections and raw OLIG1 counts outward in all 16 (Fig. 08). Recomputing post-engraftment state fractions among labelled positive cells reproduced all 45 published group–state proportions (Fig. 09).

Independent tensor decomposition recovered the published gliosis-associated communication structure, whereas signalling activity remains inferred and clinical survival associations did not generalize across cohorts. Independent rank selection on the gliosis communication tensor returned five factors that matched the authors' displayed Extended Data Fig. 10 loadings one-to-one across donor, ligand–receptor, sender, and receiver axes (Fig. 05). Direct donor-level counts confirmed SPP1 expression in the two tumour-associated macrophage populations and CD44 expression in Gliosis-like cells in all seven donors (Fig. 06), supporting expression of both partners without directly proving active intercellular signalling. In survival comparisons between NPC–OPC-like 1 and Gliosis–hypoxia modules, a nominal separation in TCGA (P = 0.040, 71 patients per group) did not reproduce in the Wang CPTAC cohort using either published endpoints (P = 0.493, 24 per group) or GDC endpoints (P = 0.518; Fig. S07).

![Figure 07](figures/07-organoid-labels.png)

**Fig. 07** | Radial distribution of published cell-state labels in engrafted organoids. Section-level mean inward-rank contrasts for Hypoxic and Proliferative cells relative to other annotated cells across 40 sections (hull ratio 0.05; ≥10 cells per group). [Data](figures/07-organoid-labels.tsv)

![Figure 08](figures/08-organoid-counts.png)

**Fig. 08** | Direct radial transcript counts in E25 organoids. Percentage of labelled engrafted cells with raw HILPDA or OLIG1 UMIs across five radial bins (pooled across eight sections per time point) alongside section-level median per-organoid Spearman correlations across 16 sections. [Data](figures/08-organoid-counts.tsv)

![Figure 09](figures/09-organoid-proportions.png)

**Fig. 09** | Post-engraftment organoid state proportions. Recomputed versus published state fractions among labelled positive cells across 45 post-engraftment group–state pairs; Day 0 baselines are listed in fig5d-day0.tsv. [Data](figures/09-organoid-proportions.tsv)

![Figure 05](figures/05-gliosis-tensor.png)

**Fig. 05** | Independent rank-5 gliosis tensor recovery. One-to-one correspondence between independently fitted factors and published Extended Data Fig. 10 loadings across seven donors, 687 ligand–receptor pairs, four sender states, and three receiver states. [Data](figures/05-gliosis-tensor.tsv)

![Figure 06](figures/06-spp1-cd44.png)

**Fig. 06** | Observed donor expression of SPP1 and CD44. Summed UMIs and positive-cell fractions for SPP1 in two TAM populations and CD44 in Gliosis-like cells across seven donors. [Data](figures/06-spp1-cd44.tsv)

### Synthesis of reproducible evidence

Separating measurement layers clarifies which elements of the glioblastoma trajectory framework rest on direct observation and which remain computational inference (Fig. 10). Spatial heterogeneity, multi-assay hypoxia signatures in tumours and organoids, selective intra-clonal state coexistence, and recovery of the gliosis tensor factors hold under independent recomputation, whereas directional state transitions, subclonal recurrence, and intercellular signalling remain inferred within the limits of public data.

![Figure 10](figures/10-evidence.png)

**Fig. 10** | Claim-level evidence synthesis across measurement layers. Alignment of major claims from the Nature study with raw-input recomputation, author-output verification, data availability limits, and contributing research entities (A, B, and C). [Data](figures/10-evidence.tsv)

## Appendix: Collaboration workflow, analytical audit, and supplementary results

### Collaboration architecture and documented handoffs

Entity A translated scientist directives on scope, stopping rules, analytical definitions, and editorial standards into versioned task briefs, frozen input digests, and a shared cell-state dictionary distributed identically to Entities B and C ([../handoff/A-kickoff.md](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/handoff/A-kickoff.md), [../handoff/state-dictionary-v1.tsv](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/handoff/state-dictionary-v1.tsv), [collaboration/initial-transfers.tsv](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/publication/collaboration/initial-transfers.tsv)). Entity B verified Visium portal columns against this dictionary—explicitly distinguishing Hypoxic 1 and Hypoxic 2 cell states from similarly named tissue niches—while Entity C aligned malignant states and denominators across its clonal, organoid, and communication workflows.

Before exchanging any effect sizes, all three entities froze code, parameters, input summaries, and outputs in separate workspaces. Entity B issued the spot-level pathology recomputation specification ([../handoff/B-pathology-spec-v1.md](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/handoff/B-pathology-spec-v1.md))—defining spot keys, coverage thresholds, eligibility rules, and denominators—so Entity C could independently recompute the pseudopalisade hypoxia contrast at spot, section, and patient levels ([../roles/B/peer_review/互审报告.md](../roles/B/peer_review/互审报告.md), [../roles/C/review/对账.md](../roles/C/review/对账.md)). In parallel, Entity C transferred its nucleus-to-clone linkage audit to Entity A, which independently rebuilt the linkage and audited full nucleus keys ([../roles/A/review/conclusion.zh.md](../roles/A/review/conclusion.zh.md)).

For manuscript and figure delivery, Entity A decomposed the scientist's reporting standards—plain-English text, concise legends, and standalone single-topic figures—into explicit task assignments ([../editorial/round-02/task-B.md](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/editorial/round-02/task-B.md), [../editorial/round-02/task-C.md](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/editorial/round-02/task-C.md), [collaboration/B-figure-assignment.md](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/publication/collaboration/B-figure-assignment.md), [collaboration/C-figure-assignment.md](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/publication/collaboration/C-figure-assignment.md), [collaboration/figure-plan.tsv](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/publication/collaboration/figure-plan.tsv)). Entity B delivered spatial pathology, weighting sensitivity, and AT14 refitting results plus seven standalone figures (formal commit 0053053); Entity C delivered clonal, latent-time, organoid, gliosis tensor, survival, and independent pseudopalisade results plus seven standalone figures (formal commit e2e06e8); and Entity A produced the remaining five figures, verified numerical and formatting receipts against SHA-256 checksums ([collaboration/transfers.tsv](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/publication/collaboration/transfers.tsv), [collaboration/final-receipts.tsv](https://github.com/jiweichen28-web/sciforge-gbm-team-reproduction/blob/main/publication/collaboration/final-receipts.tsv)), and integrated the joint report. During review, Entity A split RNA and ATAC onto native-unit axes (Fig. 04), added explicit evidence tiers (Fig. 10), and requested raw-UMI radial binning and section-level directions for organoids (Fig. 08).

Cross-recomputation directly narrowed the report's pathology wording. Under the scientist's directive to separate pathology regions, weighting schemes, and single-patient influence, Entities B and C independently computed the ≥0.90 exclusive-overlap pseudopalisade contrast from the same spot-level inputs. Entity B's initial mask discarded coverages outside [0, 1], yielding +17.94 percentage points across AT15 sections and disqualifying section S33 (4 control spots against a 5-spot minimum). Entity C retained finite values when applying the ≥0.90 cutoff, yielding +17.41 points across AT15 and +14.92 points within S33 (33 control spots). Joint reconciliation traced the discrepancy to a small number of published overlap coverages slightly exceeding 1 owing to floating-point precision. Clipping within 10^{-12} of [0, 1] reproduced Entity C's spot counts and effect sizes exactly while confirming that no other patient met eligibility criteria. Entity A preserved the original, harmonized, and diagnostic counts in Fig. S06 and restricted the main-text pseudopalisade claim to a single eligible patient.

### Evidence provenance and analytical scope

Each major conclusion is categorized by whether it rests on raw-input recomputation and direct molecular counts, verification of author-published labels or model outputs, or remains limited by unavailable source data (Table A1). Independent factor recovery in this report covers the gliosis communication tensor and fixed-rank spatial NMF across four sections of AT14.

**Table A1** | Evidence provenance and traceability by major claim.

| Claim area | Raw-input recomputation or direct counts | Author-published output verification | Unavailable source data or inference boundary | Traceable figures and tables |
| --- | --- | --- | --- | --- |
| Multiregion state heterogeneity and RNA–Visium alignment | Recounted 1,025,329 public nuclei (657,275 malignant) with depth sensitivity; recomputed 164 RNA–Visium JS distances | Relied on published malignant-nucleus and spatial state labels | None for composition summary | Fig. S01, Fig. S02, Table A2 |
| Intra-clonal state coexistence and spatial clone structure | Recomputed AT3 ROI correlations and AT10 same-site state support with independent nucleus–clone linkage audit | Relied on author-inferred clone assignments and probabilities (>0.90) | Static coexistence does not prove single-cell transitions over time | Fig. S03, Fig. S04, Table A3 |
| Developmental-to-hypoxia trajectory direction | Stratified check across 90 patient–clone–site strata | Checked author-published latent-time estimates | Spliced and unspliced counts unavailable; trajectory model not independently refit | Fig. S05, Table A4 |
| Histopathological hypoxia enrichment | Independent B–C spot-level recomputation, leave-one-out, and threshold sensitivity | Used published six-state spatial abundance and pathology overlap masks | Strict pseudopalisade contrast supported by one patient (AT15); core sign depends on weighting | Fig. 01, Fig. S06, Fig. S08, Tables A5–A6 |
| Direct tissue hypoxia molecular signatures | Direct Visium UMI rates (AT15), Xenium within-site contrasts (8 patients), paired RNA/ATAC metacells (12 patients) | Cell-type and metacell annotations from public release | Xenium matched by site rather than registered to Visium pathology masks | Fig. 02, Fig. 03, Fig. 04, Table A7 |
| AT14 spatial refitting and fixed-rank NMF | Independent 35-, 40-, and exact 300-epoch refits across 13,387 spots; rank-16 NMF across 10 restarts | Benchmarked against published spatial layer and Fig. 2b loadings | Persistent Hypoxic 1 negative bias, FO-4 Hypoxic 2 rank drop, 4/10 NMF starts at iteration limit | Fig. 11, Tables A8–A10 |
| Organoid radial organization and state composition | Direct raw HILPDA and OLIG1 transcript counts across 16 E25 sections; recomputed 45 post-engraftment fractions | Radial rank tests on 40 sections of published cell labels | Original image segmentation and EGFP classification outside independent reanalysis | Fig. 07, Fig. 08, Fig. 09, [fig5d-day0.tsv](fig5d-day0.tsv) |
| Gliosis communication tensor and SPP1–CD44 expression | Independent rank-5 tensor decomposition; direct donor-level UMI and positive-cell checks (7 donors) | Matched four-axis factor loadings against Extended Data Fig. 10 | Author CP weights unavailable; restart swapped top L–R label on one factor; signalling remains inferred | Fig. 05, Fig. 06 |
| Clinical survival association | Separate Kaplan–Meier and log-rank tests in TCGA-CDR and Wang CPTAC (published and GDC endpoints) | Used published module assignments and cohort endpoints | Inclusion rules for the paper's combined survival cohort unavailable | Fig. S07, Table A11 |

### Detailed results and sensitivity analyses

#### Regional composition, site depth, and RNA–Visium alignment

The regional recount covered 1,025,329 nuclei across 155 libraries and 57 tumour sites, including 657,275 malignant nuclei. Coarse and fine state compositions used site-level malignant nuclei as denominator. Pairwise total variation between two sites was computed as half the sum of absolute state-fraction differences, summarized first as a median per patient and then as a median across the 12 patients (Table A2). Cross-platform RNA–Visium Jensen–Shannon distances were computed across 49 matched sites using the states shared by each comparison; AT13 FO-4 RNA had a distance of 0.753 to its own Visium site versus 0.452 to FO-3.

**Table A2** | Regional state composition and cross-platform alignment.

| Regional metric | Denominator | Estimate |
| --- | --- | --- |
| Coarse median total variation | 12 patient-specific medians across 166 site pairs | 32.78 pp |
| Fine median total variation | 12 patient-specific medians across 166 site pairs | 42.61 pp |
| Coarse dominant-state switch (all sites) | Patients with eligible site pairs | 9/12 |
| Coarse dominant-state switch (≥100 malignant nuclei/site) | 12 patients, 161 site pairs | 8/12 |
| Directed RNA–Visium contrasts favouring same site | 164 directed contrasts across 49 matched sites | 109/164 |

![Figure S01](figures/S01-composition.png)

**Fig. S01** | Within-patient state heterogeneity and site-depth filtering. Patient medians of pairwise total variation, site nuclear depth, and coarse dominant-state switches before and after excluding sites with fewer than 100 malignant nuclei (circles mark switching patients; crosses mark none). [Data](figures/S01-composition.tsv)

![Figure S02](figures/S02-rna-visium.png)

**Fig. S02** | Same-site versus off-site RNA–Visium alignment. Directed within-patient Jensen–Shannon distances comparing matched-site and off-site RNA–Visium pairs across 49 sites. [Data](figures/S02-rna-visium.tsv)

#### Clonal associations, same-site coexistence, and latent-time exceptions

Across 34 matched AT3 regions of interest, Spearman correlations with OPC–NPC-like and AC–gliosis–hypoxia abundance were +0.603 and −0.660 for the root clone, −0.608 and +0.637 for the terminal clone, and near zero for clone 3 (Fig. S03). At AT10, same-site coexistence was evaluated among concordantly assigned malignant nuclei with clone probability >0.90, requiring at least 10 nuclei and a 3% fraction to declare a state supported (Table A3; Fig. S04). Published latent time placed gliosis–hypoxia later than developmental-like states in 87 of 90 strata; all three reversals occurred in AT5 and AT15 (Table A4; Fig. S05).

**Table A3** | Same-site coarse-state support within inferred AT10 clones.

| Patient and site | Inferred clone | Eligible nuclei | Supported coarse states |
| --- | --- | --- | --- |
| AT10 FO-1 | 1 | 537 | 7 |
| AT10 FO-1 | 2 | 182 | 5 |
| AT10 FO-2 | 1 | 731 | 4 |
| AT10 FO-2 | 2 | 399 | 5 |

**Table A4** | Patient–clone–site strata reversing the published latent-time order.

| Patient, clone, and site | Developmental nuclei | Gliosis–hypoxia nuclei | Median latent-time difference (gliosis–hypoxia minus developmental) |
| --- | --- | --- | --- |
| AT5 at5_2 FO-1 | 452 | 102 | −0.10827 |
| AT5 at5_2 FO-4 | 12 | 3 | −0.02186 |
| AT15 at15_3 FO-D2 | 12 | 13 | −0.02308 |

![Figure S03](figures/S03-at3-roi.png)

**Fig. S03** | Regional associations between inferred clones and cell states in AT3. Spearman correlations between inferred clone fractions and malignant-state abundance across 34 matched AT3 regions of interest. [Data](figures/S03-at3-roi.tsv)

![Figure S04](figures/S04-at10-clones.png)

**Fig. S04** | Same-site malignant-state coexistence across AT10 clones. State support across four AT10 sites among concordantly assigned malignant nuclei (clone probability >0.90; support ≥10 nuclei and ≥3% fraction). [Data](figures/S04-at10-clones.tsv)

![Figure S05](figures/S05-pseudotime.png)

**Fig. S05** | Published latent-time differences across 90 patient–clone–site strata. Median gliosis–hypoxia minus developmental latent time across all evaluable strata, labelling nuclear denominators for the three reversal strata. [Data](figures/S05-pseudotime.tsv)

#### Pathology weighting, leave-one-patient-out, threshold sensitivity, and B–C reconciliation

Across the four evaluable patients, the necrotic-core comparison encompassed 10,515 core spots and 60,738 cellular-tumour reference spots. Leave-one-patient-out recalculations confirm that the necrotic-core pooled estimate remains negative even when the sole negative patient (AT10, −0.59 percentage points) is omitted (−9.57 percentage points pooled vs. +36.83 percentage points equal-patient), whereas perinecrotic enrichment stays positive under every omission and both weighting schemes (Table A5; Fig. S08). Direct Visium marker contrasts used positive-depth spots and summed UMIs; Xenium comparisons were matched by sampling site without registering cells to Visium pathology masks.

**Table A5** | Leave-one-patient-out pathology contrasts for Hypoxic 1 relative to cellular tumour.

| Region | Patient omitted | Region / reference spots for omitted patient | Omitted patient contrast (pp) | Pooled contrast after omission (pp) | Equal-patient contrast after omission (pp) |
| --- | --- | --- | --- | --- | --- |
| Necrosis | AT10 | 1,173 / 18,767 | −0.59 | −9.57 | +36.83 |
| Necrosis | AT15 | 9,160 / 21,522 | +3.12 | −4.69 | +35.60 |
| Necrosis | AT3 | 111 / 7,686 | +59.88 | −3.19 | +16.68 |
| Necrosis | AT4 | 71 / 12,763 | +47.50 | −1.28 | +20.80 |
| Perinecrotic | AT10 | 638 / 18,767 | +3.30 | +0.71 | +38.02 |
| Perinecrotic | AT15 | 1,392 / 21,522 | +4.91 | +7.25 | +37.48 |
| Perinecrotic | AT3 | 92 / 7,686 | +61.65 | +1.57 | +18.57 |
| Perinecrotic | AT4 | 113 / 12,763 | +47.51 | +3.18 | +23.28 |

For strict pseudopalisade eligibility (exclusive overlap ≥0.90, ≥20 valid spots per arm per patient, and ≥5 per arm per section for within-section tests), removing AT15 left no eligible patient. Table A6 records the pre- and post-harmonization arm sums, spot counts, and differences behind Fig. S06; spot-level audit keys are preserved in [appendix-bc-patients.tsv](appendix-bc-patients.tsv), [appendix-bc-sections.tsv](appendix-bc-sections.tsv), and [appendix-bc-spot-keys.tsv.gz](appendix-bc-spot-keys.tsv.gz).

**Table A6** | Independent Entity B and Entity C AT15 pseudopalisade reconciliation.

| Scope | Overlap mask | Pseudopalisade sum / spots | Cellular tumour sum / spots | Difference (pp) |
| --- | --- | --- | --- | --- |
| All AT15 sections | B strict [0, 1] | 5.36509 / 26 | 388.81103 / 14,435 | +17.94 |
| All AT15 sections | C finite and harmonized (10^{-12} tolerance) | 5.36509 / 26 | 694.07719 / 21,522 | +17.41 |
| AT15 S33 | B strict [0, 1] | 5.36509 / 26 | 0.09470 / 4 | Ineligible |
| AT15 S33 | C finite and harmonized (10^{-12} tolerance) | 5.36509 / 26 | 1.88585 / 33 | +14.92 |

![Figure S06](figures/S06-pseudopalisade.png)

**Fig. S06** | Independent Entity B and Entity C pseudopalisade reconciliation. AT15 Hypoxic 1 enrichment at ≥0.90 exclusive overlap across sections and within S33, comparing B's original [0, 1] mask, C's independent run, and the harmonized 10^{-12} boundary tolerance. [Data](figures/S06-pseudopalisade.tsv)

![Figure S08](figures/S08-sensitivity.png)

**Fig. S08** | Pathology overlap-threshold and minimum-spot sensitivity. Effect of varying overlap cutoffs and minimum spot counts on spot-pooled and equal-patient Hypoxic 1 contrasts. [Data](figures/S08-sensitivity.tsv)

#### Paired RNA and ATAC marker concordance

Table A7 counts patients showing a strictly positive Hypoxic contrast against all other malignant states in both RNA expression and ATAC gene scores across paired metacells (full patient-level denominators in [tables/hypoxic-paired-effects.tsv](tables/hypoxic-paired-effects.tsv)). Figure 04 additionally plots AQP4 in Gliosis-like cells as a separate state contrast.

**Table A7** | Cross-modality Hypoxic marker concordance across 12 patients.

| Marker | Patients positive in both RNA and ATAC |
| --- | --- |
| HILPDA | 12/12 |
| VEGFA | 12/12 |
| NDRG1 | 12/12 |
| SLC2A1 | 12/12 |
| BNIP3L | 11/12 |
| ANXA2 | 10/12 |
| SERPINE1 | 6/12 |

#### AT14 spatial refitting and fixed-rank NMF diagnostics

The AT14 spatial refit preserved all four section keys (FO-2_1, FO-2_2, FO-4_1, FO-4_2; 13,387 aligned spots) and 89 states. The 35-epoch spatial fit used a 3-epoch reference signature, whereas the 40-epoch and exact 300-epoch fits shared the formal 400-epoch reference (seed 0, 32 draws); a 310-epoch checkpoint from an earlier trajectory served as supplemental check. Bias is fitted mean minus published mean, and MAE is mean absolute difference across aligned spots (Tables A8–A9).

**Table A8** | AT14 comparison between 35-epoch (short reference) and exact 300-epoch fits.

| Section | State | Spots | Spearman (35 → 300) | Mean bias (35 → 300) | MAE (35 → 300) |
| --- | --- | --- | --- | --- | --- |
| FO-2_1 | Hypoxic 1 | 3,534 | 0.321 → 0.602 | −2.603 → −2.549 | 2.713 → 2.656 |
| FO-2_1 | Hypoxic 2 | 3,534 | 0.606 → 0.682 | +0.108 → +0.078 | 0.235 → 0.183 |
| FO-2_2 | Hypoxic 1 | 3,192 | 0.720 → 0.875 | −5.043 → −4.993 | 5.128 → 5.034 |
| FO-2_2 | Hypoxic 2 | 3,192 | 0.859 → 0.925 | −0.031 → −0.074 | 0.238 → 0.191 |
| FO-4_1 | Hypoxic 1 | 2,746 | 0.655 → 0.788 | −0.124 → −0.183 | 0.464 → 0.399 |
| FO-4_1 | Hypoxic 2 | 2,746 | 0.580 → 0.418 | +0.226 → +0.132 | 0.227 → 0.132 |
| FO-4_2 | Hypoxic 1 | 3,915 | 0.443 → 0.768 | −0.320 → −0.398 | 0.599 → 0.543 |
| FO-4_2 | Hypoxic 2 | 3,915 | 0.414 → 0.324 | +0.217 → +0.116 | 0.217 → 0.117 |

**Table A9** | AT14 same-reference comparison between 40-epoch and exact 300-epoch fits.

| Section | Spots | Hypoxic 1 Spearman (40 → 300) | Hypoxic 1 bias at 300 | Hypoxic 2 Spearman (40 → 300) | Hypoxic 2 MAE (40 → 300) |
| --- | --- | --- | --- | --- | --- |
| FO-2_1 | 3,534 | 0.337 → 0.602 | −2.549 | 0.608 → 0.682 | 0.232 → 0.183 |
| FO-2_2 | 3,192 | 0.733 → 0.875 | −4.993 | 0.859 → 0.925 | 0.237 → 0.191 |
| FO-4_1 | 2,746 | 0.669 → 0.788 | −0.183 | 0.517 → 0.418 | 0.222 → 0.132 |
| FO-4_2 | 3,915 | 0.464 → 0.768 | −0.398 | 0.348 → 0.324 | 0.211 → 0.117 |

Fixed-rank spatial NMF evaluated each input layer at rank 16 across ten prescribed starts with a 20,000-iteration limit. Restart stability is the mean symmetric best-loading correlation across 45 restart pairs; author agreement uses predeclared seed 0 with one-to-one factor matching across 37 shared Fig. 2b states (Table A10). Because exact-300 seed 0 reached the 20,000-iteration ceiling, its loading correspondence is conditional on that iteration budget. Supporting tables and scripts are stored in [tables/at14-rank16-summary.tsv](tables/at14-rank16-summary.tsv), [tables/at14-joint-300-fit-diagnostics.tsv](tables/at14-joint-300-fit-diagnostics.tsv), [tables/at14-loading-match.tsv](tables/at14-loading-match.tsv), and [tables/at14-compare-4ef36fa.py](tables/at14-compare-4ef36fa.py).

**Table A10** | AT14 fixed-rank 16 spatial NMF stability and author loading agreement.

| Input layer | Restart correlation | Mean author cosine | Minimum author cosine | Starts at 20,000-iteration limit |
| --- | --- | --- | --- | --- |
| Published abundance | 0.974 | 0.932 | 0.585 | 0/10 |
| 35-epoch posterior | 0.532 | 0.568 | 0.340 | 0/10 |
| Exact 300-epoch posterior | 0.874 | 0.662 | 0.312 | 4/10 |

#### Organoid denominators, gliosis tensor sensitivity, and cohort survival

The 40-section public organoid table contained 52,940 labelled positive cells among 915,398 total cells; post-engraftment state fractions used positive cells per group as denominator, while the 16-section molecular analysis was restricted to E25 raw transcript counts. Original image segmentation and EGFP classification were outside the independent reanalysis.

In the gliosis tensor recovery, all five factors paired one-to-one across the four displayed axes with minimum best-fit axis cosine exceeding 0.99999999. An alternative random restart shifted the top-ranked ligand–receptor label on one matched factor from SDC2–PTPRJ to PDGFC–PDGFRB, and author CP weights were unavailable.

Survival contrasts were evaluated separately in TCGA-CDR (71 patients per group; log-rank P = 0.040) and Wang CPTAC (24 per group; published endpoints P = 0.493, GDC endpoints P = 0.518; Table A11; Fig. S07). Exact inclusion criteria for the original paper's joint survival cohort were unavailable. Full per-figure provenance keys are listed in [figure-sources.tsv](figure-sources.tsv).

**Table A11** | Numbers at risk in TCGA-CDR and Wang CPTAC survival comparisons.

| Cohort | State module | Day 0 | Day 250 | Day 500 | Day 750 | Day 1,000 |
| --- | --- | --- | --- | --- | --- | --- |
| TCGA-CDR | NPC–OPC-like 1 | 71 | 50 | 23 | 13 | 8 |
| TCGA-CDR | Gliosis–hypoxia | 71 | 36 | 15 | 9 | 5 |
| Wang published | NPC–OPC-like 1 | 24 | 19 | 12 | 6 | 1 |
| Wang published | Gliosis–hypoxia | 24 | 19 | 11 | 6 | 2 |

![Figure S07](figures/S07-survival.png)

**Fig. S07** | Cohort-specific survival by malignant-state module. Kaplan–Meier curves and log-rank tests comparing NPC–OPC-like 1 and Gliosis–hypoxia groups in TCGA-CDR and Wang CPTAC. [Data](figures/S07-survival.tsv)

## Case value

Large multi-omic atlas papers combine dozens of assays, denominators, and model layers where subtle analytical choices rarely produce software errors—they simply shift an effect size or flip a sign. Freezing a shared cell-state dictionary before independent execution kept three parallel analyses speaking the same biological language while preventing silent label drift between single-nucleus, spatial, and organoid datasets.

Splitting overlapping questions across independent workspaces also caught pitfalls that a single pipeline can easily overlook. Independent recomputation exposed how floating-point coverage values just above 1 altered section eligibility in AT15, why uneven spot counts reversed the pooled necrotic-core contrast despite positive patient-level effects, and where exact spatial refitting improved ordering without removing abundance bias or convergence limits. Pairing shared definitions with independent cross-checking separates reproducible spatial biology from model- or cohort-dependent inferences in a way that any reader can trace directly to source figures and tables.
