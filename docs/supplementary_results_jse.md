# Supplementary Results

**Manuscript:** When does a computational interaction channel measure? A six-cell audit of label, channel-family, and implementation effects on the Aux/IAA–ARF system

All analyses below are **exploratory** (added in response to review; not pre-registered detection criteria — see §2.4 of the main text). Each is reported with its nominal and, where applicable, structure-respecting permutation p. Generator scripts and outputs are listed in the main text's Data availability section.

## S1 Window-width sensitivity (Y2H label)

*Window-width sensitivity*: the C40 window (C-terminal 40%) is the sequence channel's one key hyper-parameter. Re-computing the score on a stratified 290-pair subset (all non-hub pairs plus ≤5 pairs per remaining Aux/IAA block) for C-terminal windows of 30%, 40%, and 50% yields δ = 0.16, 0.20, and 0.22 respectively (one-sided nominal p = 0.033, 0.013, 0.005; **IAA-block-permutation p = 0.034, 0.014, 0.008**; 58 double-YES vs 169 double-NO pairs) — the direction is stable across windows, the effect rises mildly as the window widens, and all three windows survive the same structure-respecting null used for the main test, so the association is not an artefact of the 40% choice. The subset's absolute δ values are not comparable to the full-matrix 0.31 because of its stratified composition; the within-subset window comparison is the informative one, and the subset-selection rule (≤5 pairs per block) is itself a degree of freedom that the block-permutation p values do not remove.

## S2 Alignment-depth confound and depth-stratified heterogeneity (Y2H label)

*Alignment-depth confound*: the per-pair alignments are shallow and heterogeneous (32–108 shared species). Shared-species count correlates negatively with the C40 score (Spearman ρ = −0.52) and is systematically lower for double-YES pairs (median 61 vs 66, Mann-Whitney p = 0.005), so part of the raw score difference could in principle be a depth artefact — shallow alignments giving inflated top-k scores. Three checks bound this. Rank-residualising the score on shared-species count leaves the association nearly unchanged (δ = 0.29 versus 0.31 raw; IAA-block-permutation p = 10⁻⁴). The association is not driven by data-source batch: the two Y2H studies that contribute reads give independent positive effects when used alone as labels over the full pair set (Vernoux-only δ = 0.22, p = 2×10⁻⁵; new-assay-only δ = 0.27, p = 5×10⁻⁸). But stratifying by depth reveals strong heterogeneity: the effect is concentrated in the mid-depth stratum (60 < n ≤ 78: δ = 0.79, nominal p = 10⁻¹², **IAA-block-permutation p < 10⁻⁴** — the mid-stratum signal survives the structural null and is not a nominal-p artefact) and absent in both the shallow (n ≤ 60: δ = 0.12, block-permutation p = 0.11) and deep (n > 78: δ = −0.09, p = 0.75) strata, which are indistinguishable from zero. Decomposing the heterogeneity: the mid stratum spans 18 ARFs and 15 Aux/IAAs, so it is not a handful of proteins; leave-one-protein-out over the full matrix never drops δ below 0.27 (IAA-out range 0.29–0.34; ARF-out 0.27–0.33), and within the mid stratum removing any single Aux/IAA leaves δ between 0.77 and 0.83 — the headline is not driven by any single protein, and the mid-stratum effect is not a within-stratum composition artefact. The cost of the heterogeneity is in effect size rather than existence: excluding the mid stratum halves the association (δ = 0.14, p = 0.026 — still positive and significant, but the headline δ = 0.31 should be read as an average over depth regimes in which the effect ranges from absent to strong). The depth dependence is therefore not a simple monotonic confound, and we do not have a mechanism for why the mid-depth regime separates best (plausibly a trade-off between alignment stability and top-k resolution, but this is speculation). Two further honesty notes on this analysis. First, the cut points (60/78) are data-driven terciles, not pre-registered boundaries — the strata are exploratory description, and a post hoc subgroup analysis of this kind carries the usual inflated-discovery risk. Second, the within-group structure of the pool-size effect is non-monotonic in a way that matters: shared-species count correlates negatively with score inside both groups (double-YES: ρ = −0.66; double-NO: ρ = −0.41) but *positively* inside the mid stratum (ρ = +0.29), so the rank-residualisation above removes only the monotonic component; the non-monotonic component is exactly what the strata display, and disentangling pool-size effects from label effects within it would require a design (matched-depth pairs) this workspace does not have. Combined with the top-k dependence reported below, the picture is that this channel's Y2H association is real but *conditional on its aggregation and depth regime* — which is itself an implementation-level property of the channel (Hopf et al. 2014), and a reason to state alignment depth alongside any validation claim for coevolution channels.

## S3 Top-k truncation sensitivity (Y2H label)

*Top-k truncation sensitivity*: the frozen top-20 aggregation (mean of the 20 highest APC-corrected column-pair scores) was itself pre-registered (the frozen criteria specify "top-20 APC mean"), so it is not a post hoc aggregation — but it is a consequential one. On the same 290-pair subset, top-5, top-10, top-20, and top-50 aggregations all yield consistent detections (δ = 0.18, 0.18, 0.20, 0.22; one-sided p = 0.018, 0.021, 0.013, 0.006), whereas the full-window mean shows no association and a reversed sign (δ = −0.08, p = 0.82). The sequence-channel signal is therefore *concentrated in the top-scoring column pairs* and depends on top-k selection — consistent with sparse interface-constrained coevolution (a few coupled residue pairs carrying the signal) but also a selection-dependent aggregation that an extreme-value artefact could in principle mimic. This has a direct consequence for how the Y2H cell should be cited: "the C40 channel detects on Y2H" is true **for the top-k family of aggregations and false for the full-window mean** — the detection is a property of channel-plus-aggregation, not of the alignment data alone, and any validation claim for this channel must name its truncation strategy.

## S4 Window-width sensitivity on the SFLC label

The same three C-terminal windows were scored against the SFLC label on the non-hub 60-pair subset: C30 ρ = 0.28 (nominal p = 0.028), C40 ρ = 0.31 (nominal p = 0.015; the pre-registered window), C50 ρ = 0.17 (nominal p = 0.20). The direction of window dependence is label-specific — on Y2H the effect rises monotonically as the window widens (S1), whereas on SFLC it is largest at the pre-registered 40% and absent at 50%. Under the 12-row permutation null none of the SFLC windows is significant (C40 row-permutation p = 0.20, main text Table 1). The sequence channel's association with interaction labels is therefore conditional on window choice in a label-dependent manner.

## S5 Discordant-pair treatment and effect-size sensitivity (Y2H label)

Excluding the 119 discordant pairs raises the point estimate: with discordant pairs merged into double-NO the estimate is Cliff's δ = 0.26; merged into double-YES, δ = 0.25; unmerged, δ = 0.31 — an inflation of about 0.05 attributable to the exclusion rule. The direction and qualitative conclusion are unchanged under either merging; the effect size should be read as spanning roughly 0.25–0.31 depending on the treatment of discordant calls. The discordant pairs' C40 scores sit on the YES side of the distribution (median 0.268, versus 0.273 for double-YES and 0.255 for double-NO; 21% fall between the two concordant medians; Kruskal-Wallis p = 5×10⁻⁷), which admits two readings — genuine borderline interacters, or assay false negatives — that we do not adjudicate. None of the discordant-pair analyses survives IAA-block permutation (Kruskal-Wallis p = 0.27; merge sensitivities p = 0.43 and 0.15; ordinal trend p = 0.20): discordant calls concentrate in a few Aux/IAA blocks (up to 42% of a block), so any test including them has low power under the structural null. These results are descriptive observations about point estimates, not statistical certifications.

## S6 Data-source provenance (Y2H label)

The Y2H reads come from two independent studies. Using each study's reads alone as labels over the full pair set gives independent positive effects of similar size (Vernoux-only δ = 0.22, p = 2×10⁻⁵; new-assay-only δ = 0.27, p = 5×10⁻⁸), so the association is not an artefact of study provenance. Because concordant-only labelling requires both studies to agree, a systematic between-study batch effect would produce discordance (landing in the excluded set) rather than inflate the concordant contrast — the concordant-only design is itself an embedded batch control.

## S7 Label-structure audit of the Y2H label

ARF identity alone predicts the Y2H label for 96.5% of the 431 concordant pairs; Aux/IAA identity alone for 71.2%. By ARF label class (double-YES / double-NO pairs) and median C40 score:

| ARF class | ARFs (n YY / n NN; median C40) |
|---|---|
| All-YES (6) | ARF4 (4/0; 0.265); ARF5 (26/0; 0.270); ARF6 (23/0; 0.292); ARF7 (20/0; 0.285); ARF8 (22/0; 0.266); ARF19 (23/0; 0.281) |
| All-NO (6) | ARF1 (0/24; 0.256); ARF3 (0/28; 0.240); ARF11 (0/29; 0.263); ARF12 (0/27; 0.258); ARF13 (0/28; 0.257); ARF17 (0/17; 0.225) |
| Mixed (7) | ARF2 (1/24; 0.251); ARF9 (2/12; 0.252); ARF10 (3/23; 0.265); ARF16 (3/24; 0.244); ARF18 (3/19; 0.259); ARF20 (1/23; 0.259); ARF22 (2/20; 0.258) |

Protein-level test: all-YES vs all-NO ARF medians 0.2757 vs 0.2565 (n = 6 vs 6; Mann-Whitney p = 2.2×10⁻³, a complete separation). Between-protein illustration (not a variance decomposition — it removes all within-ARF variation): replacing each pair's score by its ARF's median gives Cliff's δ = 0.90 (pair-level δ = 0.31). Within-protein component: the seven mixed ARFs contain 15 double-YES and 145 double-NO pairs (medians 0.2625 vs 0.2576; p = 0.35 one-sided, 0.71 two-sided; δ = 0.06); in these ARFs, 10 of the 15 double-YES pairs score above their own ARF's double-NO median. Extending to all 13 ARFs that have double-NO pairs (15 vs 298) gives p = 0.41. Aux/IAA side: no Aux/IAA is all-YES, one (IAA6) is all-NO, and the double-YES fraction across Aux/IAAs ranges from 0.00 to 0.73.

## S8 Unrelated-partner control (sequence channel)

Each of the 19 ARFs was scored, with the unchanged C40 top-20 pipeline, against six proteins from families that do not interact with ARF (SEP3 and AG, MADS-box; PHB, HD-ZIP III; KAN, KANADI; LFY; PIN1): 114 protein pairs, all computable. With unrelated partners, the ARF-class difference persists (all-YES vs all-NO ARF medians 0.3011 vs 0.2621; n = 6 vs 6; p = 4.3×10⁻³). Across the 19 ARFs, the unrelated-partner median and the Aux/IAA-partner median are strongly correlated (Spearman ρ = 0.863, p = 2.0×10⁻⁶). True partners score lower than unrelated proteins: Aux/IAA-partner minus unrelated-partner medians are −0.029 for all-YES ARFs, −0.005 for all-NO ARFs and −0.013 for mixed ARFs (paired Wilcoxon over 19 ARFs, p = 1.3×10⁻⁴).

## S9 Species-pairing null for the top-k statistic, and window length

For all 431 concordant pairs the C40 top-20 score was recomputed exactly (Spearman ρ = 1.000 against the archived values) together with 40 species-pairing permutations per pair, in which the rows of the Aux/IAA alignment are permuted relative to the ARF alignment. The null has the same window dimensions and column compositions as the observation, so it isolates the association-specific part (observed minus null mean) from the finite-sample and pool-size part of the extreme-value statistic.

| Statistic | δ (double-YES vs double-NO) | Aux/IAA-block permutation p | ARF-block permutation p | ARF-level all-YES vs all-NO (p) | Within mixed ARFs, 15 vs 145 (p) |
|---|---|---|---|---|---|
| Observed top-20 | +0.31 | 10⁻⁴ | 3×10⁻⁴ | 0.276 vs 0.257 (0.0022; complete separation) | 0.71 |
| Null mean | +0.10 | 0.11 | 0.10 | 0.146 vs 0.142 (0.20) | — |
| Observed − null mean | +0.39 | 10⁻⁴ | 8×10⁻⁴ | 0.119 vs 0.094 (0.026) | 0.84 |

The observed score exceeds the null mean for every pair (median z = 15.3). Pool size (number of ARF-window × Aux/IAA-window column pairs) correlates with the observed score at the ARF level (ρ = 0.70, p = 0.0009), with the excess (ρ = 0.55, p = 0.015) but not with the null mean (ρ = 0.17, p = 0.50).

Window length (UniProt sequence lengths; C-terminal 40%): all-YES ARFs 316–466 residues (median 367), all-NO ARFs 234–266 (median 246), mixed ARFs 236–344; the all-YES and all-NO classes are completely separated by window length (p = 0.005), and window length correlates with the ARF-median score across the 19 ARFs (ρ = 0.63, p = 0.004). The PB1 domain (85–94 residues on ARFs) occupies 20–39% of the ARF window; Aux/IAA windows are 64–136 residues (median 79) and cover the C-terminal part of the Aux/IAA PB1 domain.

## S10 Descriptor channel on the Y2H label

Parameters as for the SFLC descriptor cell (AlphaFold v6 monomers, C-terminal 40% window, 9 Å patches, 11 z-scored features pooled over the same 48 proteins); 431 concordant pairs; 10,000 permutations and 10,000 block-cluster bootstrap resamples.

| Variant | Medians (double-YES / double-NO) | Nominal p | Cliff's δ | Aux/IAA-block p | ARF-block p | Cluster 95% CI (Aux/IAA / ARF) | ARF-level all-YES vs all-NO (p) | Within mixed ARFs, 15 vs 145 (p) |
|---|---|---|---|---|---|---|---|---|
| Gp_mean | 4.438 / 4.585 | 2.6×10⁻¹² | −0.42 | 10⁻⁴ | 10⁻⁴ | [−0.54, −0.31] / [−0.55, −0.26] | 4.402 vs 4.569 (0.24) | 4.494 vs 4.631 (0.013) |
| Gp_top3 | 1.119 / 1.162 | 6.7×10⁻⁴ | −0.21 | 0.0016 | 0.0096 | [−0.32, −0.09] / [−0.32, −0.04] | 1.105 vs 1.158 (0.041) | 1.218 vs 1.162 (0.25) |
| Gp_min | 1.025 / 1.052 | 0.088 | −0.10 | 0.087 | 0.15 | [−0.23, 0.02] / [−0.21, 0.04] | 0.993 vs 1.051 (0.093) | 1.106 vs 1.051 (0.19) |

Aux/IAA side: the Aux/IAA-level median Gp_mean does not track the Aux/IAA's double-YES fraction (Spearman ρ = −0.26, p = 0.17, n = 29), and the between-Aux/IAA component is small (δ = −0.10). Within-block sign consistency for Gp_mean: in 28 of 28 Aux/IAAs carrying both classes (binomial p < 10⁻⁷) and in 6 of 7 mixed ARFs, the double-YES pairs have the lower median; for Gp_top3, 20 of 28 and 2 of 7; for Gp_min, 16 of 28 and 3 of 7.

## S11 Descriptor controls: unrelated partners, patch count, ARF centring

Unrelated partners: the same six proteins as in S8, with AlphaFold v6 monomers and unchanged patch parameters; features z-scored with the pooled statistics of the 48 Aux/IAA–ARF proteins.

| Test | Gp_mean | Gp_top3 | Gp_min |
|---|---|---|---|
| T1. ARF-class contrast with unrelated partners (all-YES vs all-NO medians; p) | 4.304 vs 4.441 (0.13) | 0.931 vs 0.997 (0.026) | 0.826 vs 0.937 (0.093) |
| T2. True partners minus unrelated partners (ARF-level median difference; Wilcoxon p; ARFs with true partners farther) | +0.117 (3.8×10⁻⁶; 19/19) | +0.173 (3.8×10⁻⁶; 19/19) | +0.141 (3.8×10⁻⁶; 19/19) |
| T3. ARF-level correlation, unrelated- vs Aux/IAA-partner medians (ρ; p) | 0.954 (2.4×10⁻¹⁰) | 0.318 (0.19) | 0.016 (0.95) |
| T4. Patch count, all-YES vs all-NO ARFs (ranges; p) | 187–282 vs 128–169 (0.002) | same | same |
| T5. Score vs ARF patch count over 431 pairs (ρ; p) | −0.24 (4.6×10⁻⁷) | — | — |

T6. Patch-count adjustment (Gp_mean): after rank-regressing the score on ARF patch count, the residual association is δ = −0.25 (Aux/IAA-block permutation p = 10⁻⁴; ARF-block p = 0.01), with within-Aux/IAA sign consistency in 26 of 28 Aux/IAAs (p = 3.0×10⁻⁶).

T6b. Two-sided patch-count adjustment: with both ARF and Aux/IAA patch counts as rank regressors, the Gp_mean residual association is δ = −0.26 (Aux/IAA-block permutation p = 10⁻⁴; ARF-block p = 0.008; 26 of 28 Aux/IAAs), essentially unchanged; Gp_mean itself correlates only weakly with Aux/IAA patch count (ρ = −0.09, p = 0.064). For Gp_top3 the score correlates strongly with Aux/IAA patch count (ρ = −0.36, p = 1×10⁻¹⁴), and after two-sided adjustment its association disappears (δ = −0.07; Aux/IAA-block p = 0.24; ARF-block p = 0.26; 15 of 28 Aux/IAAs) — its block-permutation robustness is a patch-count effect.

ARF centring (Gp_mean): replacing each pair's score by its deviation from its ARF's median, the mixed ARFs give −0.142 vs +0.011 (15 vs 145 pairs; p = 0.014; δ = −0.39; 6 of 7 ARFs); the between-ARF component of the uncentred score is δ = −0.70 and the between-Aux/IAA component −0.10. For Gp_top3 the within-mixed-ARF comparison reverses sign (δ = +0.20; 2 of 7 ARFs).

The same centring applied to the SFLC cells (non-hub 60 pairs; nominal Spearman ρ, raw → ARF-centred): sequence C40 top-20 +0.311 → +0.383; Gp_mean −0.436 → −0.478; Gp_top3 +0.284 → +0.235; Gp_min +0.205 → +0.119. The SFLC associations of the sequence channel and of Gp_mean are therefore within-ARF, and remain nominal (row-permutation null not significant, Table 1 of the main text).

## S12 Additional checks prompted by review

**Permutation-null quantiles and centring (SFLC cells; 10,000 IAA-row permutations).** The null is not centred at zero:

| Channel | Observed ρ | Null median | Signed 97.5% quantile | 97.5% quantile of |ρ| | Two-sided p | One-sided tail p (pre-registered direction) | Pair-level bootstrap 95% CI | IAA-row cluster-bootstrap 95% CI |
|---|---|---|---|---|---|---|---|---|
| Sequence (C40 top-20) | +0.311 | −0.081 | +0.345 | 0.528 | 0.201 | 0.038 (upper) | [0.03, 0.57] | [−0.25, +0.66] |
| Descriptor (Gp_mean) | −0.436 | +0.004 | +0.472 | 0.526 | 0.073 | 0.034 (lower) | [−0.60, −0.22] | [−0.65, +0.01] |
| Co-folding (ipTM) | +0.254 | −0.073 | +0.195 | 0.350 | 0.116 | 0.007 (upper) | [−0.02, 0.51] | [+0.04, +0.38] |

**Power of the within-class test (sequence channel, Y2H label).** For 15 vs 145 pairs, the standard deviation of Cliff's δ under the null is approximately 0.157; the minimal detectable δ is 0.39 at 80% power and 0.46 at 90% power (one-sided α = 0.05), and power is 0.48 at δ = 0.25 and 0.63 at δ = 0.31. Over all 431 pairs the minimal detectable δ is 0.15.

**Unrelated partners, used individually (sequence channel).** ARF-class contrast (all-YES vs all-NO ARF medians of the C40 top-20 score) with each partner alone: AG 0.307 vs 0.246 (p = 0.002); KAN 0.302 vs 0.271 (p = 0.026); LFY 0.313 vs 0.289 (p = 0.026); SEP3 0.264 vs 0.243 (p = 0.24); PIN1 0.272 vs 0.254 (p = 0.24); PHB 0.353 vs 0.358 (p = 0.94). Partner alignment depths (median shared species) and window columns vary widely (AG 63 species, 96 columns; SEP3 100, 96; KAN 87, 163; PIN1 108, 139; LFY 67, 182; PHB 34, 708). The partners were chosen from the study's pre-existing 39-gene panel as genes that are neither ARF nor Aux/IAA and have homology caches; no alignment or window property entered their selection. ARF-level correlation between unrelated-partner and Aux/IAA-partner medians within the 13 ARFs that are not all-YES: ρ = 0.72 (p = 0.006).

**Window-length and pool-size adjustment of the sequence channel's ARF-class difference.** Adjusting the 19 ARF-level medians of the observed score for window length (rank-linear) reduces the all-YES minus all-NO difference from 0.0192 to 0.0035 (ARF-label permutation p = 0.67). For the observed-minus-null excess, adjusting the ARF-level medians for pool size (quadratic in rank) leaves a class difference of 0.019 (p = 0.068); at the pair level, linear adjustment of the excess on pool size halves the association (δ = 0.19; Aux/IAA-block permutation p = 0.003; ARF-block p = 0.050).

**Descriptor residual under alternative adjustments (Gp_mean, Y2H label).**

| Covariates removed (rank regression) | Residual δ | Aux/IAA-block permutation p | ARF-block permutation p | Sign consistency (Aux/IAAs) | IAA-block cluster 95% CI | ARF-block cluster 95% CI |
|---|---|---|---|---|---|---|
| ARF patch count | −0.25 | 10⁻⁴ | 0.014 | 26/28 | [−0.37, −0.14] | [−0.41, −0.06] |
| ARF and Aux/IAA patch counts | −0.26 | 10⁻⁴ | 0.009 | 26/28 | [−0.38, −0.15] | [−0.42, −0.07] |
| ARF mean pLDDT | −0.24 | 10⁻⁴ | 0.023 | 26/28 | [−0.35, −0.12] | [−0.39, −0.06] |
| ARF length | −0.13 | 0.035 | 0.13 | 17/28 | [−0.24, −0.006] | [−0.27, +0.04] |
| All four | −0.13 | 0.026 | 0.086 | 17/28 | [−0.25, −0.001] | [−0.27, +0.01] |

**Block-permutation mechanics (Supplementary to §2.4).** For the Aux/IAA-block version the 29 label vectors (each Aux/IAA's YES/NO calls across all ARFs) are concatenated in a randomly permuted block order and cut at the original block sizes, which handles block sizes that differ because not every ARF × Aux/IAA pair has a computable concordant call; the exchangeability assumption is that label vectors are exchangeable across proteins of the same class.

**Block-aware within-class test (sequence channel, Y2H label).** Restricted to the seven mixed ARFs (160 pairs: 15 double-YES, 145 double-NO), Cliff's δ = 0.060; nominal one-sided p = 0.35; Aux/IAA-block permutation p = 0.80; ARF-block permutation p = 0.73.

**ARF-level covariates (19 ARFs; per-ARF MAFFT realignment of the Compara r116 homologs, C-terminal 40% window, columns with more than 90% gaps removed).**

| Covariate | All-YES ARFs (median) | All-NO ARFs (median) | Class p | Complete separation | Spearman ρ with ARF-median C40 score (p) |
|---|---|---|---|---|---|
| Window length (residues) | 367 | 246 | 0.005 | Yes | +0.63 (0.004) |
| Number of homologous sequences | 104 | 109 | 0.004 | Yes | −0.72 (0.0005) |
| Mean column entropy of the window (bits) | 1.49 | 1.94 | 0.002 | Yes | −0.68 (0.0015) |
| Gap fraction of the window | 0.64 | 0.72 | 0.13 | No | −0.42 (0.08) |
| Number of gap-filtered columns | 394 | 276 | 0.009 | No | +0.58 (0.009) |

## S13 The BioGRID-label sequence cell

Panel: 39 _Arabidopsis_ transcription-regulator genes (MADS-box, TCP, HD-ZIP III, KANADI, Aux/IAA and ARF, and further regulators). Label: 58 gene pairs with at least one BioGRID record versus zero-record controls — all within-family zero-record pairs (80 computable) and a random sample of at most 30 cross-family zero-record pairs per family pair (404), giving 547 pairs of which 542 were computable (5 skipped for fewer than 15 shared species). Statistic: the same mutual-information-with-APC score on a fixed-position window (reference residues 58–180). Result: 37 of the 58 recorded pairs score above the control median (overall p = 0.11). By family-pair stratum: MADS-box/MADS-box 16 recorded vs 20 control pairs, p = 0.28; Aux/IAA–TCP 5 vs 8, p = 0.023; the remaining strata each contain 1 or 2 recorded pairs. One nominal significant stratum among 14 is consistent with multiplicity. The related descriptor task (interface versus non-interface patches within the structures of two MADS-box interactors) is reported in the companion descriptor study (Jiao, unpublished data).

**Co-folding score: confound checks and seed sensitivity (SFLC label).** Chain length does not confound the comparison: the PB1-domain constructs vary little in length (164–204 residues summed over both chains) and are uncorrelated with ipTM (ρ = −0.01, p = 0.96). MSA depth carries a weak negative association with ipTM (ρ = −0.22, p = 0.034; 3,139–6,814 sequences); a rank-based partial correlation leaves the ipTM–SFLC association essentially unchanged (partial ρ = 0.23 versus raw 0.25). A rank-based partial correlation is itself marginal under the row-permutation null (p = 0.052). Eight stratified pairs (the four lowest-, two mid- and two highest-scoring pairs) were re-run with an independent seed: the median within-pair change was 0.020 (about 6% of the 96-pair band); seven of eight pairs changed by 0.044 or less; the lowest-scoring pair moved from 0.51 to 0.62, and within-pair spread was larger in the low stratum (mean 0.046) than in the mid and high strata (0.016). Multi-sample diffusion variance within a seed was not characterised.
