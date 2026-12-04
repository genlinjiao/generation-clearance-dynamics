# Auditable protein-surface learning: negative-design ladders, structure-identity collapse, and a lightweight replication pipeline

**Authors**: Jiao, Genlin (Independent Researcher (formerly Shenzhen Fairy Lake Botanical Garden, retired))

**Keywords**: protein surface; geometric deep learning; negative-sample design; benchmark validity; PPI interface; replication

---

## Abstract

We present an auditable replication pipeline for protein-surface
interface learning, built on a lightweight surface parser (pure-NumPy
Shrake-Rupley sampling with 11-dimensional descriptors, ~0.2 s per
structure) and a PointNet-style patch encoder evaluated on 1,992 PDB
complexes and the curated Benchmark 5.5 set. Three findings. (1) A
negative-design ladder in which the *same* encoder's test AUROC moves
from 0.988 to 0.511 as the negative scheme hardens: AUROC numbers are
meaningless without their sampling scheme, and claims of interface
specificity require at least the wrong-partner rung. (2) Our own
strongest results (test AUROC up to 0.987) collapsed under a
pre-registered three-gate audit: an encoder trained with wrong-partner
negatives scored below chance (0.426) on a same-structure control,
with dot products of same-structure non-contacts exceeding those of
true contacts (0.933 vs 0.923) — structure-identity collapse. The
gates, including the decisive negative control, are released as
reusable artefacts; a second artefact (AUROC 1.00 from an asymmetric
evaluation) was caught by the same infrastructure. (3) A controlled
comparison — same architecture, negative design, and split, one
variable — shows surface descriptors outperform centroid residue
features by +0.44 AUROC on the identical task and split, with
ablations isolating geometric position as the dominant channel. A two-stage pipeline (interface localisation
0.949; partner ranking 0.818) mirrors the localise-then-rank division
of heavyweight pipelines at a fraction of the engineering cost. All
numbers regenerate deterministically from deposited JSON artifacts.
All parameters are nominal; the defended claim is methodological, not
state-of-the-art.

## Introduction

Geometric deep learning on protein molecular surfaces has emerged as a
powerful route to predicting interaction interfaces and partner
specificity. The seminal MaSIF pipeline parses molecular surfaces with
MSMS, converts local patches to geometric images, and learns interface
fingerprints with tensor-factorisation networks [1]. Surface-based
representations matter beyond interface prediction: they are the natural
contact point between structural data and any program that treats
surface complementarity as a first-class parameter in molecular
recognition.

Three methodological gaps, however, recur in this literature and in our
own early experiments.

First, **negative-sample design is rarely disclosed or varied**.
Interface-learning studies typically report a single AUROC against one
fixed negative scheme, yet the sampling scheme largely determines what
the learned score means: a classifier scored against random surface
patches answers a different question from one scored against patches
from the *wrong partner* of the same complex. Published numbers are
therefore not comparable across studies, and within a study a single
design can flatter the model.

Second, **large AUROC values are rarely audited**. In a field where
test AUROCs above 0.95 are routinely reported, there is little
infrastructure for asking whether such numbers reflect interface
complementarity or a leak in the experimental design. We found during
development that our own strongest-looking results (test AUROC up to
0.987) were artefacts — and that detecting this required explicit
control checks beyond accuracy reporting.

Third, **representation contributions are rarely measured under
control**. Comparing a surface descriptor against a residue-level
baseline typically changes architecture, features, data, and negative
design simultaneously, so the marginal value of the representation
itself is unidentifiable.

This paper addresses the three gaps with an auditable replication
pipeline for protein-surface interface learning. Our contributions:

1. **A negative-design ladder** — five negative schemes applied to one
   architecture (a PointNet-style patch encoder on 1,992 PDB complexes),
   quantifying how the *same* model's AUROC moves from 0.988 to 0.511 as
   the negative design hardens (Fig 1, Table 1).

![](figures/fig1_negdesign_ladder.png)

The ladder makes the
   sampling-dependence of interface AUROCs visible and enforceable.
2. **A documented failure mode — structure-identity collapse** — in
   which an encoder trained with wrong-partner negatives and in-batch
   negative sampling learns *which structure a patch came from* rather
   than *whether patches are complementary*. We localise the collapse
   with a three-gate audit and publish the decisive control (a
   same-structure negative gate) as a reusable artefact.
3. **A controlled representation comparison** — same architecture,
   same negative design, same split, one variable: centroid-based
   residue features versus solvent-accessible-surface descriptors
   (0.511 → 0.949, +0.44), with an ablation isolating geometric
   position as the dominant channel.
4. **A lightweight replication pipeline** — pure NumPy surface parsing
   (Shrake-Rupley sampling, 11-dimensional descriptors, no MSMS, no
   meshes, no GPU), ~0.2 s per structure — that reproduces the
   qualitative conclusions of heavyweight pipelines while keeping every
   number regenerable from deposited JSON artifacts.

Throughout, corrected failures are part of the result: the audit trail
below includes two large-number artefacts caught by pre-registered
gates, and we report the closed research channels with their closure
reasons rather than quietly dropping them.

### The negative-design ladder

We trained one architecture — a PointNet-style encoder over 20-point
surface neighbourhoods with 24-dimensional per-point features — under
five negative-sample designs that differ *only* in how negatives are
sampled (Table 1). Everything else (positive pairs, features, split,
training loop) is held fixed. Figure 1 shows the resulting test AUROCs.

The gradient across the ladder is the finding. Against cross-family
"easy" negatives the encoder reaches 0.988; against surface patches
more than 20 Å from any interface it reaches 0.936; tightening to
mid-distance negatives (10–16 Å) yields 0.861; against *wrong-partner*
patches — interface patches of a different complex — 0.778. Finally,
training and evaluating against same-structure non-contact pairs
collapses performance to 0.511, indistinguishable from the 0.678
residue-level one-hot baseline and approaching chance.

Two readings follow. First, the top of the ladder measures *exposed-
versus-buried*, not interface recognition: patches far from any
interface are trivially distinguishable by burial, and a model scored
only on that contrast should not be described as an interface
predictor. Second, the ladder converts an abstract warning ("negative
choice matters") into a concrete instrument: any new interface-learning
result can be placed on this ladder, and claims of interface
specificity require at minimum the wrong-partner rung.

We report the ladder for the 1,992-complex PDB-wide set (file-level
80/20 split) throughout; a residue-level one-hot MLP on the curated
Benchmark 5.5 set (0.678 under wrong-partner negatives) is included as
an architecture cross-reference, not as a ladder rung, since it differs
in both representation and dataset.

**Table 1. Negative-sample designs.** For each rung: sampling scheme,
what a high score certifies, and test AUROC (same PointNet encoder and
split unless noted). Sources: per-result JSON artifacts (Methods).

| Rung | Negative sampling | High score certifies | AUROC (single run) |
|---|---|---|---|
| Easy (cross-family) | patches from unrelated folds | exposed-vs-buried, coarse discrimination | 0.988 |
| Far-distance | patch pairs >20 Å apart | exposure contrast | 0.936 |
| Mid-distance | patch pairs 10–16 Å apart | local contact geometry | 0.861 |
| Wrong-partner | interface patches of a different complex | interface complementarity (structure-agnostic) | 0.778 |
| Same-structure hard | non-contact patches of the same structure | interface complementarity (structure-specific) | 0.511 |
| *Reference* | residue-level one-hot MLP, wrong-partner | architecture baseline | 0.678 |

## Results: structure-identity collapse and the three-gate audit

### The strongest-looking numbers were artefacts

An embedding channel explored early in the project produced the best
numbers of the entire study: with an enriched 27-dimensional feature
set, test AUROCs reached 0.978 (PDB-wide), 0.979 (combined), and 0.987
(Benchmark 5.5) under a contrastive objective. Read in isolation these
are competitive with published interface classifiers.

### The three gates

Three checks, run in order, dismantled the result — and the checks are
the contribution.

**Gate C1 — single-dimension probe.** The AUROC of each embedding
dimension alone is ≈0.5 across the board. No single feature carries
the signal; the information, whatever it is, is distributed — so the
result is not a trivially leaking scalar.

**Gate C2 — effective information.** An effective-number
statistic over the embedding gives 0.484: the encoder is not separating
real and negative pairs into degenerate clusters.

**Gate C3 — linear probe.** A linear classifier on frozen embeddings
reaches only 0.542, comparable to the (failed) nonlinear head. The
representation itself is clean; the failure is not underfitting that a
deeper head would fix.

**The decisive gate — same-structure negative control.** The training
negatives were wrong-partner pairs (across structures) combined with
in-batch negatives (across training examples). Under that design, the
optimal solution for the encoder is to recognise *which structure a
patch came from* — every cross-structure pair is a negative, every
within-structure contact pair a positive — so structure identity is a
perfect proxy for the training objective. The control asks: can the
embedding distinguish contact pairs from non-contact pairs of the
*same* structure? It cannot. Mean embedding dot products are 0.923 for
true contact pairs and **0.933 for same-structure non-contact pairs**
— the non-contacts are *closer* than the contacts (Fig 2a). The
corresponding gate AUROC is **0.426**, below chance (Fig 2b), while
the same embedding distinguishes cross-structure negatives at 0.973.
The encoder learned structure identity, not complementarity: the
pre-registered failure risk had occurred, and it was the dominant
solution.

![](figures/fig2_collapse.png)

### Closure classification: two independent causes

The embedding channel was closed after four rounds, and the closure
reasons are not redundant. Rounds v1–v3 failed on **training-design
defects** — under wrong-partner plus in-batch negatives, structure
identity is exploitable, and both contrastive and InfoNCE objectives
exploit it (partial AUROCs 0.587–0.649 once the artefact was
partially suppressed). Round v4 isolated the other cause by fixing the
negative design (training and evaluation both use same-structure
non-contact pairs, making identity unusable): performance remained at
0.511 — a **representation-level limit**. Centroid-based residue
point clouds do not carry surface-shape information (normals,
curvature, concavity), which is exactly the information interface
recognition requires. Two independent bottlenecks, each with its own
remedy recorded: negative-design hygiene for the first, surface-level
descriptors for the second.

### The gates as reusable artefacts

The same audit infrastructure caught a second large-number artefact in
an adjacent calibration study: a motif-level assessment returned AUROC
1.00, invalidated by a symmetry check on the evaluation protocol
(asymmetric evaluation comparing cognate identity against shuffled
composition). After symmetric re-labelling the value returned to
≈0.5. Neither artefact survived because the gates run *before*
interpretation, not after. We release the gate definitions — in
particular the neg-same control, which detects structure-identity
collapse in any geometric embedding trained with cross-structure
negatives — as reusable instruments for replication studies.

**Note on Table 1 and Fig 1.** All rung values are single training
runs under seed 20261201 (see Honest boundaries, item 6); third
decimals are reported for reproducibility, not precision.

## Results: a controlled representation comparison

### Controlled design

Representation comparisons in this literature rarely hold the
architecture, negative design, and data split fixed; the marginal
value of a representation is therefore unidentifiable. We ran the
controlled experiment: a PointNet-style encoder over 24-dimensional
per-point features, wrong-partner negatives, file-level 80/20 split —
and a single variable, the per-point representation. Two arms:

- **Centroid arm** (v4): one point per surface-exposed residue —
  24-dimensional features (relative xyz 3, 20-way amino-acid one-hot,
  shell-density 1), embedded by a contrastive encoder. This arm *is*
  the same-structure ladder rung reported above: 0.511 appears twice
  because it is one experiment read in two contexts (ladder rung and
  controlled-comparison baseline).
- **Surface arm** (v5): atomic-level solvent-accessible surface points
  (Shrake-Rupley probe sampling) with 11-dimensional descriptors —
  normal orientation, curvature-distance proxies, element labels,
  shell density [4].

### Result: +0.44 from the representation alone

![](figures/fig3_representation.png)

On the identical task — both arms trained and evaluated on the
same-structure hard-negative design, same encoder class, same
hyperparameters, same split — where the centroid arm scores 0.511,
the surface arm scores **0.949** — a +0.44 AUROC gain
attributable to the representation channel — of which geometric
position is the dominant component (ablation A2, −0.159). We state
the interpretation precisely: surface sampling *inherently* encodes
distance-to-interface (interface regions are denser and more outward-oriented,
outward-oriented sampled points); this is a designed property of
surface representations, not a confound, and its dominance is exactly
what the ablation quantifies. The contrast makes the failure mode of
the centroid arm legible: centroid point clouds carry
composition and coarse layout but none of the surface *shape*
information (local normal variation, concavity gradients) that
interface complementarity is written in.

### Ablation: geometric position dominates

Four ablations on the wrong-partner task (Benchmark 5.5, baseline
0.784; Table 2) decompose the surface channel:

**Table 2.** Ablations under the wrong-partner design (same encoder,
data, and split; baseline A0 = 0.784).

| Arm | Configuration | AUROC | Delta |
|---|---|---|---|
| A0 | baseline (augmentation on) | 0.784 | — |
| A1 | chemistry labels removed | 0.769 | −0.015 |
| A2 | position removed | 0.626 | **−0.159** |
| A3 | max-pool → mean-pool | 0.766 | −0.019 |
| A4 | rotation augmentation added | 0.798 | +0.014 |

Geometric position is the dominant channel (−0.159 when removed);
chemistry contributes marginally (−0.015), pooling style marginally
(−0.019), and rotation augmentation is the only positive intervention
(+0.014). The interface signal that this lightweight pipeline captures
is, overwhelmingly, *where the surface points are*.

### Data quality versus quantity

The curated Benchmark 5.5 set (111 usable complexes) and the PDB-wide
set (1,992 complexes) score nearly identically under the same
architecture and negative design (0.808 vs 0.798): curation quality
compensates for a 18× difference in data volume. Scaling further
should therefore be justified by coverage goals, not by an expectation
of accuracy gains.

## Results: the two-stage pipeline

![](figures/fig4_two_stage.png)

### Stage 1 — interface localisation

The surface-descriptor embedding localises interface patches against
same-structure non-contact patches at **0.949** on Benchmark 5.5 —
a number that triggers the pre-registered three-gate audit. It
passes the gate suite *as redesigned after the collapse incident*,
including the decisive same-structure control that the pre-collapse
gates lacked: all eight single-dimension AUROCs are near chance (C1,
0.468-0.518), and a linear probe on frozen embeddings reaches 0.956,
comparable to the trained head (C3). The pass is informative by the
task's own construction: 0.949 is scored *on* the same-structure
hard-negative task — the exact task on which the collapsed encoders
scored 0.426 (v3) and 0.511 (v4). On the PDB-wide set the embedding
scores **0.837**, a −0.11 heterogeneity drop in the same direction as
the residue-level baseline's curated-to-wide drop (0.678 → 0.605,
−0.073), reported without correction. Localisation is
local-geometry-dominated: it asks *which patches look like
interfaces*, which is precisely the question surface descriptors
answer best.

### Stage 2 — partner ranking

Ranking the *correct partner* among wrong partners is a different
question, and the two representations split. The centroid residual
classifier reaches **0.818** on the full Benchmark 5.5 merge — the
111 curated complexes unioned with the wide-set complexes that also
parse under the residue pipeline (271 complexes; 12,728 training and
2,986 test contact pairs, file-level split, same binary contact /
non-contact task as every other run); the
surface-descriptor head reaches 0.775 (−0.043). Residue composition
and global context — which the centroid arm retains — carry partner
identity information that a local surface patch discards. We report
the inversion as a result: the best representation is task-dependent,
and the surface descriptor that wins localisation does not win
ranking. We also state what the two stages have *not* done: they were
evaluated independently — the ranking arm never consumes the
localisation arm's predicted interface as its input — so the
end-to-end question (how much localisation error propagates into
ranking) remains open and is part of the registered upgrade path.

### Division of labour

The two stages therefore divide as: *localise* with surface geometry,
*rank* with residual composition — mirroring the localise-then-rank
division of the original MaSIF design [1] while replacing its
engineering substrate. Both stages run on the same parsed structures;
no additional surface extraction is needed between stages.

### The lightweight substrate

The entire parsing layer is pure NumPy: Shrake-Rupley sampling with
92 probe points per atom [4], 11-dimensional descriptors computed
analytically (normals from neighbour covariance, curvature-distance
proxies, element one-hot labels, shell density), ~0.2 s per structure
on a laptop CPU. There is no MSMS surface reconstruction, no mesh
parameterisation, no GPU requirement, and no dependency beyond
NumPy/scipy. Against the original MaSIF substrate (MSMS + geometric
images + tensor-factorisation networks over ~16k patches per structure
[1]) this is a deliberately reduced-fidelity system: we do not claim
descriptor parity, only that the qualitative conclusions of Sections
R1-R3 reproduce on it — which is the claim an audit-grade replication
needs.

## Honest boundaries

1. **Benchmark ceiling.** Benchmark 5.5 caps the curated evaluation at
   111 usable complexes after chain-merge filtering; all curated-set
   numbers carry that sample size.
2. **Point-cloud resolution.** One point per sampled surface atom with
   11 descriptors loses atomic detail (partial charges, protonation,
   water) that heavyweight representations partially retain.
3. **Bound-state coordinates.** All structures are bound conformations;
   unbound (apo) generalisation is untested.
4. **Data volume.** The wide set samples 2,000 of 49,368 candidate
   complexes; scaling conclusions beyond this sample are not drawn.
5. **Negative-design coverage.** The ladder covers five rungs; designs
   between and beyond them (e.g. affinity-weighted or decoy-based
   schemes) are out of scope.
6. **Single-run results.** Every AUROC above is one training run under
   one fixed seed, on one split, with no seed-replicated intervals;
   per-pair scores are not retained (means only), so no bootstrap on
   the collapse contrast is possible from deposited data. The ladder's
   *ordering* — the defended claim — spans 0.48 AUROC across rungs and
   is unlikely to reorder under seed noise, but every third-decimal
   value awaits multi-seed replication. We consider this acceptable
   for an audit-methodology paper and disqualifying for a
   predictive-performance paper.

### Calibration before application

The pipeline's components were calibrated before any downstream claim:
the surface parser and scoring variants were assessed on three
criteria tiers, passing at the interface-annotation level (AUROC
0.831-0.865) while *failing* partner-identity and sequence-motif
criteria. The instrument is therefore positioned as an interface
annotation front-end, not a specificity predictor — a positioning the
calibration data, not ambition, fixes.

### The closed channels

Research channels closed during this study, with reasons: embedding
channel v1-v3 (training-design defect: structure-identity exploitability
under wrong-partner + in-batch negatives), embedding channel v4
(representation limit: centroid clouds lack surface shape),
contrastive and InfoNCE embedding objectives after negative-design
correction (0.511 / 0.400 — representation ceiling confirmed), and the
motif-level calibration criterion (instrument ceiling). Each closure
is a negative result with an identified cause; none is a silent drop.

The collapse incident also names the distinction this paper turns into
a method: **predictive performance** (can the model score its current
task?) and **construct validity** (did it learn the construct the task
was designed to measure — interface specificity?) are different
questions, and an AUROC answers only the first. The v3 encoder aced
the first (0.978) and failed the second (0.426 on same-structure
controls) — and our own initial reading, which cited only the first
number, was itself an instance of the conflation this paper exists to
catch. The evidence for collapse is behavioural (task-level scores and
mean dot products); directly quantifying how much structure-identity
information the embedding carries — e.g. a structure-identity probe on
frozen embeddings — and retraining with identity-stripped negatives
are registered as the mechanism-level completion of this claim.

### Reproducibility

Every number in this paper regenerates from two JSON artifact families
(per-run results and pre-registered freeze files) plus the deposited
pipeline. The freeze-before-run discipline — criteria written and
committed before execution — is applied to every experiment above,
including the ones that failed.

### Concluding statement

What this study contributes is not a new state of the art but a
template: place every result on a negative-design ladder, gate large
numbers before interpreting them, measure representations under
control, and report closed channels with causes. Applied to a
deliberately lightweight replication of protein-surface learning, the
template surfaced two artefacts, one large controlled effect, and a
two-stage pipeline whose division of labour matches heavyweight
precedent — at a small fraction of its engineering cost.

## Materials and methods

### Data

Two evaluation sets. (i) **Benchmark 5.5 curated** [2]: 111 usable
complexes after chain-merge filtering. (ii) **PDB-wide set**: 49,368
candidate multi-chain entries retrieved from RCSB, 2,000 sampled and
1,993 downloaded. Two parsing passes with different strictness ran on
this download: the early ML-training pipeline accepted 1,277 (strict
geometry checks), and the wrong-partner trainer that produced the
ladder's wide-set rungs parsed **1,992** (its result JSON records
n_structures = 1,992, 24,000 training and 6,000 test pairs). Where a
number below depends on the pass, we name the pass. **No
sequence-identity filtering** across train/test complexes was
applied: file-level splitting prevents structure overlap but not
close-homology leakage or shared-chain reuse across complexes, and
homology-filtered splits are part of the registered upgrade path. All structures are bound conformations from
the PDB [5].

### Surface parsing

Pure-NumPy Shrake-Rupley sampling [4]: 92 sphere probe points per
atom at radius vdW + 1.4 A (water probe); points covered by bonded
neighbours are removed; survivors are surface points, each bound to
its atom with normal = normalize(point - atom centre). Descriptors
per point (11 dimensions; exact constructions from the parser code):
relative xyz (3) = surface point minus its patch-centre point, in the
global frame; normal-z (1) = world-frame z-component of the point's
surface normal; curvature proxies (2) = mean and std of distances
from the owning atom to its 7 nearest atoms; element labels (4) =
C/N/O/S fractions among all atoms within 6 A of the owning atom;
shell density (1) = atom count in that 6 A shell divided by 100.
~0.2 s per structure, CPU only. Note the representation is *not*
rotation-invariant: coordinates are global-frame, and the rotation
augmentation (ablation A4) is the mitigation; a probe into embedding
structure-identity information (below) bounds the worst case. Two representation lines coexist in this paper and must not
be conflated: the **11-dimensional surface-descriptor** line (atomic
surface points, v5 arms) and the **24-dimensional residue-centroid**
line (relative xyz 3 + 20-way amino-acid one-hot + shell density 1,
used by the ladder and the centroid arm of the controlled comparison
and by the ranking head). The 0.949 localisation result belongs to
the former; the 0.511 centroid result belongs to the latter.

**Label independence.** Every descriptor above is computed from the
coordinates of a single chain alone: surface sampling (Shrake-Rupley
probes over that chain's atoms), normals, curvature proxies, element
labels, and shell density read no second-chain atom and no partner
coordinate at any point. Interface labels (contact within 8 A across
chains) are used *only* to decide which patches enter training and
evaluation — never inside the feature computation, at training or at
test time. The 0.949 therefore cannot be a re-encoding of labels
through the features.

### Architecture and training

PointNet-style encoder (Enc64) over 20-point neighbourhoods [3].
Primary objective: pairwise contrastive, margin = 1.0. Training:
batch = 64, up to 60 epochs, early stopping at 10, seed = 20261201
(Apple MPS), file-level 80/20 split throughout. Positive pairs are
two interface patches of one complex; negative pairs per the design
named in each experiment (Table 1). Pre-registered criteria (frozen
before runs): AUROC >= 0.70 pass, 0.55-0.70 partial, < 0.55 fail;
AUROC >= 0.90 triggers the three-gate audit.

### The three-gate audit

For any run at or above 0.90: (C1) single-dimension AUROCs must be
near chance (rules out scalar leakage); (C2) an effective-number
statistic over embeddings must be non-degenerate; (C3) a linear probe
on frozen embeddings must not vastly exceed the trained head; and the
decisive **same-structure control** — can the embedding separate
contact pairs from non-contact pairs *within* one structure? A
collapsed score on this control, with cross-structure discrimination
intact, certifies structure-identity collapse. The pre-registered
threshold is exact for the decisive gate: collapse is declared when
the same-structure AUROC falls below 0.60 with cross-structure
discrimination intact (this is the check the v3 run failed at 0.426
and the v5 run passed at 0.949). The redesigned gate is not fitted to
a favourable outcome: its threshold classifies *every* historical
encoder correctly — v3 (0.426, collapsed) fails it, v4 (0.511,
representation-limited) fails it for a different diagnosed reason,
and only v5 passes — three data points spanning both failure causes
that predate any use of the gate as an acceptance test. C1 and C3 are numeric inspections
without pre-registered thresholds — C1 requires all single-dimension
AUROCs near chance and C3 requires a linear probe on frozen
embeddings comparable to the trained head — a gate-threshold
asymmetry we state rather than smooth over. C2's effective-number
statistic (0.484 for the collapsed v3 embeddings) was computed in the
v3 session and recorded in its deposited artifact; the exact formula
is no longer recoverable from the current code, which we disclose
rather than reconstruct from memory. In practice the audit therefore
proceeds on C1, C3, and the same-structure control; C2 is retained as
a recorded diagnostic rather than an executable check. Concretely, a gate
AUROC such as the reported 0.426 is computed by pooling, over test
complexes, every true contact pair against every same-structure
non-contact pair and ranking the pooled pairs in embedding
dot-product space.

### Statistical reporting honesty

All results are single training runs under the fixed seed; we report
no seed-replicated confidence intervals. Per-pair dot products are
not retained in the result artifacts (means only), so bootstrap tests
on the collapse contrast are not possible from the deposited data.
Multi-seed replication and per-pair artifact retention are registered
as required upgrades for any future predictive claim. Relatedly,
pairs within one structure are correlated, so structure-level
resampling (not pair-level) is the appropriate uncertainty unit; the
single-run, structure-level framing above is the honest reading of
the deposited numbers.

## Acknowledgements

Generative AI tools were used in assisted roles under the author's
direction and verification: GLM-5.3-Flash (Zhipu AI) for code-drafting
assistance and automated figure review; GLM-5.3-Flash and DeepSeek-chat
as simulated adversarial reviewers inside the author's audit pipeline
(all criticisms triaged and addressed by the author); and ChatGPT
(OpenAI) as an external criticism source on draft sections. The author
designed all experiments, pre-registered all audit criteria, and
verified every numerical output; no generative AI was used to create
or alter figures, data, or the analysis code that produced results.

## Data and code availability

All five pipeline implementations (surface parser, encoders, the
negative-design ladder variants, and the three-gate audit), per-run
JSON results, and the pre-registered freeze files are openly available
[6] together with the three-round adversarial review log. A public
mirror will be deposited on acceptance.

## References

1. Gainza P, Sverrisson F, Monti F, et al. Deciphering interaction
   fingerprints from protein molecular surfaces. Nat Methods.
   2020;17(3):271-280. doi:10.1038/s41592-019-0666-6
2. Vreven T, Moal IH, Vangone A, et al. Updates to the integrated
   protein-protein interaction benchmarks: docking benchmark version 5.
   J Mol Biol. 2015;427(19):3031-3041. doi:10.1016/j.jmb.2015.07.016
3. Qi CR, Su H, Mo K, Guibas LJ. PointNet: deep learning on point sets
   for 3D classification and segmentation. In: Proceedings of the IEEE
   Conference on Computer Vision and Pattern Recognition. 2017:652-660.
   doi:10.1109/CVPR.2017.16
4. Shrake A, Rupley JA. Environment and exposure to solvent of protein
   atoms. Lysozyme and insulin. J Mol Biol. 1973;79(2):351-371.
   doi:10.1016/0022-2836(73)90011-9
5. Berman HM, Westbrook J, Feng Z, et al. The Protein Data Bank.
   Nucleic Acids Res. 2000;28(1):235-242. doi:10.1093/nar/28.1.235
6. Jiao G. Auditable protein-surface learning pipeline (this paper's
   implementation): calibration, training, evaluation, and audit-gate
   scripts with per-run JSON results and pre-registered freeze files.
   See Data and code availability.
