# Auditable protein-surface learning: negative-design ladders, structure-identity collapse, and a lightweight replication pipeline

**Authors**: Jiao, Genlin (Independent Researcher)

**Keywords**: protein surface; geometric deep learning; negative-sample design; benchmark validity; PPI interface; replication

---

*(Abstract — M4)*

## Introduction

Geometric deep learning on protein molecular surfaces has emerged as a
powerful route to predicting interaction interfaces and partner
specificity. The seminal MaSIF pipeline parses molecular surfaces with
MSMS, converts local patches to geometric images, and learns interface
fingerprints with tensor-factorisation networks [1]. Surface-based
representations matter beyond interface prediction: they are the natural
contact point between structural data and any programme that treats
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
   the negative design hardens (Fig 1, Table 1). The ladder makes the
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

| Rung | Negative sampling | High score certifies | AUROC |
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

## Results: a controlled representation comparison

*(R3 — M4)*

## Results: the two-stage pipeline

*(R4 — M4)*

## The lightweight pipeline and honest boundaries

*(R5 — M4)*

## Materials and methods

*(M4/M5)*

## References

*(初表 — M5 全部 Crossref/DOI 核实后定稿)*

1. Gainza P, Sverrisson F, Monti F, et al. Deciphering interaction
   fingerprints from protein molecular surfaces. Nat Methods.
   2020;17:271-280. (MaSIF 原文 — 互补定位)
2. Vreven T, et al. Updates to the integrated protein–protein
   interaction benchmarks. J Mol Biol. 2015;427:3031-3041. (Docking
   Benchmark 5 前身; BM5.5 为其更新版 — 待核实最适引用)
3. Qi CR, Su H, Mo K, Guibas LJ. PointNet: Deep learning on point sets
   for 3D recognition and segmentation. CVPR. 2017.
4. Shrake A, Rupley JA. Environment and exposure to solvent of protein
   atoms. J Mol Biol. 1973;79:351-371.
5. Berman HM, et al. The Protein Data Bank. Nucleic Acids Res.
   2000;28:235-242.
6. *(本项目 result JSON 与冻结文件 — 见 Data availability)*
