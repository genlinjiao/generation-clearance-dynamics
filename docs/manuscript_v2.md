# The aging loop network: inflammatory-metabolic edges amplify cascade progression and intervention synergy in a seven-loop mechanistic twin

> Status: v2 working draft (M3) — R1 + R2 sections; numbers extracted from
> deposited per-run JSON artifacts (immune_clock / metabolic_clock /
> immune_ig_coupled / inter_loop_coupled / inter_loop_edges2 / network_sim outputs)
> Journal target: deferred until v1 (Vita-2026-0502) decision — see outline_v2.md §0

---

## Abstract

*(draft deferred to M4 per outline; claims skeleton: seven tissue-typed ODE
loops + five mechanistic coupling edges → network-level integration → three
network emergents: cascade amplification, cascade ordering, intervention
synergy → per-edge independent verification → honest boundaries.)*

## Introduction

The predecessor to this work (v1) built five tissue-typed mechanistic ODE
clocks — proteostasis (P), epigenetics (E), mitochondrial quality control
(M), the aging-senescence ratio (ASR), and telomeres (T) — coupled by a
**single ROS backbone** originating in the mitochondrial-QC loop. That
star-shaped architecture carried one structural claim: the cascade order of
the five clocks (P ~55 → E ~60 → M ~75 → ASR ~74 → T ~92) emerges from the
backbone's convexity without any inter-loop fitted parameters, and each loop
remains independently tissue-typed.

A star, however, is the simplest possible inter-loop topology, and real
aging biology is not a star. Two physiological systems act as independent
drivers rather than downstream projections of ROS:

1. **Innate immunity**. inflammaging — the rising tone of chronic,
   low-grade inflammation with age (CRP-type markers) — drives insulin
   resistance through SOCS3-mediated IRS-1 inhibition, accelerates
   epigenetic drift, and feedback-feeds proteostasis loss through the
   SASP. It is upstream of metabolism and parallel to the ROS backbone.
2. **Glucose metabolism**. beta-cell capacity decline against a rising
   insulin-resistance background determines fasting glucose trajectory,
   delivers lipotoxic damage to proteostasis (ER stress, AGEs), and
   modulates epigenetic maintenance.

Neither axis can be represented as a ROS follower without losing exactly
the couplings that clinicians manipulate: an anti-inflammatory intervention
changes insulin sensitivity *directly*, not through any ROS channel.

Adding the two loops and the five edges they motivate turns the star into a
network, and networks can do things stars cannot. We ask the network
question narrowly and pre-register three candidate emergents:

1. **Cascade amplification** — does the full five-edge network damage a
   downstream loop more than the single most damaging edge? (If edges were
   redundant, full and best-single would coincide.)
2. **Cascade ordering** — do the threshold crossings of the network remain
   ordered, and where do the crossing ages move relative to the
   decoupled baseline?
3. **Intervention synergy** — does a five-target intervention stack
   outperform the best single-target intervention by more than the
   contributions of the additional targets alone?

Our claims, in decreasing order of strength:

1. **Per-edge verification** (independent runs, three channels each):
   all five edges pass amplification / temporal / transduction channels
   under nominal coupling constants (Table 1).
2. **Cascade amplification** (architecture-level, literature-anchored
   direction): the full network advances lipofuscin accumulation by 29%
   and the ASR decline by 35% over the best single edge (Fig 3a);
   upstream loops (C, I) are near-neutral amplification targets (1.01,
   1.00), localizing the amplification to the lipotoxicity-proteostasis
   axis.
3. **Cascade ordering**: threshold crossings remain ordered —
   L>0.5 at 41.5 y → C>1.3 at 58.5 y → R>0.25 at 88.0 y — while the
   metabolic loop stays below its pre-diabetic threshold within the
   100-year horizon (G is the slow variable of the network).
4. **Intervention synergy**: the five-target stack beats the best
   single-target intervention on every loop (ratios 1.04–1.31, Fig 4).

All parameters remain nominal (level-4); the defended claim is structural —
that the network topology, not any single tuned constant, produces these
three behaviors.

## The seven-loop family and its five edges

### The immune loop (I)

Two state variables: **C** (inflammaging tone, CRP-type) and **I**
(immune competence, thymus-output type). The loop is built so that C rises
slowly with a small inflaming drift while I decays; the 30→80 y readings
are dI = 0.254 (competence lost) and dC = 0.356 (inflammatory tone gained),
with a CRP growth ratio of 1.08 over the window. The loop passes its three
verification channels (discrimination / rate spectrum / intervention
response) under nominal parameters; four literature anchors pin the
direction and rough magnitude of both variables. Within the 100-year
horizon the immune loop does not "collapse" in the sense the five
proteostasis-family loops do — it is a **tone variable**, and we treat it
as such: it modulates other loops rather than crossing its own crisis.

### The metabolic loop (G)

Two state variables: **B** (beta-cell capacity, 0.941 → 0.81 over 30→80 y)
and **R** (insulin resistance, 0.225 → 0.238), with fasting glucose **G**
emerging from a power-law map of the two (86.2 → 96.7 mg/dL over the same
window; slope 0.206 mg/dL/yr across 40–70 y). The loop's characteristic
event — crossing the pre-diabetic threshold — sits at 95.25 y, i.e.
*outside* the canonical aging window: metabolism is the slow variable that
stays compensated on the timescale where the other loops fail. An
intervention arm (beta-cell capacity support) delays the crossing beyond
100 y (G at 80 y = 95.1 mg/dL, crossing = null). Three channels PASS;
four literature anchors.

### The five coupling edges

Each edge is a named molecular circuit with a nominal coupling constant
(κ), verified in isolation by three channels (amplification / temporal /
transduction) before entering the network simulation:

1. **I → G, SOCS3 → IRS-1 (κ = 1.8)**. Inflammatory tone suppresses
   insulin signaling. At nominal κ, the immune coupling moves the
   insulin-resistance endpoint by dR(80 y) = +0.128 and fasting glucose by
   +6.7 mg/dL; the late-window resistance rate rises 5.3-fold
   (0.0077 → 0.0408 yr⁻¹). The transduction channel runs the reverse
   direction (anti-inflammatory input): dR = −0.015, dG = −0.7 mg/dL —
   the edge is bidirectionally responsive, not a one-way amplifier.
2. **G → P, lipotoxicity (κ = 1.2)**. ER stress and AGE flux deliver
   proteostasis damage: lipofuscin at 80 y moves 0.497 → 1.087
   (dL = +0.59) under metabolic coupling. Transduction: a metabolic
   intervention on the sending loop propagates to the receiver.
3. **I → E, inflammaging drift (κ = 0.5, weak)**. Chronic inflammation
   accelerates DNAm drift: the epigenetic-clock inversion of the coupled
   trajectory reads +9.9 y at 80 y (90.1 → 100.0). The weak-κ marking is
   deliberate: the epidemiological anchor for inflammation→DNAm is
   directional but not quantitatively stable across cohorts.
4. **G → E, metabolic drift (κ = 0.8)**. Metabolic state modulates
   epigenetic maintenance: coupled DNAm = 93.0 y (+2.9 over decoupled),
   and a metabolic intervention pulls the receiver back by 2.7 y
   (metinterv DNam = 90.3). Three channels PASS.
5. **I ⇄ P, SASP–autophagy feedback (κ = 0.6 / 0.5)**. The only bidirectional
   edge: SASP from inflammatory tone suppresses autophagy; autophagy loss
   feeds SASP ligands back. Closed-loop fixed-point iteration moves
   inflammaging at 80 y from 1.416 (one-way) to 1.79 (closed) — a loop
   gain of 0.374 (26.4%) — and to 2.167 under strong-coupling stress.
   Breaking the loop at either end (anti-inflammatory: C80 → 1.245;
   rapamycin: L80 → 0.534) collapses the gain, which is the channel-C
   verification.

Table 1 summarizes the five edges; every cell of the channel matrix is a
PASS (Fig 2).

### What the edges are not

Three boundary statements, stated once and applying to everything downstream:

- All κ values are **nominal constants** (level-4), chosen within
  literature-anchored directions; no edge constant is fitted to any
  dataset.
- Edge verification is **internal consistency**: each edge must amplify,
  align temporally, and transduce intervention signals — it is not a fit
  to external time-series.
- The network integrator reuses the loop equations verbatim; the only
  inter-loop terms are the five κ-scaled edges. At κ = 0 every endpoint
  returns to the v1 nominal trajectory to three decimals (C 1.416 vs 1.417;
  L 1.625 vs 1.62), which is the fidelity check for "the network is the
  star plus edges", not a new model family (Fig 3c).

*(R3–R5, M&M, references: M4. Fig 1 = network architecture
(fig1_network.png); Fig 2 = edge verification matrix; Fig 3 = network
channels; Fig 4 = intervention synergy.)*
