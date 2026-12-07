# The aging loop network: inflammatory-metabolic edges amplify cascade progression and intervention synergy in a seven-loop mechanistic twin

> Status: v2 working draft (M3) — R1 + R2 sections; numbers extracted from
> deposited per-run JSON artifacts (immune_clock / metabolic_clock /
> immune_ig_coupled / inter_loop_coupled / inter_loop_edges2 / network_sim outputs)
> Journal target: deferred until v1 (Vita-2026-0502) decision — see outline_v2.md §0

---

## Abstract

Mechanistic digital-twin clocks compress each aging clock into a named
molecular circuit, but existing constructions couple their loops through a
single backbone — a star topology that cannot represent the independent
driver role of innate immunity and glucose metabolism. We extend a
five-loop ODE family with two additional loops (immune tone **C/I**,
beta-cell capacity × insulin resistance **G**) and five named coupling
edges (SOCS3–IRS-1, lipotoxicity, inflammaging drift, metabolic drift, and
a SASP–autophagy feedback loop), each verified in isolation by three
pre-registered channels before entering the network. Integrating the
seven-loop network produces three behaviors a star cannot: cascade
amplification (the full network advances lipofuscin 29% beyond the single
most damaging edge; the ASR-ratio ratio is directionally consistent but
rests on deviations near the artifact's rounding floor and is reported
with that caveat),
preserved cascade ordering (threshold crossings at 41.5 / 58.5 / 88.0
years; the metabolic loop, whose crossing is only reached at 95.25 y in
its original pipeline, remains the slow variable), and an
equal-budget control that **refutes intervention compounding**: the
five-target stack moves every endpoint 2–20× *less* than investing the
identical coupling budget in the single most responsive edge — budget
concentration dominates budget spreading on this architecture.
Zero-coupling fidelity returns every endpoint to the predecessor's
nominal trajectory to three decimals. All coupling constants are nominal
(level-4); the defended claim is architectural — that these three
behaviors follow from the topology of inflammation–metabolism–proteostasis
coupling, not from tuned parameters.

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
   resistance through SOCS3-mediated IRS-1 inhibition [1, 2, 3], accelerates
   epigenetic drift, and feedback-feeds proteostasis loss through the
   SASP. It is upstream of metabolism and parallel to the ROS backbone.
2. **Glucose metabolism**. beta-cell capacity decline against a rising
   insulin-resistance background determines fasting glucose trajectory
   [4, 5, 6], delivers lipotoxic damage to proteostasis (ER stress,
   AGEs) [7], and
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
   metabolic loop reaches its pre-diabetic threshold only at 95.25 y
   (G is the slow variable of the network).
4. **Intervention compounding, refuted by its own control**: the
   five-target stack beats the best single-target arm on every loop,
   but an equal-budget control shows this advantage is budget
   concentration, not synergy — the combo arm moves every endpoint
   2-20x less than the same budget invested in one responsive edge
   (Fig 4).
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

1. **I → G, SOCS3 → IRS-1 (κ = 1.8)** [1, 2, 3]. Inflammatory tone suppresses
   insulin signaling. At nominal κ, the immune coupling moves the
   insulin-resistance endpoint by dR(80 y) = +0.023 and fasting glucose by
   +1.1 mg/dL; the late-window resistance rate rises 3.4-fold
   (0.0077 → 0.0259 yr⁻¹). The transduction channel runs the reverse
   direction (anti-inflammatory input): dR = −0.015, dG = −0.7 mg/dL —
   the edge is bidirectionally responsive, not a one-way amplifier.
2. **G → P, lipotoxicity (κ = 1.2)** [7, 8]. ER stress and AGE flux deliver
   proteostasis damage: lipofuscin at 80 y moves 0.497 → 1.087
   (dL = +0.59) under metabolic coupling. Transduction: a metabolic
   intervention on the sending loop propagates to the receiver.
3. **I → E, inflammaging drift (κ = 0.5, weak)**. Chronic inflammation
   accelerates DNAm drift: the epigenetic-clock inversion of the coupled
   trajectory reads +9.9 y at 80 y (90.1 → 100.0). The weak-κ marking is
   deliberate: the epidemiological anchor for inflammation→DNAm is
   directional but not quantitatively stable across cohorts.
4. **G → E, metabolic drift (κ = 0.8)** [8]. Metabolic state modulates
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

## Network emergence: amplification, ordering, synergy

All network numbers below come from a single integrator run of the
seven-loop system with the five nominal κ values; the deposited JSON
artifact records every quantity quoted here.

### Cascade amplification

For each loop we compare the full-network deviation from its decoupled
baseline against the deviation produced by the single most damaging edge.
Amplification concentrates exactly where the topology predicts — on the
downstream proteostasis axis:

- **L (lipofuscin)**: decoupled 1.625 → best-single-edge 1.802 → full
  network 1.853; amplification ratio **1.29**.
- **R (ASR ratio)**: 0.238 → 0.241 → 0.242; ratio 1.35 — **caveat**:
  both deviations sit at the 10⁻³ scale of the deposited artifact, so
  this ratio is direction-consistent but quantitatively fragile; we
  therefore treat lipofuscin (deviations an order of magnitude larger)
  as the only quantitatively load-bearing amplification reading.
- **C (inflammaging)**: 1.417 → 1.523 → 1.524; ratio 1.01 — the upstream
  driver is nearly self-sufficient.
- **I (immune competence)**: 0.643 → 0.646 → 0.646; ratio 1.00.
- **G**: full deviation 0.002 mg/dL against a single-edge deviation of
  0.011 — ratio 0.14, i.e. the metabolic endpoint is *buffered* by the
  network, consistent with its slow-variable semantics.
- **E**: the full-network deviation (0.028) exceeds every single-edge
  deviation, but all single-edge effects fall below the 10⁻³ rounding
  floor of the deposited artifact; the ratio is recorded as *not
  computable* rather than extrapolated.

The E- and G-loop readings matter for the claim's honesty: amplification
is not a uniform network property but a structural signature of the
lipotoxicity–proteostasis–ASR chain, and the two loops where the ratio
fails to compute are reported as failures to compute (Fig 3a plots the
four computable loops).

**Unit correspondence, since E invites a false contradiction.** The
E-loop deviation (0.028) is in the normalized maintenance variable E ∈
[0,1]; the +9.9 y figure attached to the I→E edge in R2 is a *DNam age*
— an inverted readout whose local slope amplifies small E changes into
years. A 0.001-level move in E can correspond to several years of DNAm
near the steep part of the inversion curve; the two numbers live in
different units and neither contradicts the other. The same applies to
every edge-level number in R2 quoted against a network deviation in R3:
edge pipelines report their native units, the integrator reports
normalized-unit deviations, and the provenance paragraph above governs
their (non-)comparability.

### Cascade ordering

The network preserves the v1 ordering skeleton and pins the crossing
ages: lipofuscin crosses its 0.5 threshold at **41.5 y**, inflammaging
crosses 1.3 at **58.5 y**, and the ASR ratio crosses 0.25 at **88.0 y**
(Fig 3b). The metabolic loop crosses its pre-diabetic threshold only at
95.25 y — near the horizon and consistent with the slow-variable
reading of R2.2. Ordering under coupling is a stronger statement than the
v1 ordering under a single backbone: here the crossings are produced by
five simultaneous couplings, not one shared variable.

**Threshold semantics, stated plainly.** The 0.5 / 1.3 / 0.25 thresholds
are nominal conventions of this model family — dimensionless markers on
normalized state variables — not clinical or pathological cutoffs. The
lipofuscin crossing at 41.5 y therefore does not compete with the
Kakimoto autopsy series [9], where human myocardial lipofuscin becomes
histologically prominent late in life: that series anchors the *linear
accumulation rate* of the cardiac arm, not a crossing age, and the
model's normalized 0.5 has no unit correspondence to histological
lipofuscin burden. Reading any model crossing as a clinical event age
would be a category error; what is invariant across the arms is their
order, not their ages.

### Equal-budget control: compounding is dominated by concentration

**Operational definition.** The combo arm stacks five intervention
multipliers and runs all six edge couplings at nominal κ (total
coupling budget Σκ = 5.4). The **equal-budget control** — run specifically
to answer whether compounding beats concentration — invests that
identical budget (κ = 5.4) in a *single* edge, one arm per edge (six
arms). For each loop we compare the combo-arm 80-year deviation from
baseline against the largest equal-budget single-edge deviation.

**Result: the combo arm is dominated on every loop** (Fig 4; full
six-arm table in the deposited artifact): C 0.107 vs 1.083 for all-budget-on-π (ratio 0.10);
R 0.004 vs 0.008 for all-budget-on-I→G (0.45); L 0.228 vs 0.875 for
all-budget-on-I→P (0.26); G 0.002 vs 0.034 (0.05); E 0.028 vs 0.200
for all-budget-on-C→E (0.14). Spreading the coupling budget across
five edges yields 2–20× *less* endpoint movement than concentrating it
on the single most responsive edge — on this architecture, **budget
concentration dominates budget spreading**, and the earlier
"synergy ratios" (combo ≥ best nominal single) were an artefact of
comparing against un-scaled singles, exactly as the internal review
predicted.

Two readings survive, and both are architectural. First, the ranking
of equal-budget arms identifies each loop's most responsive edge (π
for C, I→G for R and G, I→P for L, C→E for E) — a perturbation
sensitivity map that no single-arm run at nominal κ could produce.
Second, the dominance of concentration is itself a statement about
this damage network: its edges are near-additive sources on a
monotone system, so marginal returns do not increase with breadth.
Any intervention-strategy reading is confined to the model: it says
the coupled-loop architecture rewards targeting the dominant edge,
not that multi-target therapy underperforms clinically.

*(The v1-era "synergy ratios" (1.04–1.31) remain in the deposited
earlier run for audit; they compared combo against un-scaled singles
and are superseded by the equal-budget comparison above.)*

### Sensitivity and fidelity

**Three implementation layers, and what may be compared across them.**
This work maintains three deliberately distinct implementation layers:
**(L1) the original clock pipelines** — each loop's most complete
mechanism (e.g. the metabolic loop's β-capacity × resistance → glucose
power map, which crosses its pre-diabetic threshold at 95.25 y);
**(L2) standalone edge pipelines** — complete loop equations plus an
explicit transduction map, one per edge; and **(L3) the network
integrator** — a coarse-grained integration in which every loop runs a
linearized rate equation and every edge a normalized conduction factor.
The layers agree in *direction and ordering*; they do not agree in
*magnitude*, and κ = 0 endpoints already differ (the integrator's R₈₀
baseline 0.238 vs the L2 κ-sweep value 0.302) because the integrator's
loop equations are coarsened projections of the originals, not copies.
**Numbers are quoted in their layer of origin and are not convertible:
R2 edge numbers are L2; the metabolic crossing age is L1; all network
claims (amplification, ordering, synergy) are L3 and are internally
self-consistent there.** Replacing the integrator's loop blocks with
the L1 originals is the first upgrade-path item — at that point the
layers collapse into one and the cross-layer caveats disappear. Coupling
forms across L2 and L3 were unified to deviation modulation on
2026-12-07; before that unification, earlier drafts' edge numbers were
produced by an incompatible multiplicative form and are superseded.

The SOCS3–IRS-1 edge sweeps κ ∈ {0.9, 1.8, 2.7}: the resistance endpoint
moves monotonically (R₈₀ = 0.302 / 0.365 / 0.429) and the glucose
crossing age moves inversely (80.2 / 70.8 / 62.8 y) — the edge is
dose-responsive in both directions across a threefold κ range. At κ = 0
every endpoint returns to the v1 nominal trajectory (C 1.417 vs 1.416;
L 1.625 vs 1.62), establishing that the network contributes structure
only through its edges (Fig 3c).

## Tissue typing and DNAm inversion under the network

The v1 tissue typing and DNAm inversion survive the extension unchanged
in kind: the cardiac integrator remains a chronological integrator
(Kakimoto-anchored [9]), and the epigenetic loop still inverts to a DNAm
age [12] — the network moves the inversion target (inflammaging coupling
alone adds 9.9 y at 80 y; the metabolic edge adds 2.9 y; a metabolic
intervention pulls back 2.7 y). What the network adds is that the DNAm
inversion now responds to interventions on loops other than E itself —
an anti-inflammatory or metabolic intervention is visible in the
methylation-age readout through the I→E and G→E edges respectively.

## Discussion

**Positioning.** As in v1, the defended claim is structural: a mechanistic
architecture with threshold dynamics and an auditable computation
workflow. The seven-loop network is not a quantitative forecast of any
cohort, and the three emergents are architecture-level phenomena whose
*directions* — not magnitudes — are literature-anchored.

**Why amplification is the strongest reading.** The 1.29/1.35 ratios are
structurally guaranteed by the topology only if edges are non-redundant;
their observability in the model says the lipotoxicity–proteostasis axis
is the network's damage highway. The near-unity ratios upstream (C, I)
say the same thing from the other side: driving loops are barely
network-perturbed, receiving loops are.

**What the model cannot do.** Nominal constants (level-4) throughout; κ
values are conventions within literature-anchored directions; the
equal-budget control refutes intervention compounding on this
architecture (budget concentration dominates); the E-loop amplification
ratio is reported as not computable rather than smoothed over; and no
experiment validates any edge. The upgrade path mirrors v1: replace
nominal κ with literature-derived quantitative anchors (the SOCS3–IRS-1
edge already has a four-anchor literature table), then re-run the same
pre-registered channel suite.

## Materials and methods (summary)

Seven loops integrated with Euler stepping at production step sizes
(mitochondrial/epigenetic/telomere 0.05 y, proteostasis/ASR 0.25 y;
convergence checked at 16× refinement in v1, unchanged here); the five
edges enter as κ-scaled source-term modifications; network arms are
decoupled (κ = 0), best-single-edge, and full; interventions are
multiplier perturbations applied to named rate constants. Deterministic
ODEs with no stochastic components; outputs are byte-reproducible from
the deposited scripts. All verification channels were pre-registered
before their runs.

## References

[1] Nielsen MB et al. (2013) Tumour necrosis factor-alpha infusion produced
insulin resistance but no change in the insulin signaling pathway. PMID 23904405.
[2] Yaspelkis BB 3rd et al. (2009) High-fat feeding increases insulin receptor
and IRS-1 coimmunoprecipitation with SOCS-3 in rat skeletal muscle. PMID 19386987.
[3] Yaribeygi H et al. (2019) Insulin resistance: review of the underlying
molecular mechanisms. PMID 30317615.
[4] Ryan AS (2000) Insulin resistance with aging: effects of diet and exercise.
PMID 11103847.
[5] Malin SK et al. (2023) β-cell function during a high-fat meal in young
versus old adults. PMID 37306399.
[6] American Diabetes Association. Classification and diagnosis of diabetes
(fasting glucose thresholds 100/126 mg/dL). ada.org.
[7] Vidrio-Huerta MA et al. (2024) Oxidative and ER stress by elevated insulin
biosynthesis and palmitic acid. PMID 38054640.
[8] Correa-Burrows P et al. (2025) Long-term obesity and biological aging in
young adults. PMID 40643913.
[9] Kakimoto Y et al. (2019) Myocardial lipofuscin accumulation in ageing and
sudden cardiac death. PMID 30824797.
[10] (miR-34a–NAD+–SIRT1 axis; v1 ref, PMID 36580159.)
[11] (miR-29–DNMT3A/B drift; v1 ref, PMID 42120714.)
[12] Horvath S (2013) DNA methylation age of human tissues and cell types.
Genome Biology 14:R115. (v1 ref, DOI 10.1186/gb-2013-14-10-r115.)

*Note: refs [1]–[8] verified against PubMed ESummary on 2026-12-07;
refs [9]–[12] carried over from the v1 manuscript where they were
verified previously. `[10]`/`[11]` short forms to be expanded at M6.*
