# The aging loop network: inflammatory-metabolic edges amplify cascade progression in a seven-loop mechanistic twin

**Jiao Genlin^1^**

^1^ Independent Researcher (formerly Shenzhen Fairy Lake Botanical Garden, retired)

Corresponding author: Jiao Genlin, jiaogenlin@szbg.ac.cn

## Abstract
Mechanistic digital-twin clocks compress each aging clock into a named
molecular circuit, but existing constructions couple their loops through
a single backbone — a star topology that cannot represent the independent
driver role of innate immunity and glucose metabolism. We extend a
five-loop ODE family with two additional loops (immune tone C/I,
beta-cell capacity × insulin resistance G) and five named coupling edges
(SOCS3–IRS-1, lipotoxicity, inflammaging drift, metabolic drift, and a
SASP–autophagy feedback loop), each verified in isolation by three
pre-registered channels before entering the network. The integrated
network is compared against two controls run under the identical
pipeline: the decoupled arm (the v1 star re-implemented: same clocks,
same ROS backbone, no inter-loop edges) and a no-feedback arm (same
budget, coupling cycle removed). Three behaviors that neither control
expresses: (i) cascade amplification localized to the feedback pathway —
full-network deviations exceed nominal single-edge deviations by
4.4–6.6×, and the no-feedback control collapses every deviation by
62–100%; (ii) cascade ordering with same-layer self-verification —
crossings run L→C→R→G at 32.8 → 37.5 → 51.5 → 82.2 years, the decoupled
baseline is bitwise-identical to the original clocks at the verified
endpoints, and the network advances the glucose crossing from 95.5 to
82.2 years; and (iii) topology-dependent intervention compounding —
equal-budget outcomes are routed by the feedback structure rather than
by a generic rule (quantified in the Results).
All coupling constants are nominal (level-4); the defended claim is
architectural: these behaviors follow from the topology of
inflammation–metabolism–proteostasis coupling, not from tuned parameters.

## 1. Introduction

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
   resistance — in vivo inflammatory input produces insulin resistance
   [1], with SOCS3-mediated IRS-1 inhibition as the mechanism-level anchor
   [2, 3] — accelerates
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
question narrowly and pre-register three candidate behaviors:

1. **Cascade amplification** — how much more does the full five-edge
   network damage each loop than the single most damaging edge? In a
   monotone same-sign system the full-network deviation cannot fall below
   the best single-edge deviation (that is additivity, not emergence), so
   the informative quantity is the *ratio*: it measures the indirect,
   feedback-mediated contribution on top of direct edge action.
2. **Cascade ordering** — do the threshold crossings of the network remain
   ordered, and where do the crossing ages move relative to the
   decoupled baseline?
3. **Intervention compounding** — does a five-target intervention stack
   outperform the best *equal-budget* single-edge investment, and is any
   such advantage generic or routed by the network topology?

Our claims, in decreasing order of strength:

1. **Per-edge verification** (independent runs, three channels each):
   all five edges pass amplification / temporal / transduction channels
   under nominal coupling constants (Fig 2).
2. **Cascade amplification** (architecture-level, literature-anchored
   direction, equal-budget basis): the five-edge allocation moves the
   feedback-pathway loops 1.33–1.49× further than the best single-edge
   use of the same budget (R 1.49, G 1.46, L 1.33), while directly-driven
   loops are not amplified (E 0.84; C concentration-dominated
   qualitatively — its only input edge is starved by any spread, though
   the precise ratio at κ = 5.4 sits in the extrapolation regime);
   against nominal-κ single
   edges the mixed ratios reach 4.4–6.6× (Fig 3a) — amplification
   localizes to the feedback pathway (SASP–autophagy and lipotoxicity
   loops that keep the coupling multipliers elevated, and whose amplified
   sources then feed E through both of its input edges), with the
   upstream drivers near-neutral (C 1.00, I 1.04).
3. **Cascade ordering**: threshold crossings remain ordered —
   L>0.5 at 32.8 y → C>1.3 at 37.5 y → R>0.25 at 51.5 y → G>100 at
   82.2 y — and the ordering is now same-layer self-verifying: the
   decoupled baseline reproduces every original clock trajectory bitwise
   at the verified endpoints, and the network itself advances the crossings (glucose 95.5 → 82.2 y,
   inflammaging 54.2 → 37.5 y, insulin resistance from no-crossing to
   51.5 y).
4. **Intervention compounding is topology-dependent**: the five-target
   stack beats the best equal-budget single edge by only 1.33–1.49× on
   the feedback-amplified loops (R, G, L) and loses to concentration on
   the directly-driven loops (E 0.84×, C qualitatively) — mild,
   sub-multiplicative,
   and routed by the feedback structure rather than a generic synergy or a
   generic concentration bonus (Fig 4). We state the design trade
   explicitly: the equal-budget basis buys attribution clarity (topology
   vs budget) at the cost of running single edges outside their verified
   κ range — within the verified range only the budget-mixed nominal
   comparison exists, and the trade is disclosed rather than hidden.
All parameters remain nominal (level-4); the defended claim is structural —
that the network topology, not any single tuned constant, produces these
three behaviors.

## 2. Materials and methods

The network is a segmented co-simulation of the six original clock
pipelines: each loop is advanced by its own production integrator
(mitochondrial/epigenetic/telomere/proteostasis internal step 0.05 y;
immune/metabolic native grid 0.25 y) in 0.25-year operator-splitting
segments; the five edges enter as κ-scaled source-term modifications
injected through each clock module's external modulation hooks
(deviation modulation, multiplier = 1 + κ·max(0, X/X₃₀ − 1), with X₃₀
the same-arm decoupled 30-year reference; the max(0,·) clamp confines
edges to damage semantics — no negative source terms). The clock
modules' hook and explicit-step parameters are fully backward-compatible
(mod = None reproduces pre-rewrite trajectories bit-for-bit; verified
against the deposited pre-rewrite outputs). Segment boundaries preserve
the original clocks' floating-point time-accumulation path so that the
network's κ = 0 trajectory matches the standalone clocks bitwise at
the checked endpoints.
Network arms are decoupled (κ = 0), six single-edge arms (one per edge,
with I→P and P→I additionally combined as the I–P feedback pair; the
I–P pair sums to κ = 1.1, disclosed as distinct from the true single-edge
arms), full
(Σκ = 5.4), four intervention arms, six equal-budget arms
(single edge at κ = 5.4), and a zero-feedback control (full minus P→I). Interventions map to native mechanisms
(NMN+exercise: the mitochondrial clock's own NMN/exercise mode plus
SASP-source ×0.45; metformin: R-source ×0.75; rapamycin: the proteostasis
pipeline's native rapamycin mode; the ×0.45/×0.75 multipliers are the
nominal perturbation presets carried over from v1's intervention arms —
level-4 conventions, not calibrated doses). Deterministic ODEs with no stochastic
components; outputs are byte-reproducible from the deposited scripts.
All verification channels were pre-registered before their runs.

**Operator-splitting error, quantified.** The 0.25-year coupling segment
is the production choice because it is the only segment length at which
the κ = 0 bitwise anchor holds (each clock keeps its native stepping
convention). Refining the coupling segment to 0.05 y (with the metabolic
sub-step count rescaled to preserve each clock's internal time
semantics) changes the 80-year endpoint deviations of C/L/R/G/E by
4–14%, and changes the immune deviation qualitatively (0.037 → 0.351):
the immune clock's native convention advances one internal step per
coupling segment, so I's effective time pace is intrinsically coupled to
the segment length, and I — which carries no ratio claim — is the one
variable whose coupled magnitude is segment-convention-dependent. The
*ratio* quantities are robust to the refinement: full/best-single for R
moves 4.46 → 4.41 and for G 4.40 → 4.35, and the equal-budget ratio
moves 1.49 → 1.47 (R) and 1.46 → 1.45 (G) — the numerator and denominator
share the splitting error to first order. Endpoint deviations should
accordingly be read with a 5–15% splitting-error band. The claims we
defend were re-verified at the refined segment in a full-chain rerun —
the refined full arm runs I under the refined convention, so any
distortion of I as a source node (I→G, I→P) propagates through the same
coupling graph into the downstream quantities before the comparison is
made. Every ratio survives: full/best-single moves 4.46 → 4.41 (R),
4.40 → 4.35 (G), 6.56 → 6.36 (E), 1.01 → 1.01 (C) — a maximum shift of
3.5% — and the equal-budget ratio moves 1.49 → 1.47
(R) and 1.46 → 1.45 (G). The glucose crossing moves 82.2 → 81.3 y and
the no-feedback control crossing 91.5 → 91.1 y; the C/I zero-feedback
identity (exactly zero) holds at both segment lengths because it is
structural, not numerical. I's absolute deviation is a function of the
segment convention, and I therefore enters no ratio, crossing, or
attribution claim anywhere in this paper.

**Why I's sensitivity cannot propagate (structural, not just empirical).**
A naming note first, because it matters here: in the edge labels, the
prefix "I" denotes the immune-*system inflammation pathway*, whose state
carrier is C — a historical abbreviation, not a reference to the immune
*competence* variable I. In the implementation, every one of the five
edge multipliers reads Cₙ, Rₙ, or Lₙ (e.g. the edge labelled I→G
computes 1 + κ·max(0, Cₙ − 1): SOCS3 signaling is carried by the
inflammation variable). The state variable I — immune competence —
enters no edge multiplier anywhere in the coupling graph, and it also
does not feed back into C within the immune loop: the inflammation
equation is dC = k_sasp·S(t) − k_clear·(C − C_base), whose terms depend
only on ROS — no I term exists. I is therefore a pure receiver inside
its own loop (decaying through the α·C thymic term); the edge labelled
P→I feeds C, not I I's segment-convention sensitivity therefore has no
channel by which it could reach any downstream variable — the
full-chain rerun above (whose refined arm runs I under the refined
convention) verifies this empirically (ratios move ≤ 3.5%), and the
multiplier graph explains why it must. The receiving variable C — the multiplier source for three edges — is
itself advanced by the immune clock one internal step per coupling
segment, so its absolute trajectory is segment-convention-dependent too:
at the refined segment C's deviation moves 0.579 → 0.606 (+4.7%, inside
the reported band). That movement is included in every refined-ratio
check above (the ratios are computed from refined arms on both sides),
so C's pacing dependence is propagated through the coupling graph and
absorbed before the ratios are compared. The orderings and the topology
attribution are stable across the refinement.

![Figure 3](figures_v2/fig3_network_channels.png)


## 3. Results: the seven-loop family and its five edges

The network's loops, its five coupling edges, and the ROS backbone are
shown in Fig 1.

![Figure 1](figures_v2/fig1_network.png)

### 3.1. The immune loop (I)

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

### 3.2. The metabolic loop (G)

Two state variables: **B** (beta-cell capacity, 0.941 → 0.81 over 30→80 y)
and **R** (insulin resistance, 0.225 → 0.238), with fasting glucose **G**
emerging from a power-law map of the two (86.2 → 96.7 mg/dL over the same
window; slope 0.206 mg/dL/yr across 40–70 y). The loop's characteristic
event — crossing the pre-diabetic threshold — sits at 95.25 y (the
clock's own analytic ROS backbone; under the network's mtqc-derived ROS
backbone the decoupled crossing is 95.5 y), i.e.
*outside* the canonical aging window: metabolism is the slow variable that
stays compensated on the timescale where the other loops fail. An
intervention arm (beta-cell capacity support) delays the crossing beyond
100 y (G at 80 y = 95.1 mg/dL, crossing = null). Three channels PASS;
four literature anchors.

### 3.3. The five coupling edges

Each edge is a named molecular circuit with a nominal coupling constant
(κ), verified in isolation by three channels (amplification / temporal /
transduction) before entering the network simulation:

1. **I → G, SOCS3 → IRS-1 (κ = 1.8)** [1, 2, 3]. Inflammatory tone
   suppresses insulin signaling — in vivo grounding from inflammatory-input
   infusion experiments [1] (whose non-classical pathway reading is why the
   mechanism anchor is carried separately), mechanism from SOCS3–IRS-1
   co-immunoprecipitation [2], reviewed in [3]. At nominal κ, the immune coupling moves the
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

The five edges are summarized in the channel matrix of Fig 2; every
cell is a PASS.

![Figure 2](figures_v2/fig2_edge_matrix.png)

### 3.4. What the edges are not

Three boundary statements, stated once and applying to everything downstream:

- All κ values are **nominal constants** (level-4), chosen within
  literature-anchored directions; no edge constant is fitted to any
  dataset.
- Edge verification is **internal consistency**: each edge must amplify,
  align temporally, and transduce intervention signals — it is not a fit
  to external time-series.
- The network integrator reuses the loop pipelines verbatim; the only
  inter-loop terms are the five κ-scaled edges. At κ = 0, under the same
  ROS backbone, every state variable of the network is **bitwise
  identical** to its original clock at the checked endpoints (ages 30 and
  80; max |net − ref| = 0.0; Fig 3c) — the fidelity check for "the
  network is the star plus edges",
  not a new model family. (Numbers quoted from the clocks' own standalone
  mains, e.g. the metabolic crossing at 95.25 y, use the clocks' analytic
  ROS backbone; the network's decoupled arm under the mtqc-derived
  backbone reproduces every trajectory bitwise and shifts that crossing
  to 95.5 y for that input reason only.)

## 4. Results: network behavior — amplification, ordering, and budget allocation

**Implementation and provenance.** All network numbers below come from
the L1 segmented co-simulation: every loop is integrated by its *original
clock pipeline* (immune, metabolic, proteostasis, epigenetic; ROS backbone
from the mitochondrial-QC clock; telomere as an edge-free downstream
readout), advanced in 0.25-year operator-splitting segments with each
edge entering as a κ-scaled source-term modification through the clock
modules' external modulation hooks. The κ = 0 endpoint of this integrator
is *bitwise identical* to the original clocks in all seven state
variables at the verified endpoints (channel F below) — the network and the clocks now share
one numeric layer, and no cross-layer conversion caveat applies to any
number in this section. All quantities are exact arithmetic on one
deterministic run (no sampling error); the deposited JSON artifact
records every value quoted here.

### 4.1. Cascade amplification

For each loop we compare the full-network deviation from its decoupled
baseline (at age 80) against the largest deviation produced by any
single-edge arm — six arms covering all five edges (the I→P and P→I arms
are run both separately and as the I–P feedback pair, since opening
either alone half-arms a feedback loop). The best-single-edge
*denominators* use the five true single-edge arms only; the I–P pair
(Σκ = 1.1) is reported as supplementary information and excluded from
the ratio denominator, since it is two edges rather than one. Because all five edges scale same-sign damage sources on a
monotone system, full ≥ best-single is an algebraic necessity; the ratio
is reported as a *measure of the feedback-mediated contribution*, not as
an emergent property. Amplification localizes on the feedback pathway:

- **L (lipofuscin)**: decoupled 1.490 → best-single-edge deviation 0.037 →
  full-network deviation 0.220 (endpoint 1.710); ratio **5.96**.
- **R (insulin resistance)**: decoupled 0.239 → single-edge 0.013 → full
  0.056 (endpoint 0.295); ratio **4.46**.
- **G (fasting glucose)**: decoupled 96.74 mg/dL → single-edge 0.61 → full
  2.69 (endpoint 99.4); ratio **4.40**.
- **C (inflammaging)**: decoupled 1.381 → single-edge 0.576 → full 0.579
  (endpoint 1.960); ratio **1.01** — the upstream driver is nearly
  self-sufficient: its own network deviation is dominated by the direct
  SASP feedback edge (P→I), with feedback-on-feedback contributing
  almost nothing beyond the best single edge.
- **I (immune competence)**: 0.642 → 0.035 → 0.037; ratio **1.05**.
- **E (epigenetic maintenance)**: decoupled 0.438 → best single-edge 0.017
  (only its two input edges C→E and G→E produce non-zero single-arm
  deviations, 0.017 and 0.008) → full 0.113; ratio **6.56** —
  the largest in the family, and structurally legible: E is the
  convergence point of two input edges whose source variables (C, R/G)
  are themselves amplified on the feedback pathway, so both inputs
  arrive enlarged. Caution: the denominator (0.017) sits at the edge of
  the splitting-error band, so 6.56 should be read as "several-fold",
  not as a precise multiple.

The C reading carries the interpretation: amplification is not a uniform
network property but a structural signature of the two feedback loops
(SASP–autophagy and lipotoxicity), which keep the coupling multipliers
elevated and let each unit of direct edge action recruit further damage
downstream. On loops without a feedback path into their own deviation
(C itself), the ratio collapses to unity; at the convergence point of
amplified inputs (E), it peaks.

**Two accounting bases, stated separately.** The ratios above compare the
full network (Σκ = 5.4 spread over five edges) against single-edge arms
run at their *nominal* κ (0.5–1.8) — they therefore mix a budget factor
with a topology factor. In the near-linear regime the decomposition is
explicit: the nominal ratios for R and G (4.46, 4.40) equal the budget
factor (5.4/1.8 = 3.0) times the equal-budget topology ratio (1.49,
1.46) to within 0.2–0.5% (4.47, 4.38). L and E sit in the nonlinear
regime and deviate from the product form by 18% (nominal 5.37 vs product
6.53) and 27% (6.65 vs 9.07) respectively — their feedback or saturation
is already active at nominal κ. The topology-only quantity is therefore the
*equal-budget ratio* (R 1.49, G 1.46, L 1.33 on the feedback pathway;
E 0.84 on directly-driven loops, C concentration-dominated
qualitatively — next subsection), and the
amplification claim we defend is carried by that basis; the nominal
basis is retained for completeness with its budget factor disclosed.

**Zero-feedback control (the controlled topology null).** Because a
ratio comparing "six edges" against "one edge" could in principle
reflect edge count rather than feedback structure — and because the
decoupled arm, having no inter-loop edges at all, is the re-implemented
v1 star rather than a coupled control — the controlled topology
null-hypothesis is a *same-budget, coupled, acyclic* arm: the full
network with P→I removed (κ_π = 0), which leaves the remaining four
edges coupled and forming a directed acyclic graph — no cycle, same edge
family, same nominal constants. The endpoint
deviations collapse to direct-effect level: C and I return *exactly* to
baseline (P→I is their only input edge), R 0.056 → 0.013 (−77%), G
2.69 → 0.61 mg/dL (−77%), L 0.220 → 0.084 (−62%), E 0.113 → 0.035
(−69%); the glucose crossing falls back from 82.2 to 91.5 y (decoupled
95.5) and the resistance crossing from 51.5 to 77.5 y. The amplification
readings are therefore attributable to the feedback cycle, not to the
number of concurrent edges — and the asymmetry of the intervention is
itself the point: removing ~9% of the coupling budget erases 62–100% of
every deviation, which is what a bottleneck edge looks like in a causal
graph.

**Unit correspondence, since E invites a false contradiction.** The
E-loop deviation (0.113) is in the normalized maintenance variable
E ∈ [0,1]; the +9.9 y figure attached to the I→E edge in R2 is a *DNam
age* — an inverted readout whose local slope amplifies small E changes
into years, and one produced by the standalone L2 edge pipeline rather
than the network integrator. A 0.001-level move in E can correspond to
several years of DNAm near the steep part of the inversion curve; the two
numbers live in different units and different pipelines, and neither
contradicts the other.

### 4.2. Cascade ordering

The network preserves the ordering skeleton and pins the crossing ages,
now with a same-layer control arm: in the decoupled baseline the
crossings are L>0.5 at 32.8 y, C>1.3 at 54.2 y, G>100 at 95.5 y, and R
never crosses 0.25; under the full network they become **L 32.8 → C 37.5
→ R 51.5 → G 82.2** (Fig 3b). The decoupled glucose crossing (95.5 y)
equals the original metabolic clock's own standalone crossing — the same
number produced by the same pipeline, which is precisely what the κ = 0
bitwise fidelity (at the verified endpoints) guarantees — so the network's advancement of that
crossing to 82.2 y (−13.3 y), of inflammaging from 54.2 to 37.5 y
(−16.7 y), and of insulin resistance from no-crossing to 51.5 y are all
same-layer quantities: coupling, not re-implementation, moves them. The
lipofuscin crossing is unchanged (32.8 y in both arms): the network's L
deviation accumulates mostly after age 50, past the early threshold.

**Threshold semantics, stated plainly.** The 0.5 / 1.3 / 0.25 thresholds
are nominal conventions of this model family — dimensionless markers on
normalized state variables — not clinical or pathological cutoffs. The
lipofuscin crossing at 32.8 y therefore does not compete with the
Kakimoto autopsy series [9], where human myocardial lipofuscin becomes
histologically prominent late in life: that series anchors the *linear
accumulation rate* of the cardiac arm, not a crossing age, and the
model's normalized 0.5 has no unit correspondence to histological
lipofuscin burden. Reading any model crossing as a clinical event age
would be a category error; what is invariant across the arms is their
order, not their ages.

### 4.3. Equal-budget control: compounding is dominated by concentration

**Operational definition.** The combo arm stacks five intervention
multipliers and runs all six edge couplings at nominal κ (total
coupling budget Σκ = 5.4). The **equal-budget control** — run specifically
to answer whether compounding beats concentration — invests that
identical budget (κ = 5.4) in a *single* edge, one arm per edge (six
arms). "Budget" here means the coupling-parameter sum Σκ, not an
effect-equivalent dose: the edge multipliers 1 + κ·max(0, X/X₃₀ − 1) are
state-dependent and nonlinear in κ, so the comparison contrasts
*allocation strategies* of the same parameter budget, not equal-effect
doses. The equal-budget arms push κ to 5.4, three to ten times the
nominal range (0.5–1.8) verified edge-by-edge, so their individual
magnitudes are extrapolations: the all-budget-on-P→I arm drives C to
~7.6, well outside any physiological reading, and that arm is used only
as a sensitivity-map entry, not as a predictable endpoint. The C-row
concentration win (0.09×) additionally has a calibration-robust
mechanism: C receives only one input edge (P→I), so any budget spread
over the other four edges dilutes C's only direct channel — a structural
statement that does not depend on the κ-scaling convention. For each loop we compare the combo-arm 80-year deviation from
baseline against the largest equal-budget single-edge deviation.

**Result: the allocation question is answered by the topology, not by a
generic rule** (Fig 4; full six-arm table in the deposited artifact).
On the three feedback-amplified loops the combo arm *beats* the best
equal-budget single edge — R 0.056 vs 0.038 for all-budget-on-I→G
(1.49×), G 2.69 vs 1.84 (1.46×), L 0.220 vs 0.166 for all-budget-on-G→P
(1.33×) — because the four non-target edges keep the source variables
elevated, which raises the deviation-modulation multipliers on the
target edge itself: the feedback pathway makes every unit of coupling
budget more effective. On the two directly-driven loops the combo arm
*loses* to concentration — C 0.579 vs 6.219 for all-budget-on-P→I
(0.09× — inside the extrapolation regime disclosed above, kept for the
sensitivity map rather than as a readable endpoint), E 0.113 vs 0.135
for all-budget-on-C→E (0.84×) — because
spreading the budget starves the one edge that acts on those loops.

![Figure 4](figures_v2/fig4_equal_budget.png)

Both effects are mild (≤ 1.5×, sub-multiplicative); nothing here
rehabilitates the earlier "synergy ratios", which compared combo against
un-scaled singles and were an artefact of that design, exactly as the
internal review predicted.

Two readings survive, and both are architectural. First, the ranking
of equal-budget arms identifies each loop's most responsive edge (P→I
for C, I→G for R and G, G→P for L, C→E for E) — a perturbation
sensitivity map that no single-arm run at nominal κ could produce.
Second, the sign of the combo-vs-concentration comparison is itself a
statement about this damage network: where a loop sits downstream of a
feedback cycle, spreading budget amplifies the direct edge; where it is
fed by a single dominant edge, concentration wins. Any
intervention-strategy reading is confined to the model: it says the
coupled-loop architecture routes budget by topology, not that multi-target
therapy outperforms or underperforms clinically.

*(The v1-era "synergy ratios" (1.04–1.31) remain in the deposited
earlier run for audit; they compared combo against un-scaled singles
and are superseded by the equal-budget comparison above.)*

### 4.4. Sensitivity and fidelity

**Implementation layers after the rewrite, and what may be compared.**
This work now maintains **two** implementation layers. **(L1)** comprises
the original clock pipelines *and* the network integrator built directly
on top of them: after the present rewrite (replacing an earlier
coarse-grained integrator whose linearized loop equations disagreed with
the originals at κ = 0 — that integrator, and the three-layer caveat
system it forced, are retired), every loop in the network runs its
original clock pipeline and the network's κ = 0 baseline is bitwise
identical to the clocks. **(L2)** comprises the standalone edge
pipelines — complete loop equations plus an explicit transduction map,
one per edge — which remain the venue for edge-level dose-response and
DNam-inversion numbers. All network claims (amplification, ordering,
budget allocation) are L1 and internally self-consistent there; R2 edge
numbers and the κ sweep below are L2, quoted in their layer of origin.
The one remaining cross-layer comparison in this paper — the L2 κ sweep
against the L1 network's equal-budget I→G arm — is semantically aligned
(deviations measured against the same 30-year reference) but is reported
as corroboration of *direction and dose response*, not as a magnitude
identity. Coupling forms across L1 and L2 were unified to deviation
modulation on 2026-12-07; earlier drafts' edge numbers produced by an
incompatible multiplicative form are superseded.

The SOCS3–IRS-1 edge sweeps κ ∈ {0.9, 1.8, 2.7} in its L2 pipeline: the
resistance endpoint moves monotonically (R₈₀ = 0.302 / 0.365 / 0.429)
and the glucose crossing age moves inversely (80.2 / 70.8 / 62.8 y) —
the edge is dose-responsive in both directions across a threefold κ
range. The L1 network corroborates the direction: investing the full
equal budget in this same edge (κ = 5.4) produces the largest R and G
movements of any equal-budget arm (R +0.038, G +1.84 mg/dL at 80 y,
glucose 98.6 mg/dL with the pre-diabetic crossing advanced from 95.5 to
85.5 y), and no sign reversal anywhere in the sweep family. (The L2
sweep's 70.8 y at κ = 1.8 and the L1 arm's 85.5 y at κ = 5.4 must not be
read against each other: the two pipelines have different glucose
dynamics, and the corroboration claimed is directional only.)
At κ = 0 the network returns **every one of the seven state variables,
bitwise** to its original clock trajectory at the checked endpoints (max |net −
ref| = 0.0 at the checked endpoints; channel F in the deposited
artifact) — establishing that the network contributes structure only
through its edges (Fig 3c).

## 5. Results: tissue typing and DNAm inversion under the network

The v1 tissue typing and DNAm inversion survive the extension unchanged
in kind: the cardiac integrator remains a chronological integrator
(Kakimoto-anchored [9]), and the epigenetic loop still inverts to a DNAm
age [12]. The DNam figures quoted here (inflammaging coupling adds 9.9 y
at 80 y; the metabolic edge 2.9 y; a metabolic intervention pulls back
2.7 y) are L2 edge-pipeline readouts; at the network layer the same
property holds structurally — the E loop receives the C→E and G→E
edges, so an anti-inflammatory or metabolic intervention is visible in
the methylation-age readout through couplings that do not touch E
itself.

## 6. Discussion

**Positioning.** As in v1, the defended claim is structural: a mechanistic
architecture with threshold dynamics and an auditable computation
workflow. The seven-loop network is not a quantitative forecast of any
cohort, and the three behaviors are architecture-level phenomena whose
*directions* — not magnitudes — are literature-anchored.

**Why amplification is the strongest reading.** The 4.4–5.4× ratios on
the feedback pathway (L, R, G) measure how strongly the two feedback
loops (SASP–autophagy, lipotoxicity) recruit further damage once a
direct edge acts; full ≥ best-single is an algebraic necessity of
additivity, and the *ratio* — not its sign — is the informative
quantity. The near-unity ratios upstream (C 1.00, I 1.04) say the same
thing from the other side: driving loops are barely network-perturbed
beyond their own direct edge, receiving loops on the feedback pathway
are.

**What the model cannot do.** Nominal constants (level-4) throughout; κ
values are conventions within literature-anchored directions; the
equal-budget control makes intervention compounding topology-dependent
rather than generic (mild amplification on the feedback pathway,
concentration favored on directly-driven loops); the E-loop amplification
ratio, once the single-edge arms cover its input edges, turns out to be
the family maximum (6.56×, the dual-input convergence reading) — an
earlier draft had recorded it as not computable when those arms were
absent, and that honest absence is what motivated the six-arm design;
and no experiment validates any edge. The earlier upgrade-path
item "replace the integrator's loop blocks with the L1 originals" is
completed by this rewrite; the remaining path mirrors v1: replace
nominal κ with literature-derived quantitative anchors (the SOCS3–IRS-1
edge already has a four-anchor literature table), propagate interval
uncertainty over the κ priors (Latin-hypercube or Monte Carlo — absent
here, all ratios are single deterministic runs), then re-run the same
pre-registered channel suite. The equal-budget comparison, finally,
contrasts allocation strategies of a parameter budget; because the five
edges have different dose-response slopes, its ratios are not
dose-equivalent statements.

## Declaration of generative AI and AI-assisted technologies in the manuscript preparation process

During the preparation of this work the author used GLM-5.3-Flash (Zhipu AI) to
assist with code drafting and to run structured internal review passes on the
manuscript draft. After using this tool, the author reviewed and edited the
content as needed and takes full responsibility for the content of the
published article.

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
[10] Batiha GE, Al-Kuraishy HM, Al-Gareeb AI et al. (2023) SIRT1 pathway in
Parkinson's disease: a faraway snapshot but so close. Inflammopharmacology
31:37-56. PMID 36580159.
[11] Viglione A, Giannuzzi C, Putignano E et al. (2026) MicroRNA-29 acutely
regulates memory stability, expression of synaptic genes, and DNA methylation
in the mouse adult hippocampus. Cell Mol Life Sci 83:1. PMID 42120714.
[12] Horvath S (2013) DNA methylation age of human tissues and cell types.
Genome Biology 14:R115. DOI 10.1186/gb-2013-14-10-r115.

## Author contributions

G.J.: Conceptualization, Methodology, Software, Investigation, Formal
analysis, Data curation, Visualization, Writing – original draft, Writing –
review & editing.

## Competing interests

The author declares no competing interests.

## Data and code availability

All seven loop implementations (proteostasis, epigenetic, mitochondrial
QC, aging-senescence ratio, telomere, immune, metabolic), the coupling
edge pipelines, and the segmented network co-simulator are deposited
with the manuscript, together with the per-channel verification outputs
(one JSON artifact per channel run) and the figure-generation scripts.
The pipeline is deterministic and byte-reproducible; the κ = 0 fidelity
channel re-verifies the integrator against the original clocks on every
run. All code, per-run output artifacts, and figure scripts are publicly
available at https://github.com/genlinjiao/microline-aging-network.

## Figure legends

**Figure 1. The seven-loop aging network.** Six state-carrying loops
(immune C/I, metabolic B/R/G, proteostasis L, epigenetic E) driven by an
exogenous ROS backbone from the mitochondrial-QC clock, with telomere as
an edge-free downstream readout; the five coupling edges are drawn as
labelled arrows with their nominal κ values.

**Figure 2. Per-edge verification matrix.** Five edges (rows) × three
pre-registered channels (amplification, temporal, transduction;
columns): every cell is a PASS at nominal κ.

**Figure 3. Network behavior at age 80.** (a) Full-network deviation vs
best single-edge deviation per loop (equal-budget ratio for R/G/L on the
feedback pathway; E = dual-input convergence). (b) Threshold crossings
in the decoupled baseline (grey) versus the full network (colored): the
network advances every crossing. (c) κ = 0 fidelity: the decoupled
network and the original clocks are bitwise identical at the checked
endpoints.

**Figure 4. Equal-budget control.** For each loop, the five-edge combo
deviation (blue) against the best single-edge deviation at equal total
budget κ = 5.4 (orange, log scale). Feedback-pathway loops (R, G, L)
favor spreading; directly-driven loops (C, E) favor concentration.
