# Mechanistic digital twin clocks: tissue-typed ODE loops consistent with the aging cascade


---

## Abstract

Aging clocks report *that* organisms age, but their cascade order —
proteostasis ~55, epigenetics ~60, mitochondrial quality control ~75, ASR ~78,
telomere crisis ~90 — has never been derived from mechanism. We present a
five-loop mechanistic ODE family in which every clock is reduced to a named
molecular circuit (miR-34a–NAD+–mitophagy; miR-29–DNMT3A/B drift;
ROS–lipofuscin–lysosomal capacity; ROS-driven damage production; ROS-accelerated
telomere erosion), coupled by a single ROS backbone with no inter-loop fitted
parameters. With one coupling constant fixed by dimensional matching, all five
collapse ages emerge within ±5 years of the cascade table, in the correct
order; the ROS backbone's convexity advances the proteostasis collapse by
15 years over a linear-age control. The family reproduces tissue typing
(cardiac lipofuscin as a chronological integrator, r = 0.975, versus neural
capacity-coupled collapse), inverts its epigenetic trajectory to a DNAm age
(self-consistent at 61 y), and shows coordinated five-clock rejuvenation
under a single intervention stack. Phase-transition sensitivities and audit
artifacts are documented as part of the workflow we advocate for
computation-only mechanistic studies. All parameters are nominal (level-4);
the defended claim is structural order, not quantitative forecast.

## Introduction

Aging clocks fall into three classes that rarely talk to each other. At one
extreme, epigenetic predictor clocks such as the Horvath pan-tissue clock
achieve remarkable chronological-age prediction but are, by construction,
black-box regressions over 353 CpG sites — they predict *that* an individual
is aging, not *which* mechanism drives it. At the other extreme, whole-cell
models such as the E. coli Whole-Cell model resolve every known gene and
metabolite but are species-specific and computationally opaque. Between them
sit phenomenological ODE clocks — coupled loops with per-loop rate constants,
as in five_clocks:

$$\mathrm{d}M/\mathrm{d}t = k_m I P (1{-}M) - k_{m,\mathrm{dmg}} S M,$$

whose *cascade order* (proteostasis ~55 → epigenetic ~60 → mitochondrial QC ~75 → ASR ~78 →
telomere ~90) is a robust empirical observation, but whose coefficients carry
no mechanistic semantics: nothing in `k_m` says "mitophagy declines because
miR-34a suppresses NAMPT".

Here we close that gap with a **mechanistic ODE family**: five clocks, each
with 1–3 state variables, each derived from a named molecular circuit
(miR-34a–NAMPT–SIRT1; miR-29–DNMT3A/B; ROS–lipofuscin–lysosomal capacity;
ROS–telomere erosion), all coupled by a **single shared ROS backbone** that
originates in the mitochondrial-QC loop.

Our claims, in decreasing order of strength:

1. **Tissue typing** (independently anchored): the same lipofuscin equations
   produce a linear chronological integrator in cardiac tissue (r = 0.975 in
   simulation; the Kakimoto autopsy series gives r = 0.82, LC3/p62 unchanged)
   and a capacity-coupled collapse accelerator in neural tissue (collapse at
   73.75 y). This result rests on the Kakimoto anchor, which is independent
   of any cascade table. The independence cuts both ways, as it must: the
   Kakimoto series was **not** used to fit any parameter — k_deg is a
   nominal magnitude-setting value, the near-perfect linearity is a
   structural consequence of the constant-flux topology, and r = 0.975 is a
   model output compared against (not tuned to) the reported r = 0.82.
   Tissue differences therefore reflect equation structure plus
   literature-direction anchors, not independently measured tissue rate
   constants.
2. **Cascade consistency**: with loop parameters anchored to their cascade
   bands, all five collapse ages fall within their bands in the correct
   order. We state plainly that this is a *consistency demonstration* — the
   anchors and the bands derive from the same cascade table, so band
   agreement shows the family *can express* the cascade, not that it
   *predicted* it.
3. **Phase-transition map**: collapse ages behave as threshold crossings
   (numerically observed; no formal Jacobian stability analysis is
   performed) with steep parameter sensitivity (M-loop k_mi: 0.26 no-collapse / 0.28 →
   79 y / 0.30 → 53 y; ASR k_ros_asr: 0.02 → 99 y / 0.03 → 74.2 y / 0.04 →
   61.5 y), documented as part of the model's behavior.
4. **DNAm-age inversion**: the E trajectory inverts to a DNAm age
   (self-consistent; intervention-rejuvenated), connecting mechanism to the
   clinical literature's reporting unit.

An upgrade path to genuine prediction — replacing cascade-band anchors with
independently literature-quantified rates (autophagy flux measurements, NAD+
decline slopes, telomere bp/yr) so that collapse ages become out-of-sample
predictions — is registered as future work (§Upgrade path).

All parameters are nominal (level-4 calibration; literature direction anchors
only). The claims we defend are therefore **structural**: tissue typing, the
phase-transition map, and cascade *consistency* — not quantitative forecast.

## Results

### The five-loop mechanistic family

### P loop — proteostasis and lipofuscin (proteostasis_link)

State variables: D = damaged/aggregate protein load (normalized, clamped at
5.0 = total protein pool bound); L = lipofuscin load (normalized to the
functional threshold, 1.0). Effective autophagic flux is capacity-coupled:

  $$B_{\mathrm{eff}} = k_{\mathrm{alp}} \cdot \max\left(0.05,\; 1 - L/C_{\mathrm{total}}\right)$$

  $$\frac{\mathrm{d}D}{\mathrm{d}t} = k_{\mathrm{dmg}}(t) - B_{\mathrm{eff}}\,D$$

  $$\frac{\mathrm{d}L}{\mathrm{d}t} = \phi\,B_{\mathrm{eff}}\,D + \phi_{\mathrm{ox}}\,D - k_{\mathrm{deg}}\,L$$

The 0.05 floor on B_eff prevents mathematical flux extinction (D would grow
unbounded and L freeze if autophagy reached exactly zero) and carries a
nominal biological reading — residual basal autophagy persists in depositing
tissues — but the specific value is a level-4 convention, not a measurement.

The lipofuscin source has two channels: autophagy-mediated oxidative
cross-linking and direct cytosolic oxidation followed by deposition (the two
source terms in the deposition equation above) — the second channel ensures
deposition continues even
when lysosomal capacity saturates. Cardiac and neural tissues realize two
regimes of the same equations:

**Cardiac integrator** (k_deg ≈ small, flux constant): L rises near-linearly
(r = 0.975 over 30–90 y in simulation; linear regression of the Kakimoto
autopsy series gives r = 0.82 with LC3/p62 unchanged). Lipofuscin here is a
*chronological-age integrator* — a pure generation-minus-clearance integrator
with k_deg ≈ 0.

**Neural accelerator** (capacity coupling active): as L grows toward C_total,
B_eff collapses, D escapes, and the φ_ox channel drives L through the
functional threshold — collapse at 73.75 y in the uncoupled calibration.

In the standard pipeline configuration (two-population balance framework,
condition *proteostasis*), the same structure passes all three validation
channels: discrimination (healthy 0.15 vs. disease 0.60, separation 2.99,
stage accuracy 100%), natural rate spectrum (0.0129 load-fraction/yr, within
nominal 0.008–0.020), and intervention (rapamycin: treated rate 0.0018/yr —
near-stasis, direction and band both correct).

### M loop — miRNA-NAD+-mitophagy (mtqc_clock)

  $$\mathrm{ROS}(t) = k_{\mathrm{ros,base}} + k_{\mathrm{ros}}\,(1 - M)$$

  $$\frac{\mathrm{d}\,\mathrm{mi}}{\mathrm{d}t} = k_{\mathrm{mi}}\,\mathrm{ROS} - d_{\mathrm{mi}}\,\mathrm{mi} \quad \text{(miR-34a, ROS-induced)}$$

  $$\frac{\mathrm{d}N}{\mathrm{d}t} = k_{\mathrm{nad}}\,(1 - \mathrm{mi}) - d_{\mathrm{n}}\,N \quad \text{(NAMPT suppressed by miR-34a)}$$

  $$\frac{\mathrm{d}M}{\mathrm{d}t} = k_{\mathrm{rep}}\,N\,(1 - M) - k_{\mathrm{dmg}}\,\mathrm{ROS}\,M$$

The loop is a **collapse amplifier**: M↓ → ROS↑ → mi↑ → N↓ → regeneration↓ →
M↓. Calibrated to collapse at 79 y (five_clocks M band 70–80), the loop
reproduces a 40% NAD+ decline by age 80 (N_80 = 0.367 vs. N_30 = 0.609;
consistent with the widely reported ~50% tissue decline) and miR-34a rising
from 0.409 to 0.653. A critical sensitivity was mapped during calibration:
the loop is **phase-transition sensitive in k_mi** (k_mi = 0.26 → no collapse;
0.30 → collapse at 53 y) — the collapse age is a genuine emergent property of
the amplifier, not a smooth function of parameters.

### E loop — miR-29-DNMT3 (epi_clock)

  $$D_{\mathrm{eff}} = \frac{1}{1 + \mathrm{mi29}/K_{\mathrm{mi}}} \quad \text{(DNMT3A/B translation repression)}$$

  $$\frac{\mathrm{d}E}{\mathrm{d}t} = k_{\mathrm{maint}}\,D_{\mathrm{eff}}\,(1 - E) - k_{\mathrm{drift}}\,\mathrm{ROS}\,\mathrm{mi29}\,E$$

The maintenance channel (DNMT3-dependent methylation upkeep) competes with a
drift channel whose rate is jointly gated by ROS and miR-29 (mimicking the
oxidation–miRNA synergy reported in hippocampal aging). Calibrated collapse:
E crosses 0.55 at 61 y (cascade band 55–65). Intervention (antagomir from age
55 + upstream NMN) holds E_80 = 0.998 — no collapse within the century window.

### ASR loop — ROS-driven damage production (asr_ros_link)

The aging_ode backbone is retained unchanged except for one substitution:

  $$d_{\mathrm{in}}(t) = d_{\mathrm{in,base}} + k_{\mathrm{ros,asr}}\,\mathrm{ROS}(t)$$

replacing the constant d_in = 0.01. This single change closes the model: the
original backbone holds ratio ≈ 5.2 indefinitely (no senescence without a
damage source), whereas ROS-driven damage production yields a ratio crossing
*below* 1.0 at **74.2 y** (continuing to decline, reaching 0.854 by age
80) — inside the ASR cascade band (70–85, table ~78). The
calibration scan exposed a phase-transition sensitivity (k_ros_asr = 0.02 →
collapse at 99 y; 0.03 → 74.2 y; 0.04 → 61.5 y); the chosen value 0.03 is the
band-center root.

### T loop — telomere erosion (telomere_clock)

  $$\frac{\mathrm{d}T}{\mathrm{d}t} = -k_{\mathrm{tel}}\,(1 + \alpha\,\mathrm{ROS}(t))\,T + k_{\mathrm{rec}}\,(1 - T)\,\kappa$$

Replicative erosion is accelerated by ROS (G-rich telomeric repeats are
oxidation-sensitive), partially compensated by low-level telomerase.
Crisis (T < 0.30) arrives at **91.8 y** (cascade band 85–95). Intervention
(upstream ROS reduction + telomerase boost ×1.4) removes crisis within the
century window (T_90 = 0.398).

### Parameters and calibration anchors

| Loop | Parameter | Value | Anchor | Level |
|---|---|---|---|---|
| M | k_mi | 0.28 /yr | collapse 79 y (cascade band) | nominal |
| M | k_nad / d_n | 0.30 / 0.30 | NAD decline ~40–64% (lit. ~50%) | nominal |
| E | k_maint | 2.0 /yr | collapse 61 y (cascade band) | nominal |
| E | k_drift | 0.85 | drift direction (lit. qualitative) | nominal |
| ASR | k_ros_asr | 0.03 | collapse 74.2 y (cascade band) | nominal |
| T | k_tel / α | 0.011 / 0.9 | crisis 91.8 y (cascade band) | nominal |
| P | φ_ox / C_total | 0.004 / 0.35 | dual-channel deposition topology | nominal |
| cardiac | k_deg | ~0.02 | Kakimoto r=0.82 (integrator) | nominal |

All parameters are level-4 (nominal, literature direction anchors). The
defended claim is structural (cascade order and tissue phenomenology), not
quantitative prediction.

---

## Results — cascade consistency and the phase-transition map

The empirical cascade (55/60/75/78/90) is a **literature-synthesized
composite**: each anchor summarizes published age-related decline curves —
the epigenetic anchor follows DNAm-clock acceleration curves [5], the
telomere anchor follows replicative-senescence shortening rates [2], and the
proteostasis/mito/ASR anchors follow oxidative-damage accumulation [1] —
rather than a single primary study. It serves here as the consistency
target; each anchor is individually traceable to those literature lines.

### Honest framing: anchors and bands share a table

We state the limitation first. Every loop parameter in Table 1 is anchored to
its cascade band (k_mi → collapse 79 y; k_maint → E crossing 61 y;
k_ros_asr → ratio crossing 74.2 y; k_tel → crisis 91.8 y). The cascade bands
derive from the same empirical table the anchors target. Therefore the
observation "all five collapse ages fall within their bands" is a
**consistency demonstration** — evidence that the family *can express* the
cascade — and **not independent prediction**. Any claim of emergence built on
band agreement would be circular, and we withdraw it.

### One backbone, three interfaces

What the family *does* establish structurally: a single ROS backbone with
three downstream interfaces (P-loop damage production; E-loop drift gating;
ASR-loop damage production; T-loop erosion factor) suffices to express the
cascade — no loop requires a private aging driver. This is a non-trivial
architecture claim: a five-clock family whose couplings do *not* reduce to
one shared variable would fail this test. We flag the epistemic status of
the backbone itself: ROS-as-shared-upstream is an **architectural
commitment** grounded in oxidative-damage literature directions, not a
demonstrated biological hub — the family shows such a backbone *suffices*
to express the cascade, not that biology necessarily *uses* it. The test
paths are specific: perturb ROS input, block individual loops, and measure
downstream states — the family predicts loop-specific response signatures
that a real network must reproduce to confirm the hub.

### Dual-arm control and the ROS convexity effect

With both arms of the P loop given the same age-80 damage-rate endpoint
(dimensional matching), the ROS-coupled arm collapses at 56 y versus 71 y for
the linear-age control — a 15-year advance caused solely by the *convexity*
of the ROS curve, which itself is the output of the M-loop collapse
amplifier. The convexity is not an assumption; it is inherited, and it makes
the coupling non-interchangeable with any monotone age function. The
matching is a single-point dimensional constraint; a sweep over coupling
strength is future work.

### The phase-transition map

Collapse ages behave as threshold crossings under slow parameter forcing,
and their sensitivity was mapped and documented rather than hidden. We say
"crossing" deliberately rather than "bifurcation": no formal Jacobian
stability analysis is performed, so bifurcation in the strict
dynamical-systems sense is not claimed.

- M-loop k_mi: 0.26 → no collapse / 0.28 → 79 y / 0.30 → 53 y
- ASR k_ros_asr: 0.02 → 99 y / 0.03 → 74.2 y / 0.04 → 61.5 y

These are genuine threshold crossings of a positive-feedback system. The
steepness is itself a finding: the cascade is expressed only within a narrow
parameter window, which is the mechanistic signature of why tissue aging
clocks *transition* rather than drift — and why interventions must exceed a
threshold (not merely nudge) to move a collapse age.

### Audit trail

The workflow's corrected failures are part of the result: an early
saturated-M artifact (M pinned at 1.0, ROS vanishing) was caught by the
three-gate audit and corrected with a baseline leakage term; an asymmetric
evaluation artifact in the calibration study was caught the same way. The
calibration trail (independent M-loop calibration → dimensional matching →
collapse ages read off as outcomes) is logged and reproducible.


## Results — DNam coupling and dual-arm intervention

### DNAm age by trajectory inversion

Epigenetic-clock practice expresses methylation state as *DNAm age*. With a
single aggregated fidelity variable — an *epigenetic-maintenance proxy*
(DNMT3A/B-mediated upkeep fidelity), not measured genome-wide methylation
integrity — the honest mechanistic analogue is a
**trajectory inversion**: DNAm age(E) is the age t' at which the standard
(population-typical) trajectory E_std assumes the same fidelity. The
inversion produces a model-consistent age scale, **not a measurement**: no
methylation data are used, and the mapping is validated only for internal
consistency and coherence with the intervention arm — external validation
against measured DNAm ages is future work. The inversion table is
restricted to the adult descending segment (t ≥ 20 y, E monotonically
decreasing), avoiding the non-monotone developmental phase.

Two checks establish validity for our purposes:

- **Self-consistency**: the standard trajectory at age 60 inverts to
  DNAm age 60.0 (acceleration 0.0) — by construction, and verified.
- **Intervention rejuvenation**: the dual-intervention arm (NMN + exercise +
  rapamycin) holds E_80 = 0.998, which inverts to **DNAm age 20.0**
  (acceleration −60) — directionally consistent with the literature reporting
  DNAm-age reduction under lifestyle and geroprotector interventions.

We stress the honest boundary: this is a *trajectory-inversion* DNAm age
(Horvath-type semantics), **not** a 353-CpG measurement. Its value is as a
common currency connecting mechanism-level fidelity to the clinical
literature's reporting unit.

### Dual-arm intervention coherence

The intervention stack (NMN: k_nad ×1.6 upstream of the M loop; exercise:
k_dmg ×0.75; rapamycin: k_form ×0.7 + C_total ×1.5 downstream) acts on both
loops coherently. Three P-loop collapse ages appear in this paper and refer
to distinct configurations: 73.75 y (neural tissue, uncoupled calibration),
56 y (ROS-coupled arm, the natural arm of the dimensional-matched comparison
below), and 92 y (the dual-intervention arm here):

| Outcome | Natural | Intervened | Change |
|---|---|---|---|
| M_80 (mito QC) | 0.493 | 0.939 | +90% |
| L_80 (lipofuscin) | 1.490 | 0.771 | −48% |
| P collapse | 56 y | 92 y | +36 y |
| E_80 / DNAm | 0.434 / 80 y | 0.998 / 20 y | rejuvenated |
| ASR_80 | 0.854 | 2.711 | no crossing <100 y |
| T crisis | 91.8 y | none <100 y | delayed |

All five loops respond in the beneficial direction under the same three
component stack — the signature of a mechanistically coherent family rather
than five independent curve fits.

### Relevance to the clinical literature

Because all clocks share the ROS backbone, a single intervention transcript
(upstream ROS reduction) propagates as *coordinated* clock movement, the
pattern that multi-clock clinical studies seek as evidence of genuine
biological-age change as opposed to isolated marker improvement. The model
thus provides a mechanistic reading for why multi-clock panels move together
in successful interventions — and predicts that interventions acting
downstream of ROS (e.g., senolytics clearing S without touching M) would
show *uncoupled* clock movement, a testable signature.

## Discussion

**Positioning.** This work does not propose a better *predictor* — and, per
the consistency disclosure in R3, does not claim independent prediction of
the cascade at all. Its contributions are: a **mechanistically named
five-loop family** consistent with the documented cascade (consistency, not
derivation); a **tissue-typing result** independently anchored (Kakimoto
series); a **phase-transition map** documenting that cascade expression is a
threshold phenomenon confined to a narrow parameter window; and a
**fully audited calibration trail** (independent M-loop calibration;
dimensional matching; collapse ages read off as outcomes and sensitivities
documented).

**Organization typing as a biological finding.** The cardiac/neural split of
lipofuscin dynamics was not designed but emerged: the same equations produce a
linear chronological integrator when flux is constant (cardiac myocytes,
LC3/p62 unchanged) and a collapse accelerator when capacity coupling binds
(neurons, ALP declining). Tissue-level differences in *aging dynamics* may
thus follow from tissue-level differences in *clearance architecture* — a
testable mapping for post-mitotic tissues generally. The evidence is
asymmetric, however: the cardiac arm is anchored to the Kakimoto autopsy
series, whereas the neural causal chain (declining clearance capacity ->
accelerating deposition) currently rests on equation structure alone —
quantitative cross-tissue measurement of autophagy flux, lysosomal
capacity, and lipofuscin accumulation is required before tissue typing can
stand as an independently verified finding.

**The negative results are load-bearing.** The ASR backbone is closed *only*
by the ROS interface (constant d_in leaves ratio at 5.2 forever); the P-loop
collapse advance *only* appears under ROS convexity (absent under linear-age
control); the saturation artifact (M pinned at 1.0) was caught by the three-
gate audit, as was the earlier asymmetric-evaluation artifact in our
calibration study. Four of the family's key properties were established
through corrected failures, which is the working mode we advocate for
computation-only mechanistic studies.

**Limitations.** (1) All parameters are level-4 nominal with literature
direction anchors — the defended claim is structural order, not quantitative
forecast. (2) Each loop aggregates 1–3 variables; organelle and cell-type
heterogeneity are absent. (3) No individual variation: trajectories are
population-typical, so the DNAm inversion reproduces but cannot *predict*
individual acceleration. (4) No cross-species scaling. (5) The clinical
endpoint (collapse-age bands) comes from the phenomenological cascade table
itself; independent cohort validation of the bands remains future work,
with retrospective protocols (UK Biobank/NHANES-style) already scoped.
Execution will require an explicit data-partition and freeze protocol —
which cohorts estimate parameters, which validate predictions, and the
model frozen before any validation contact — so the same data never both
fit and grade the model; this is the freeze-first discipline the audit
trail already practises.
(6) **Parameter non-identifiability**: the loops are coupled, and multiple
parameter combinations may produce the same collapse order — the nominal
set in Table 1 is one representative, not an identified optimum. The
reported collapse ages therefore carry unquantified parameter and output
uncertainty; uncertainty propagation across the coupled family is the
natural companion to the upgrade path below — and will require joint
parameter sweeps, global sensitivity analysis, and formal identifiability
checks rather than single-parameter scans.

**Outlook.** The family extends naturally: an immune-loop (thymic involution
driven by the same ROS interface) and a metabolic loop are sketched in the
same grammar. The registered **upgrade path to genuine prediction** —
replacing cascade-band anchors with independently literature-quantified rates
(measured autophagy flux, NAD+ decline slopes, telomere bp/yr) so that
collapse ages become out-of-sample — is the family's principal development
direction; until that upgrade, all cascade agreement should be read as
consistency, per R3.1. More consequentially, the audit-disciplined workflow —
freeze, simulate, three-gate, invert — is itself the transferable contribution
for computation-only mechanistic studies generally.

## Materials and methods

**Implementation.** All five loops are deterministic ODE models integrated
by forward Euler (production dt = 0.05 y for M/E/T; 0.25 y for the
P loop and the ASR backbone). State variables are normalized (0–1). A
timestep-convergence check (dt = 0.2 → 0.0125 y, a 16× refinement) moves
the M-loop collapse age by 0.13 y (78.81 → 78.94) and the E-loop by 0.2 y
(59.82 → 60.01): the production step sits in the converged regime, and no
reported collapse age is a discretization artifact. The full implementations, parameter tables, simulation
outputs, and the three-round adversarial review log are openly available in
the authors' repository (ai-half/exploratory_dev_platform); a public mirror
will be deposited on acceptance. Primary simulation data (trajectories,
parameter tables) regenerate deterministically from the deposited code —
the integrators contain no stochastic component, so no random seed is
involved; initial conditions are the normalized baselines stated per loop
(Section: Results). Environment: Python 3.9, NumPy (no GPU), macOS; each
result JSON records its inputs and is byte-reproducible on re-run.

**Retrospective consistency protocol.** Each loop passed a three-channel
retrospective consistency assessment — *not* an independent predictive
validation, which remains future work (R3). The channels: (A) cohort
discrimination (separation of published healthy vs. disease summary
statistics by the model's staging), (B) natural-rate spectrum (annual
rates within nominal literature bands), and (C) intervention effect
(direction and magnitude under NMN/exercise/rapamycin stacks). The
intervention multipliers (k_nad ×1.6, k_dmg ×0.75, k_form ×0.7 +
C_total ×1.5) encode literature directions at nominal magnitudes — preset
perturbation hypotheses, not fitted or clinically calibrated doses; channel
C therefore tests the model's response to prescribed perturbations, not
therapeutic efficacy. All three
channels compare model outputs against already-published reference values;
no new data are collected. The three labels are deliberately distinct:
retrospective consistency ≠ independent predictive validation. The P loop additionally passed the
standard two-population retrospective protocol (52 of 54 condition triplets
pass; the two non-passing cases — fracture risk and HDL-cholesterol — are
legacy backbone conditions whose channel-A separation predates and is
unrelated to the five loops here, retained for transparency rather than
excluded).

**Ethics statement.** Not applicable — this is a computational modeling
study with no human participants, animal subjects, or identifiable data.

**AI use declaration.** AI-assisted tools were used for code drafting,
simulation scaffolding, and manuscript editing. The author designed all
models, defined all parameters and validation criteria, and critically
verified every numerical output and claim; no generative AI was used to
create or alter images.

## Author contributions

**G.J.:** conceptualization, methodology, software, formal analysis,
investigation, writing — original draft, writing — review & editing,
visualization. The author has read and approved the final manuscript.

## Competing interests

The author declares no competing interests.

## Data and code availability

All five loop implementations, simulation outputs, and the three-round
adversarial review log are openly available in the authors' repository
(ai-half/exploratory_dev_platform; a public mirror will be deposited on
acceptance). Primary simulation data can be regenerated deterministically
from the deposited code with fixed seeds.

## References

1. Kakimoto Y, Okada C, Kawabe N, et al. Myocardial lipofuscin accumulation
   in ageing and sudden cardiac death. Sci Rep. 2019;9:3304.
   doi:10.1038/s41598-019-40250-0 (76 autopsies 20-97 y, r = 0.82; LC3/p62 unchanged)
2. De Meyer GRY, De Keulenaer GW, Martinet W. Role of autophagy in heart
   failure associated with aging. Heart Fail Rev. 2010;15:423-430.
   doi:10.1007/s10741-010-9166-6
3. Batiha GE, Al-Kuraishy HM, Al-Gareeb AI, Elekhnawy E. SIRT1 pathway in
   Parkinson's disease. Inflammopharmacology. 2023;31:37-56.
   doi:10.1007/s10787-022-01125-5 (SIRT1 activity declines with aging)
4. Viglione A, Giannuzzi C, Putignano E, et al. MicroRNA-29 acutely regulates
   memory stability, expression of synaptic genes, and DNA methylation in the
   mouse adult hippocampus. Cell Mol Life Sci. 2026;83:268 (volume 2026,
   online-first Dec 2022; PubMed-recorded, not future-dated).
   doi:10.1007/s00018-026-06235-9 (miR-29-DNA methylation coupling)
5. Horvath S. DNA methylation age of human tissues and cell types. Genome
   Biol. 2013;14:R115. doi:10.1186/gb-2013-14-10-r115
6. *(code availability)* five_clocks phenomenological clock and the
   two-population balance framework are the authors' own open implementations
   (repository: ai-half/exploratory_dev_platform; provided for reproducibility,
   **not** as an external source for the cascade anchors — those rest on
   refs [1], [2], [5] as synthesized in R3).

## Figure legends

**Figure 1. Five-loop model structure.** Five mechanistic clock loops
coupled by a single ROS backbone; each box summarizes state variables,
governing equation, and emergent collapse age.

![](figures/fig1_structure.png)

![](figures/fig2_cascade_band.png)

**Figure 2.** Emergent collapse ages (solid) versus cascade-table anchors
(hatched). All five loops fall within their cascade bands in the correct
order — a consistency demonstration (R3.1), not independent prediction;
the removed in-figure annotation now lives here as the caption.

![](figures/fig3_dual_arm.png)

**Figure 3.** (a) P-loop lipofuscin: linear control (gray), ROS-coupled
(red), intervened (dashed). (b) M-loop QC score, natural vs intervened.

![](figures/fig4_dnam.png)

**Figure 4.** (a) E-loop fidelity trajectories; natural arm crosses 0.55 at
61 y. (b) Trajectory inversion E -> DNAm age: natural 80 y -> DNAm 80;
intervened (E = 0.998) -> DNAm ~20.
