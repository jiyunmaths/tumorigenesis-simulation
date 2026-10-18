# tumorsim — simulating how a normal colon crypt becomes a tumour

A multiscale, hybrid agent-based model of the colonic mucosa. It follows epithelial cells,
blood vessels and their oxygen and nutrient supply, immune cells, and the signalling and
cell-cycle machinery inside every cell. The question is how disrupting cell-cycle genes, oncogenes and
tumour suppressors turns normal, tightly regulated proliferation into a tumour.

Tumour cells are never labelled. Each cell carries a genotype, mutations change the
parameters of its intracellular network, and "adenoma" and "carcinoma" are read off what the
cells then do.

**What the model imposes, and what it does not.** Some behaviour is written into the rules:
only SMAD4⁻/⁻ TP53⁻/⁻ cells may enter the stroma, APC loss sets the rate of misoriented
division, and the milestones are thresholds we chose. Reproducing the consequences of those
rules is an internal consistency check, not independent evidence. What the model is actually
used to ask is quantitative and not set by hand: how large a clone grows, how long each step
takes, which of several available routes is taken, and how all of this changes when one
process (vessels, immunity, a germline hit) is switched on or off.

![Methods overview](docs/figures/methods_overview.png)

---

## Significance

- **Colorectal cancer follows a well-mapped genetic route.** Most tumours pass through the
  adenoma–carcinoma sequence: APC loss starts it, then KRAS activation, then SMAD4 and TP53
  loss (Fearon & Vogelstein, 1990). Inherited syndromes shift that route. FAP carries a
  germline APC hit, and Lynch syndrome carries a germline mismatch-repair (MLH1) hit. That
  makes the colon a good test case for asking *how* each hit changes cell behaviour.
- **Genes act through tissue context.** Whether a mutant cell expands depends on Wnt and BMP
  gradients along the crypt, the conveyor-belt flow that sheds cells at the surface,
  competition between stem cells, oxygen supply from capillaries, and death when cells
  detach (anoikis). A model that links the intracellular network to the tissue can separate
  these effects. Experiments struggle to do this, because the effects are coupled in vivo.
- **Mechanism, not curve fitting.** Every gene's effect is written into a named
  intracellular pathway (e.g. APC → β-catenin destruction, SMAD4 → p15). Each step of
  progression can then be traced to a specific broken control.
- **Tumours also have to survive their surroundings.** They need blood vessels once they
  outgrow their oxygen supply, and they have to avoid the immune system. Mismatch-repair-
  deficient (MSI) tumours carry many neoantigens and are often controlled by T cells unless
  they lose antigen presentation (B2M) or raise PD-L1. Including vessels and immune cells
  lets the model ask how these pressures shape which clones progress.

## Objectives

1. Build a **normal colonic tissue** (epithelium, capillaries, stroma, signalling gradients)
   that stays in **homeostasis** with no mutations.
2. Model the **cell cycle mechanistically**: an ODE network around the Rb–E2F restriction
   point, driven by Wnt/β-catenin and EGF–KRAS–ERK and restrained by p53–p21, p27, p15 and
   KLF4.
3. Represent the **driver genes** (APC, KRAS, TP53, SMAD4, MLH1; RB1 available) and the
   **immune-evasion genes** (B2M, CD274/PD-L1) as diploid genotypes that change specific
   pathway parameters, and let **mutations arise stochastically at division**.
4. Determine **which combinations of hits** make cells (a) proliferate outside their normal
   zone, (b) survive and grow off the epithelial layer (adenoma) and (c) invade the stroma
   (carcinoma).
5. Compare **sporadic, FAP and Lynch** scenarios to see how a germline hit changes the
   timing and route of progression.
6. Add **tumour angiogenesis** and **immune surveillance** (CD8 T and NK cells), and test how
   vessels, neoantigen load and immune evasion change progression. Later: a 3D domain.

## Methods

The full specification, with every equation, parameter and calibration decision, is in
[docs/model_spec.md](docs/model_spec.md). This is a summary.

### Tissue (agents on a 2D grid)
- **Geometry:** a longitudinal section through 8 crypts on a 10 µm grid (one cell per site).
  The section is periodic sideways. Crypts are 400 µm deep with a 30 µm lumen, 120 µm
  apart, with 300 µm of gut lumen above.
- **Conveyor belt:** each crypt's epithelium is an ordered chain of slots from the surface,
  down one wall, across the base and up the other wall. A dividing cell places its daughter
  in the next slot and pushes the column toward the surface. Cells pushed off the end are
  shed. The stem-cell niche, the upward flow and clonal drift all emerge from this rule.
- **Cells off the layer:** these live in the lumen (polyp growth) or the stroma (invasion).
  They push neighbours up to 3 sites to make room. Their contact signal is the occupied
  fraction of the neighbouring sites they could grow into, so the epithelial wall does not
  count as crowding.

### Microenvironment (reaction–diffusion)
- **Equation:** steady-state `∇²c − (dx/L)² c + κ(c_blood − c) + s = 0`. Each sink is set by a
  diffusion length L.
- **O₂ and glucose:** supplied by capillaries and consumed by cells. The gut lumen is an O₂
  sink (anaerobic).
- **Signals:** Wnt comes from stroma around the crypt base, BMP from the upper intercrypt
  stroma, EGF from all stroma.
- **Solver:** O₂ and glucose are re-solved every 0.5 h with warm-started conjugate gradients.

### Angiogenesis (new vessels)
- **VEGF:** cells below 5 mmHg O₂ (HIF active) secrete VEGF, which diffuses with a 150 µm
  decay length. Normal epithelium never gets that hypoxic, so healthy tissue makes none.
- **Sprouting:** perfused vessels next to enough VEGF sprout endothelial tip cells. New tips
  start at least 4 sites from existing ones (Dll4–Notch lateral inhibition).
- **Tip migration:** tips move at 15 µm/h up the VEGF gradient, with persistence. They grow
  only through stroma or tissue holding cells, never into empty lumen. They stop on joining
  another vessel (anastomosis) or when VEGF fades.
- **Perfusion:** each new segment starts carrying blood 12 h after it is laid. From then on
  it supplies O₂ and glucose like an original capillary.

### Intracellular network (14-variable ODE per cell)
- **Core:** the bistable Rb–E2F switch (Yao et al., 2008), re-tuned. A cell commits to S
  phase when E2F > 0.5.
- **Drive:** β-catenin (Wnt, destroyed via APC) and ERK (EGF or mutant KRAS) set the
  mitogenic drive S, scaled down by low O₂ and glucose.
- **Brakes:**
  - p15 from BMP via SMAD4
  - p21 from p53 (DNA damage, hypoxia, ARF) and from KLF4 (repressed by β-catenin)
  - p27 from contact, switching on near confluence
- **Integration:** an exponential predictor–corrector scheme (positive and stable for the
  stiff Rb–E2F binding), Δt = 0.0025 h. It runs as a compiled, multi-threaded numba kernel
  with a NumPy fallback.

### Immune surveillance
- **Neoantigens:** each cell carries a mutation burden that grows at every division by
  Poisson(0.05) passenger mutations, ×100 once MLH1 is lost. Daughters inherit it.
  Immunogenicity = burden / (burden + 50), so MSS tumours stay "cold" and MSI tumours become
  "hot" within days.
- **Chemokine:** dysplastic cells (any oncogenic driver hit: APC, KRAS, TP53, SMAD4, RB1)
  secrete a CXCL9/10-like chemokine, more when immunogenic. Normal tissue secretes none.
- **Recruitment and movement:** CD8 T (75 %) and NK (25 %) cells enter from perfused vessels
  where the chemokine is high. They move up its gradient at about 5 µm/min, only through
  tissue, on their own grid layer, and live about 3 days.
- **Killing:**
  - CD8 T: `2 h⁻¹ × immunogenicity × MHC-I × (1 − 0.8 PD-L1) × (1 − exhaustion)`.
    Kills and contact with PD-L1+ cells exhaust T cells.
  - NK: `1 h⁻¹` for dysplastic cells **without** MHC-I ("missing self").
- **Evasion trade-off:** B2M loss hides a cell from T cells but exposes it to NK cells; a
  PD-L1 (CD274) gain blunts T cells without that cost.

### Cell rules (every Δt = 0.1 h)
- **Cell cycle:** G1 → S (8 h) → G2 (4 h, held while DNA is damaged) → M (1 h), with ±15 %
  noise.
- **Death** (competing risks):
  - apoptosis rising with p53
  - necrosis below 0.5 mmHg O₂
  - anoikis for cells off the layer: 0.5 h⁻¹, with 99 % protection when KRAS is active
- **Division:** a chain cell's daughter is placed off the layer with probability 1 %
  (20 % for APC⁻/⁻, from spindle misorientation). Only SMAD4⁻/⁻ TP53⁻/⁻ cells may enter the
  stroma.

### Genotype and mutation
| Gene | Class | Effect of loss / activation in the model |
|---|---|---|
| APC | tumour suppressor | β-catenin independent of Wnt (KLF4 brake lost); misoriented divisions |
| KRAS | oncogene (dominant) | ERK active without EGF; survival after detachment |
| TP53 | tumour suppressor | no p21 arrest or apoptosis after damage or hypoxia |
| SMAD4 | tumour suppressor | no BMP-induced p15 |
| MLH1 | caretaker | point-mutation rate × 100 (its own hit rate is 0.2 μ; see below) |
| RB1 | tumour suppressor | free E2F (off by default: not a colon driver) |
| B2M | tumour suppressor (immune) | no MHC-I: invisible to CD8 T cells, exposed to NK cells |
| CD274 | oncogene (immune, dominant) | PD-L1 gain: blocks 80 % of T-cell killing, exhausts T cells |

- **When hits happen:** both daughters draw hits at every division.
- **Rates:** point mutation μ = 10⁻³ per allele (raised about 10³–10⁴× so that evolution
  fits into simulated months). Loss of the remaining allele (LOH) is 10μ. KRAS activation is
  0.05μ. Residual DNA damage raises the rate. MLH1 is hit at 0.2× the base rate: with equal
  rates, every simulated carcinoma went through mismatch-repair loss, whereas MSI is about
  15 % of colorectal cancers. CD274 gain uses the KRAS-like 0.05μ.
- **Passengers:** besides drivers, every division adds Poisson(0.05) passenger mutations
  (×100 with MLH1 loss), which set the neoantigen load.
- **Dysplasia** means an oncogenic driver hit. MLH1, B2M or CD274 changes alone do not
  transform a cell.
- **Scenarios:** sporadic, FAP (every cell starts with one APC hit) and Lynch (one MLH1 hit).

### Tumour milestones
| Milestone | Definition |
|---|---|
| APC-null crypt | every chain cell of one crypt is APC⁻/⁻ |
| Adenoma | ≥ 30 cells growing off the layer in the lumen, sustained for 48 h |
| Carcinoma | ≥ 10 cells in the stroma, sustained for 48 h |
| Angiogenesis | first perfused new vessel segment |
| Immune escape | ≥ 30 dysplastic cells with B2M loss or PD-L1 gain |

All milestones are checked every time step.

### Verification
There are 78 automated tests (`python -m pytest`). They cover:
- conservation of mass in the diffusion solver
- integrator accuracy against a Radau reference at every real crypt position (< 5 %)
- agreement between the numba kernel and the NumPy version (≈ 10⁻¹³)
- bookkeeping when cells are pushed and shed
- mutation probabilities, including LOH and the MMR mutator
- anoikis, invasion rules, competing-risk sampling and sustained milestones
- angiogenesis: no VEGF in normal tissue, sprouts only through tissue, tip spacing,
  branching from new vessels, anastomosis, perfusion delay and the O₂ rise it causes
- immunity: passenger burden and the MMR multiplier, kill rules for T and NK cells, PD-L1
  and exhaustion, no recruitment in normal tissue or by B2M/MLH1-only crypts, immune cells
  only in tissue
- seeded genotypes carrying a mutation burden matching their altered alleles, germline
  hits adding none, and inherited lineage timestamps
- tumour events counted separately from normal-tissue events
- the GUI controller and its web API
- wild-type homeostasis

## Preliminary results

> These are early results from a model under development. Read them as comparisons between
> arms of the same experiment, not as predictions.
>
> **The raised mutation rate is not a neutral time-compression.** μ is about 10³–10⁴× the
> biological rate, which raises mutation supply *relative to* selection, cell turnover and
> immune killing. It does not simply rescale the clock: regimes where mutations are rare and
> selection has time to act between them are not represented. Absolute days are therefore
> meaningless, and even the balance between mutation supply and selection differs from the real
> tissue.

### 1. Normal tissue stays in homeostasis (no mutations, 35 days, 8 crypts)

| Measure | Result |
|---|---|
| Cells per crypt | 91.8 on average (range 89–93), flat after a 7-day burn-in |
| Births vs. losses per crypt per day | 21.8 births vs. 20.9 shed + 0.6 apoptosis; no necrosis |
| Epithelial turnover | 4.2 days |
| Proliferation (labelling index) | 0.57 at the base, falling below 0.05 by 190 µm |
| Clonal drift | every crypt becomes monoclonal (neutral drift) |
| Epithelial O₂ | mean 13.8 mmHg, minimum 6.9 mmHg |

![Homeostasis time series](docs/figures/homeostasis_timeseries.png)
![Proliferation profile along the crypt](docs/figures/homeostasis_labelling_index.png)

### 2. Each driver unlocks one step of progression

The base (stem) cells of one crypt were given a fixed genotype. New driver mutations were
switched off (`--config configs/no_mutation.yaml`), so the starting genotype is the only
genetic change; passenger mutations still accumulate. Angiogenesis and immunity were on, and
each run went the full 40 days without stopping early (seed 1). Seeded cells carry a mutation
burden equal to their altered alleles, so they are as visible to T cells as an evolved cell
of the same genotype. An earlier version of this table came from runs that started at burden
0: those overstated tumour size (the four-driver tumour read 2,964 rather than 2,150) and
understated immune killing, so they have been rerun.

| Starting genotype | Outcome at day 40 |
|---|---|
| APC⁻/⁻ (burden 2) | Crypt fully mutant by day 7.1. Proliferation is Wnt-independent, but misoriented daughters die by anoikis (1 cell off the layer at day 40). **No tumour**, 93 dysplastic cells. |
| APC⁻/⁻ + KRAS* (burden 3) | Detached cells survive and fill the crypt lumen. **Adenoma from day 6.9**, holding at 67 cells off the layer. No invasion. |
| APC⁻/⁻ + KRAS* + TP53⁻/⁻ + SMAD4⁻/⁻ (burden 7) | Cells cross into the stroma around the crypt base: **carcinoma from day 3.1**, adenoma from day 5.3. Its hypoxic polyp triggers **angiogenesis on day 20**. By day 40 the tumour has 2,150 cells: 1,057 in the stroma and 1,041 growing into the lumen, fed by 155 new vessel sites — reached despite 10,370 immune kills of tumour cells over the run. |

![Controlled genotypes](docs/figures/results_seeded_genotypes.png)

### 3. Stochastic evolution: sporadic vs. FAP vs. Lynch (5 seeds each, up to 120 days)

Values are the milestone day as median [min–max], with the number of runs that reached it:

| Scenario | APC-null crypt | APC+KRAS cell | Immune escape | Adenoma | Carcinoma |
|---|---|---|---|---|---|
| Sporadic | —, 0/5 | —, 0/5 | 59.9, 1/5 | —, 0/5 | —, 0/5 |
| FAP | 14.4 [10.8–27.7], 5/5 | 50.1 [13.8–62.2], 4/5 | 24.2 [8.8–39.5], 2/5 | 72.0, 1/5 | —, 0/5 |
| Lynch | 76.1, 1/5 | 28.7 [14.3–58.8], 5/5 | 36.3 [18.9–76.4], 5/5 | 36.4 [24.3–44.3], 3/5 | **54.1 [50.6–66.3], 3/5** |

(Current model: MLH1 at 0.2×, angiogenesis and immunity on.)

![Milestone times](docs/figures/results_milestones.png)

Runs stop once they reach carcinoma. A run without a milestone is drawn (open circle) at the
day it actually ended, not at day 120: for example, Lynch seed 4 reached carcinoma and
stopped on day 69 without a sustained adenoma. Medians are taken over runs that reached the milestone, so for
partly censored rows they are optimistic.

Example (Lynch, seed 3):
- an MLH1-null clone appears first; the first APC+KRAS cell on day 14
- a B2M-null, MHC-I-negative clone reaches the immune-escape threshold on day 19
- adenoma on day 24, carcinoma on day 51, carried by APC+KRAS+TP53+SMAD4+MLH1+B2M cells

![Lynch example run](docs/figures/example_lynch_seed3_evolution.png)

### 4. Angiogenesis feeds the polyp

The four-driver control (no new driver mutations, immunity off to isolate the vessels) was
run for 60 days with new vessels allowed and not allowed. Once the polyp growing into the
anoxic lumen is large enough, its hypoxic cells raise VEGF. The first new vessel is perfused
on day 21. Sprouts then grow from the
capillaries under the surface up into the polyp, and branch again from the new vessels.

| Day 60 | Vessels on | Vessels off |
|---|---|---|
| Tumour cells in the lumen (polyp) | **2,777** | 1,579 (+76 % with vessels) |
| Tumour cells in the stroma | 2,253 | 2,232 (no difference: stroma is already oxygenated) |
| All tumour cells | **5,122** | 3,903 (+31 %) |
| Mean O₂ of off-layer tumour cells | **23.1 mmHg** | 16.0 mmHg |
| New perfused vessel sites | 524 | 0 |

![Angiogenesis on vs off](docs/figures/results_angiogenesis.png)
![Tumour with new vessels, day 40](docs/figures/example_angiogenesis_day40.png)

### 5. Immune control, with replicates, matched controls and a sensitivity sweep

A factorial experiment: 4 starting genotypes × 4 immune arms × 4 seeds, 30 days, no new
driver mutations. Seeded cells carry a mutation burden of one per altered allele (7 for the
MSS genotype, 9 for MSI, 11 adding B2M, 10 adding PD-L1 — B2M is a tumour suppressor and
loses two alleles, CD274 is a dominant gain and takes one), the same bookkeeping an evolved
cell gets.

Tumour cells at day 30, median [min–max] over 4 seeds:

| Starting genotype | Immune off | CD8 only | NK only | CD8 + NK |
|---|---|---|---|---|
| MSS (APC+KRAS+TP53+SMAD4) | 1,831 [1,722–1,924] | 690 (−62 %) | 1,838 (−0 %) | 912 (−50 %) |
| MSI (+MLH1) | 1,899 [1,815–1,975] | **173 (−91 %)** | 1,919 (+1 %) | **238 (−87 %)** |
| MSI + B2M loss | 1,924 [1,791–1,985] | 1,846 (−4 %) | **60 (−97 %)** | 156 (−92 %) |
| MSI + PD-L1 gain | 1,936 [1,875–2,023] | 1,666 (−14 %) | 1,828 (−6 %) | **1,760 (−9 %)** |

![Immune factorial](docs/figures/results_immune.png)

**Growth control versus turnover.** Final size alone cannot tell a suppressed tumour from a
churning one, so births are reported too — counted **only for transformed cells**, since the
seven unaffected crypts supply most of the tissue's births and would otherwise swamp the
comparison (they contribute about 4,500 of roughly 11,000 tissue births per run):

| Genotype, arm | Tumour cells | Tumour births | Tumour kills |
|---|---|---|---|
| MSS, immune off | 1,831 | 6,668 | 0 |
| MSS, CD8 only | 690 (−62 %) | **8,886 (+33 %)** | 5,580 |
| MSI, immune off | 1,899 | 6,663 | 0 |
| MSI, CD8 only | **173 (−91 %)** | **1,804 (−73 %)** | 1,254 |

Two different regimes. Against the low-burden tumour, killing is heavy and tumour births
*rise by a third*: the clone is churning, replacing losses, only partly held back. Against
the high-burden tumour, births fall by nearly three quarters — the population is suppressed,
so fewer cells remain to divide, which is also why its total kill count is lower.

**Matched-recruitment controls.** The single-effector arms above give one cell type the whole
shared recruitment pool, so they confound removing an effector with enlarging the other. Arms
that hold each effector's absolute recruitment and cap at its share of the both-effector arm:

| Genotype | Immune off | CD8 matched | NK matched | CD8 + NK |
|---|---|---|---|---|
| MSI (+MLH1) | 1,899 | 279 | 1,848 | 238 |
| MSI + B2M loss | 1,924 | 1,852 | 164 | 156 |
| MSI + PD-L1 gain | 1,936 | 1,804 | 1,874 | 1,760 |

The conclusions survive, but the magnitudes shift: CD8-only control of the MSI tumour was
overstated by the unmatched arm (173 unmatched, 279 matched, 238 with both), because that arm
had 1.33× the CD8 recruitment.

**Sensitivity (exploratory).** Each alternative parameter value was run with **two seeds**,
so these sweeps show how much a conclusion depends on a parameter, not effect sizes. Values
are tumour cells at day 30 with both effectors; per-seed values are given where n = 2.

| Condition | Tumour at day 30 | vs immune off |
|---|---|---|
| MSI + PD-L1 gain, immune off (4 seeds) | 1,936 [1,875–2,023] | |
| MSI + PD-L1 gain, default exhaustion 0.1 h⁻¹ (4 seeds) | 1,760 [1,632–1,816] | −9 % |
| MSI + PD-L1 gain, **exhaustion switched off** | **445, 401** | −78 % |
| MSI + PD-L1 gain, exhaustion 0.2 h⁻¹ | 1,908, 1,705 | −7 % |
| MSI + B2M loss, default (4 seeds) | 156 [77–247] | −92 % |

**Exhaustion strongly amplifies PD-L1-mediated escape, but it does not set the ranking on
its own.** Switching it off cuts the PD-L1 tumour from about 1,760 to about 420 cells. Even
then, the PD-L1 tumours (445 and 401) stay larger than every B2M-loss run (77–247; 77 and
147 for the same seed labels). Two other rules favour PD-L1 and could explain the remaining
gap: PD-L1 directly blocks 80 % of T-cell killing (`pdl1_block`), and NK cells attack
MHC-I-negative cells but not PD-L1⁺ cells, which keep MHC-I. Which of these determines the
ranking has not been separated. That would need controlled comparisons, such as varying
`pdl1_block`, or B2M loss with NK killing switched off. Exhaustion is still the least
defensible rule in the immune model (it needs no antigen recognition and never recovers),
so the size of PD-L1's advantage depends on it. The B2M route depends on NK strength in the
expected direction but is controlled across the range tested (−70 % at 0.25 h⁻¹, −92 % at
1.0, −94 % at 2.0). PD-L1 tumours do not respond to NK strength, because they keep MHC-I.

### 6. Immunoediting: these frequency comparisons do not isolate selection

Earlier I claimed immune pressure selected the escape genotypes in invading clones. The
counterfactual — the same Lynch scenario with immunity **off** — shows that claim was not
supported. Every run now goes the full 120 days (no early stopping), so arms are compared at
the same elapsed time rather than at whatever day each run happened to stop.

MHC-I loss among dysplastic cells, median [min–max] over 5 seeds:

| Arm | Day 30 | Day 60 | Day 90 | Day 120 |
|---|---|---|---|---|
| Immunity on | 29 % [0–96] | 38 % [0–85] | 53 % [6–90] | 77 % [17–97] |
| Immunity off | 17 % [0–96] | 21 % [0–98] | 83 % [74–98] | **98 % [92–99]** |

**Late frequencies are near fixation without immunity.** MHC-I loss reaches 92–99 % by
day 120 in all five immunity-off runs. At the default rates an MLH1-null lineage loses both
B2M alleles with probability 43 % after 10 divisions and 79 % after 20, from mutation supply
alone, with no selection. Near fixation, the late endpoint has no room to show *additional
positive enrichment* under immunity. Earlier time points are mostly not saturated (medians
17–21 % at days 30–60 without immunity, although single runs range from 0 to 98 %), and
depletion under immunity could still be studied. High mutation rates can likewise mask weak negative selection in tumour
sequencing data (Zapata et al., 2023).

However, these comparisons also differ between arms in mutation supply, division history
and population composition: immunity shrinks the tumour and changes which lineages divide.
So **the current frequency comparisons do not isolate selection from mutation and
demographic differences.** My earlier evidence (escape preceding invasion, dominating
invading cells) is consistent with selection and with these other explanations. Two designs
could separate them: a lower mutation rate, so escape is not almost guaranteed from
supply alone; or competition between pre-existing clones (escape-positive and
escape-negative) with further driver mutation switched off, so frequencies change only by
differential survival and division.

**What the counterfactual does establish** is that immunity restrains these tumours:

| Lynch at day 120, 5 seeds | Immunity on | Immunity off |
|---|---|---|
| Tumour cells | **559 [116–4,684]** | 4,790 [1,904–6,460] |
| Tumour-cell births | 13,378 [6,881–37,611] | 34,517 [13,805–63,969] |
| Immune kills of tumour cells | 9,449 [2,920–14,516] | 0 |
| Seeds reaching carcinoma | 3/5 (95 % CI 15–95 %) | 5/5 (95 % CI 48–100 %) |
| Kaplan–Meier median time to carcinoma | 66.3 d | 70.9 d |
| Restricted mean carcinoma-free time to day 120 | 82.2 d | 62.0 d |
| Median day, progressing runs only | 54.1 d (n = 3) | 70.9 d (n = 5) |

Runs without carcinoma are censored at day 120. The last row drops the two immune-on runs
that never progressed, which makes immunity look as if it *speeds* progression. It is shown
only to make that bias visible. The censoring-aware summaries point the other way.

Formal comparisons (exact, two-sided, 5 runs per arm; from `analyse_immune`):

- **Tumour size:** smaller with immunity in every seed label, so the direction is
  consistent. The magnitude is not: the ratio of medians is 8.6×, but per-seed-label ratios
  range from 1.4× to 16.4× (Mann–Whitney p = 0.032). Seed labels do not pair runs across
  arms, so the ratios show spread, not matched effects.
- **Carcinoma incidence:** 3/5 vs 5/5, Fisher exact p = 0.44. Not established.
- **Carcinoma-free time:** +20 d restricted mean with immunity, permutation p = 0.29. Not
  established.

With five runs per arm only large differences can reach significance, so these
non-significant results are not evidence of no effect.

**Observations so far**
1. **Each step needs its own hit, and the steps compose.** APC loss alone gives a
   dysplastic crypt but no tumour, because misoriented daughters die by anoikis; adding
   KRAS rescues them and gives an adenoma; adding SMAD4 + TP53 gives invasion. The last
   step is a model rule (only SMAD4⁻/⁻ TP53⁻/⁻ cells may enter the stroma), so it is not
   evidence for that ordering. What the controls do show is that the earlier steps are
   *not* sufficient on their own, which the rules do not state: the APC-only and APC+KRAS
   tumours fail for reasons (anoikis, contact arrest) that emerge from the cell model.
2. **Mutation burden sets how much immunity holds a tumour back, and by what mechanism.**
   Both burdens are controlled, but differently: the low-burden tumour is cut by about
   60 % while its births *rise* (churn), the high-burden one by about 90 % with births
   falling (suppression). Final size alone would have conflated the two.
3. **The two escape routes fail and succeed against different effectors.** B2M loss evades
   T cells but is punished by NK cells; PD-L1 gain largely evades both. PD-L1-driven
   exhaustion strongly amplifies the PD-L1 route: switching it off moves the PD-L1 tumour
   from −9 % to −78 %. It does not reverse the ranking, though: without exhaustion the
   PD-L1 tumours (two exploratory seeds) are still larger than every B2M-loss run.
   Separating the other contributors (direct PD-L1 blocking, NK sparing of MHC-I⁺ cells)
   needs controlled comparisons that have not been run.
4. **The immunoediting question is still open.** The frequency comparisons do not isolate
   selection from mutation supply and demographic differences between arms, and MHC-I loss
   is near fixation by day 120 even without immunity (§6). Immunity does make tumours
   smaller in every seed label (ratio of medians 8.6×, per-seed-label 1.4–16.4×,
   Mann–Whitney p = 0.03). The differences in carcinoma incidence (3/5 vs 5/5, p = 0.44)
   and carcinoma-free time (p = 0.29) are not established. A lower mutation rate, or
   competition between pre-existing clones with further mutation switched off, could
   address selection.
5. **Germline hits shift the route.** FAP converts crypts to APC⁻/⁻ in every run (median
   day 14), yet reaches adenoma in only 1/5 and carcinoma in 0/5 by day 120, while Lynch
   reaches carcinoma in 3/5. No sporadic run formed a tumour. Whether the FAP stall is
   immune-mediated has not been tested with an immunity-off arm, so it is for now just an
   observed difference between scenarios.
6. **The APC + KRAS adenoma is limited by space, not oxygen.** Its off-layer cells sit in the
   narrow crypt lumen at about 19 mmHg O₂, mostly arrested by contact. After a long arrest
   the Rb–E2F switch needs about 32 h of free space to restart. Real adenomas expand by crypt
   fission, which this fixed 2D geometry does not have.
7. **Angiogenesis matters where oxygen is limiting.** New vessels enlarge the part of the
   tumour growing into the anoxic lumen by about 75 %, and leave the stroma-invading part
   unchanged.

### Limitations
- **2D section:** one crypt layer; crypt fission and 3D polyp shape are not represented.
- **Compressed time:** a raised mutation rate and few seeds, so absolute times are not
  physiological.
- **Simplified angiogenesis:** no vessel regression, blood flow or leakiness, and no stroma
  growing with the polyp.
- **Simplified immunity, uncalibrated parameters.** No antigen presentation by dendritic
  cells or priming in lymph nodes, no regulatory T cells or macrophages, no IFN-γ-induced
  PD-L1 (adaptive resistance), and exhaustion never recovers. None of the immune rates were
  fitted to data, so results are conditional on them; the sensitivity runs below show how
  much each conclusion moves.
- **Mutation count is a crude proxy for immune visibility.** Immunogenicity here is a
  function of burden alone. In reality, which neoantigens are expressed and presented
  matters more than how many exist: in mouse colorectal models, clonal neoantigen
  expression and T-cell priming determine control, and high burden alone does not
  guarantee it (Westcott et al., 2021).
- **The escape routes are narrower than the biology.** B2M loss is modelled as removing
  T-cell killing and adding NK susceptibility, but MHC-I-negative MMR-deficient tumours are
  also attacked by γδ T cells (de Vries et al., 2023), which are not represented. The
  balance between the B2M and PD-L1 routes therefore holds under these assumptions and
  parameters, not in general.
- **Calibrated, not fitted:** the proliferation profile, anoikis and contact-inhibition
  parameters were tuned to give qualitatively correct behaviour. They have not been fitted
  to data.
- **Replication is modest:** 4 seeds per arm in the immune factorial and matched controls,
  5 in the immunoediting counterfactual, and only **2 per condition in the sensitivity
  sweeps**, which are exploratory. Differences smaller than the seed-to-seed spread quoted
  in each table should not be read as real. Incidence out of 5 runs carries 95 % intervals
  roughly 50 points wide, and arms are compared with exact tests, not by whether intervals
  overlap.
- **The mutation rate limits some questions.** At μ = 10⁻³ an MLH1-null lineage loses B2M
  with probability 79 % within 20 divisions. Late escape frequencies are therefore near
  fixation even without immunity, which leaves no room to show further positive enrichment.
  Earlier time points and depletion under immunity are less affected, but mutation supply
  and demography still confound frequency comparisons (§6). Lower μ (with proportionally
  longer runs) or clone-competition experiments without further mutation are possible
  fixes.

## Roadmap

| Phase | Content | Status |
|---|---|---|
| 1 | Geometry, fields, ODE cell cycle, conveyor-belt epithelium, homeostasis | done |
| 2 | Stochastic mutation, scenarios, escape from the layer, anoikis, invasion | done |
| 3 | Immune cells (CD8 T / NK): mutation burden, chemokine, killing, B2M / PD-L1 evasion | done (basic) |
| 4 | VEGF from hypoxic cells, sprouting, tip migration, perfusion of new vessels | done (basic) |
| 5 | 3D crypt domain | planned |

## Usage

Requires Python ≥ 3.10 with numpy, scipy, matplotlib and pyyaml. `numba` is optional but
gives about a 10× speed-up of the ODEs (about 1.3 s per simulated day on 8 crypts). Set
`TUMORSIM_NO_NUMBA=1` to force the NumPy path.

```bash
pip install -e ".[test,fast]"
```

Installing gives three commands: `tumorsim-homeostasis`, `tumorsim-evolution` and
`tumorsim-gui`. From a source checkout, `python -m scripts.<name>` runs the same code (the
examples below use that form). The analysis and figure scripts read this repository's
`outputs/` and `docs/`, so they are only available from a checkout.

```bash
python -m scripts.run_homeostasis --days 28 --burn-in 7
```

```bash
python -m scripts.run_evolution --scenario fap --days 120 --seed 1 --stop-at carcinoma
```

```bash
python -m scripts.run_evolution --config configs/no_mutation.yaml --initial-genotype APC+KRAS --initial-crypt 3 --days 40 --out outputs/evolution/control_APC+KRAS_seed1
```

```bash
python -m scripts.run_evolution --config configs/no_mutation_no_angiogenesis.yaml --initial-genotype APC+KRAS+TP53+SMAD4 --initial-crypt 3 --days 60
```

```bash
python -m scripts.summarize_milestones
```

```bash
python -m scripts.analyse_immune
```

Each run writes `run.json` with the fully resolved configuration (not a path to a mutable
YAML file), the command line, the environment and the git revision, so a result can always
be traced to the code and parameters that produced it. Every result reported above was
produced at revision `d253968`. `tumorsim/` has since been generalised to 3D, and a
bit-exact regression test (`tests/test_regression_2d.py`) checks that the 2D simulation
output is unchanged by that work; other later commits touch only analysis and figure
scripts.
Runs made before a fix are archived rather than deleted, with a note saying why they are
superseded (see `outputs/archive_burden0/`).

```bash
python -m pytest
```

### Interactive GUI

```bash
tumorsim-gui
```

Then open <http://localhost:8765>. The page talks to a small local Python server (standard
library only), which runs the simulation in a background thread:

- **Run / Pause / Step 1 day / Reset**, with a speed setting (simulated hours per update).
- **Settings, applied on Reset:** geometry (the 2D section or the 3D patch of 3 × 3
  crypts), scenario, seed, driver mutations, angiogenesis and
  immunity on or off, and a starting genotype for one crypt's stem cells.
- **Tissue map** with five views: tumour stage, cell-cycle phase, O₂, VEGF and chemokine.
  New vessels and CD8 T / NK cells can be drawn on top. Hover any site to see its cell's
  genotype, mutation burden, phase and the local fields.
- **3D view** (three.js, loaded from a CDN): drag to rotate and scroll to zoom. A cut plane
  (side-on or horizontal, with a position slider) opens the tissue, and the field views
  draw O₂, VEGF or chemokine on the cut face. Normal epithelium can be faint, solid or
  hidden, so a clone stands out. Hover a cell for its genotype, burden and phase.
- **Side panel:** live counts, milestone times, and charts of tumour cells, immune cells,
  immune kills and new vessels (hover for values).

- `run_homeostasis` is the wild-type validation (mutation switched off).
- `run_evolution` takes `--scenario` (`sporadic`, `fap`, `lynch`) and `--seed`. It writes
  genotype maps, an evolution plot, `timeseries.npz`, `mutations.csv` and `milestones.json`
  to `outputs/evolution/<name>_seed<seed>/`, with a `_3d` suffix for the 3D patch (2D runs
  keep the unsuffixed names of the results reported above). Both run commands refuse to
  write into a directory that already holds a run's results; `--overwrite` replaces them
  (deleting only the files the command writes) and `--out` picks another directory.
- `--initial-genotype` gives the stem cells at one crypt base a chosen set of driver losses;
  `--initial-tmb` sets their mutation burden (default: one per altered allele).
- `analyse_immune` prints the replicated immune factorial and the immunoediting
  counterfactual from `outputs/immune_factorial/` and `outputs/editing/`.
  Combine it with `configs/no_mutation.yaml` for a controlled experiment, where the starting
  genotype is the only change. `configs/no_mutation_no_immune.yaml` also switches off
  immunity, and `configs/no_mutation_no_angiogenesis.yaml` switches off immunity and new
  vessels.
- `python -m scripts.make_methods_figure` and `python -m scripts.make_results_figures`
  regenerate the figures in `docs/figures/`.

Parameters live in `tumorsim/config.py`. Override them with a YAML file
(`--config my.yaml`) whose nesting matches the dataclasses:

```yaml
mutation:
  mu: 5.0e-4
  gene_rates: {MLH1: 0.2}
escape:
  kras_anoikis_protection: 0.95
```

### Project layout
```
tumorsim/            model package
  config.py          all parameters (dataclasses)
  geometry.py        crypt section, epithelial chains, vessels, signal sources
  microenvironment.py  reaction–diffusion solver (O2, glucose, Wnt, BMP, EGF, VEGF)
  vasculature.py     angiogenesis: sprouting, tip migration, perfusion
  immune.py          chemokine, CD8 T and NK agents, killing, exhaustion
  intracellular.py   ODE network, integrator (NumPy) ; _kernel.py  numba version
  genotype.py        alleles, gene function, mutation, scenarios
  cells.py           struct-of-arrays cell storage
  simulation.py      main loop: fields → ODEs → phases → death → division → mutation
  recorder.py        time series, profiles, snapshots, milestones
  viz.py             plots
  gui/               local web GUI (server.py + static/index.html)
scripts/             run_homeostasis, run_evolution, gui, summarize_milestones, figure scripts
configs/             YAML overrides (no_mutation, immune_off/cd8/nk/both, ...)
tests/               pytest suite
docs/                model_spec.md, figures/
```

## References
- Fearon ER, Vogelstein B. A genetic model for colorectal tumorigenesis. *Cell* 61:759–767 (1990).
- Knudson AG. Mutation and cancer: statistical study of retinoblastoma. *PNAS* 68:820–823 (1971).
- Yao G, Lee TJ, Mori S, Nevins JR, You L. A bistable Rb–E2F switch underlies the restriction point. *Nat Cell Biol* 10:476–482 (2008).
- Snippert HJ et al. Intestinal crypt homeostasis results from neutral competition between symmetrically dividing Lgr5 stem cells. *Cell* 143:134–144 (2010).
- Lopez-Garcia C, Klein AM, Simons BD, Winton DJ. Intestinal stem cell replacement follows a pattern of neutral drift. *Science* 330:822–825 (2010).
- Frisch SM, Francis H. Disruption of epithelial cell–matrix interactions induces apoptosis. *J Cell Biol* 124:619–626 (1994).
- Zapata L et al. Immune selection determines tumor antigenicity and influences response to checkpoint inhibitors. *Nat Genet* 55:451–460 (2023).
- Westcott PMK et al. Low neoantigen expression and poor T-cell priming underlie early immune escape in colorectal cancer. *Nat Cancer* 2:1071–1085 (2021).
- de Vries NL et al. γδ T cells are effectors of immunotherapy in cancers with HLA class I defects. *Nature* 613:743–750 (2023).
- Ghaffarizadeh A et al. PhysiCell: an open source physics-based cell simulator for 3-D multicellular systems. *PLoS Comput Biol* 14:e1005991 (2018).
