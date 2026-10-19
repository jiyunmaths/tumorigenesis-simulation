# Human calibration — targets, current model, gaps

Step 1 of making the model patient-ready: fit the normal and early-neoplastic dynamics to
**human** colon data before any patient data is used. This file lists each target with its
source, what the model gives now, and the gap. Model values are from the default 2D
section and the 3D patch (`outputs/homeostasis3d`, `outputs/niche_competition`).

## Targets and current values

| # | Quantity | Human target | Source | Model now (2D / 3D) | Gap |
|---|---|---|---|---|---|
| 1 | Crypt size | 82 cells tall × 41 around ≈ 2,000 cells | Potten et al. 1992 *Gut* 33:71 | 40 tall; 92 slots (section) / 624 (tube, 12 around) | 2× too short, 3.4× too narrow |
| 2 | S-phase (BrdU) index, whole crypt | ≈ 10 % | Potten 1992; Potten et al. 1992 *Gut* 33:524 | ≈ 6.6 % (3D; S fraction of S/G2/M) | somewhat low |
| 3 | S-phase index at the base (stem zone) | ≈ 14 % | Potten 1992 | ≈ 36 % | 2.5× too high |
| 4 | Position of peak labelling | cell position 15, peak ≈ 30 %; median position 20 | Potten 1992 | the base (position 0) | proliferation zone sits too low |
| 5 | Mid-crypt cell-cycle time | ≈ 30 h (S ≈ 8.6 h) | Potten 1992 | ≈ 30 h (niche 0.8 divisions/day); S 8 h | matches |
| 6 | Functional stem cells per crypt, N | ≈ 7 (5–10); 5–6 | Nicholson et al. 2018 *Cell Stem Cell* 22:909; Baker et al. 2014 *Cell Rep* 8:940 | 3 / 9 | 2D too few; 3D close |
| 7 | Stem-cell replacement rate, λ | ≈ 1.3 per stem cell per **year** (0.65–2.7) | Nicholson 2018 ¹ | ≈ 0.7 / 0.46 per stem cell per **day** | ≈ 130–200× too fast |
| 8 | Neutral monoclonal conversion | median 6.3 y; 90 % by 13 y | Nicholson 2018 | 3D niche: median ≈ 26 **days** | ≈ 90× too fast |
| 9 | Mutant replacement bias P_R | mouse: Apc⁻/⁻ 0.79, Kras G12D 0.78, Apc⁺/⁻ 0.62, p53 R172H 0.48; human STAG2 ≈ 0.99 | Vermeulen et al. 2013 *Science* 342:995; Nicholson 2018 | APC⁻/⁻ 0.47 / 0.37, KRAS* 0.52 / 0.43, TP53⁻/⁻ 0.58 (2D) | no mutant advantage |
| 10 | Crypt fission | 0.7 % of crypts per year; KRAS G12D ≈ 10× more lateral expansion | Nicholson 2018; Baker 2014 (corrected 2019) | not modelled | missing mechanism |
| 11 | Mutation rate | 4.4 × 10⁻⁶ per mitosis at a marker locus; ≈ 43.6 substitutions per crypt genome per year ² | Nicholson 2018; Lee-Six et al. 2019 *Nature* 574:532 | 10⁻³ per allele per division | 10³–10⁴× raised (time compression) |
| 12 | Normal crypts carrying a probable driver | ≈ 1 % in middle age | Lee-Six 2019 | not comparable at raised μ | needs physiological μ |

¹ The paper states the unit both as per stem cell and per crypt. Per stem cell is the
reading that reproduces its own conversion times: a ring of N = 7 with λ = 1.3 per stem
cell per year converts in a median of 5.2 years (90 % by 11.5), against 6.3 and 13
reported; per crypt (0.19 per stem cell) would take 36 years.
² 43.6 per year is cited from Lee-Six et al. by secondary sources; the primary text was not
accessible here and should be checked before use.

## What the gaps mean

* **Niche time scale (7, 8).** In the model every niche division displaces a neighbour, so
  stem cells are replaced as often as they divide (about daily). In human colon most
  divisions must leave neighbours in place: λ ≈ 1.3 per year with a cycle of about a day
  or more implies that well under 1 % of niche divisions replace a neighbour. This needs a
  rule change (asymmetric niche divisions), not a parameter tweak.
* **No mutant advantage (9).** Niche cells already cycle at the maximum the ODE allows
  (Wnt and EGF near saturation at the base), so APC loss and KRAS activation add nothing;
  APC⁻/⁻ even loses divisions to misorientation. Mouse data show a strong bias. Either the
  network must give mutant niche cells an edge (e.g. slower wild-type stem cells, so the
  mutant can be faster) or the bias is set as a calibrated parameter.
* **Proliferation profile (2–4).** The model has a mouse-like profile with the fastest
  cycling at the base; human colon has a slow-cycling base and a peak around position 15.
  This is a fit of the Wnt/BMP gradients and the ODE thresholds.
* **Geometry (1).** Human crypts are about twice as tall and three times as wide. 3D
  cost grows with cell number, so a full 3 × 3 patch of human crypts would be about 3×
  slower than now.
* **Time and mutation (10–12).** At human rates, decades must be simulated. The
  agent-based model runs about 1 s (2D) to 15 s (3D) per simulated day, i.e. hours per
  simulated decade per run, and far longer once crypt fission and physiological μ make
  events rare. A hybrid is probably needed: a fast per-crypt (niche-state) model for the
  long quiet phases, and the agent-based model for the spatial phases.

## Results: calibrated human 2D section (`configs/human_2d.yaml`)

Fitted to targets 1–8 only; the niche-competition rows (9) are a test, not a fit.

| # | Quantity | Human target | Calibrated model | Before |
|---|---|---|---|---|
| 1 | Crypt size | 82 cells tall | 81 + base, on a 5 µm grid (400 µm deep) | 40 tall |
| 2 | S-phase index, whole crypt | ≈ 0.10 | 0.13 | ≈ 0.07 |
| 3 | S-phase index at the base | ≈ 0.14 | 0.12 | 0.37 |
| 4 | Peak labelling | ≈ 0.30 at position 15 | 0.31 at position 13 | 0.38 at position 2 |
| 4 | Median labelled position | 20 | 20 | 9 |
| 6 | Stem cells per crypt | ≈ 7 | 7 | 3 |
| 7 | Replacement rate λ | 1.3 per stem cell per year | 1.34 (41 events in 200 days; 0.16 of it from deaths) | ≈ 250 per year |
| 9 | P_R, APC⁻/⁻ | 0.79 [0.75–0.82] (mouse) | **0.74 [0.69–0.79]** | 0.47 |
| 9 | P_R, KRAS* | 0.78 [0.75–0.81] (mouse) | **0.75 [0.70–0.79]** | 0.52 |
| 9 | P_R, TP53⁻/⁻ | 0.48 (p53 R172H, normal colon) | 0.58–0.64 in two batches (wild-type control 0.54–0.57) | 0.58 |
| 9 | P_R, wild-type control | 0.50 | 0.54 [0.48–0.61] | 0.54 |

Niche competition: 160 crypts per genotype (`scripts/niche_competition.py`, tag
`human_2d_final`). It runs in the fast-turnover mode (`--set geometry.niche_replacement=-1`):
P_R reflects how often a clone wins a replacement relative to its neighbours, and at the
human rate of 1.3 replacements per year a single fixation takes years to simulate.

### How the fit works
* **Slow stem cells.** A short-range niche signal from the Wnt-secreting stroma at the
  base restrains EGFR signalling (LRIG1-like; `egfr_restraint`, `niche_length_um`), and
  physiological Wnt blocks at most 60 % of APC-driven β-catenin destruction
  (`wnt_max_inhibition`). Base cells therefore cycle about every 60 h, against about 30 h
  at position 15.
* **The mutant advantage emerges.** Oncogenic KRAS bypasses EGFR and APC loss removes
  β-catenin destruction, so both escape the brake and out-divide their neighbours. That is
  enough for P_R ≈ 0.75 without fitting it.
* **TP53 neutrality** needed two changes: no basal p53 production (`k53_0 = 0`) and five
  times less replication damage (`damage_rate_s = 0.002`). With the default damage,
  damage-induced p53 slowed and killed wild-type stem cells, so p53 loss was advantaged.
  Vermeulen et al. saw that advantage only under colitis, i.e. high damage.
* **Niche turnover.** Most niche divisions now send the daughter out of the niche;
  with probability 0.03 a division may displace a niche neighbour (`niche_replacement`),
  and a lost niche cell is always refilled. Spontaneous apoptosis is off
  (`apoptosis_base = 0`): with it, deaths alone gave λ ≈ 3 per year.

### Open issues
* TP53⁻/⁻ keeps a small residual advantage in one of two batches (P_R 0.64 against 0.54).
* The two niche cells next to the strongest niche signal (position 2) never cycle. They
  resemble reserve stem cells, but the reason is the shape of the signal, not biology.
* The wild-type fixation probability runs slightly above 1/7 (0.17–0.22, intervals
  including 0.14).
* Neutral monoclonal conversion (median 6.3 years) has not been simulated: at human rates
  that is about 6 hours of computing per run. This is a job for the hybrid model.
* Not yet done: the 3D patch at human size, crypt fission, physiological mutation rates
  and the per-crypt model for long time scales.

## Hybrid time scale: the per-crypt niche model

`tumorsim/niche_model.py` keeps, for each crypt, only the genotypes of its 7 stem cells
and simulates them exactly (Gillespie, numba) over decades: 2 million crypts × 80 years in
a few minutes. Stem cell j replaces a neighbour at rate λ·w_j (λ = 1.3 per year), with
fitness w = P_R / (1 − P_R) taken from the calibrated agent model (APC⁻/⁻ 2.43, KRAS* 2.56,
TP53⁻/⁻ 1.33, each relative to its wild-type control). Mutations arise at each stem-cell
division (108 per year in the agent model; mutants divide faster, by the agent model's
measured factors). Crypt fission is 0.7 % per year, 10× for KRAS. A crypt reaching a
chosen state can be handed to the agent model with `seed_abm`, which maps the 7 niche
genotypes onto the 7-slot niche of the human 2D section. `scripts/run_niche_model.py`
makes the checks below; tests in `tests/test_niche_model.py` (including the exact
fixation probability of the biased Moran ring).

![Niche model checks](figures/niche_model.png)

| Check | Model | Data |
|---|---|---|
| Neutral conversion, ring niche | median 5.2 y, 90 % by 11.5 y | Nicholson 2018: 6.3 y, 13 y |
| Neutral conversion, line niche (2D agent model) | median 11.0 y, 90 % by 26.2 y | — |
| Crypts with a fixed hit in APC, KRAS, TP53 or SMAD4 at age 50 | 0.08 % | Lee-Six 2019: ≈ 1 %, all driver genes |
| APC-null crypts per colon (10⁷ crypts), age 50–80 | ≈ 35 (95 % CI 14–72; 7 crypts of 2 × 10⁶) | — |

**Ring vs line.** On a ring, the inferred λ reproduces Nicholson's conversion times, which
is a consistency check (λ was inferred under that model). The line-shaped niche of the 2D
agent model converts about twice as slowly at the same λ; matching the observed times
there needs λ ≈ 2.6 per year (inside Nicholson's interval, 0.65–2.7), i.e. a niche
replacement probability of about 0.06 instead of 0.03. The niche model uses the ring.

**Mutation rates.** Nicholson et al.'s measured rate for losing a marker gene, 4.44 × 10⁻⁶
per division, predicts 15 % of crypts with a fixed driver hit at age 50 and about 260,000
APC-null crypts per colon by 60: far above the ≈ 1 % of Lee-Six et al. So the driver genes
mutate much more slowly than that marker. The rates used instead are estimated from the
genome-wide substitution rate (≈ 43.6 per crypt per year, Lee-Six 2019, via a secondary
source) × coding length × the share of changes that inactivate the gene: APC 5 × 10⁻⁶,
TP53 2.5 × 10⁻⁶, SMAD4 1.7 × 10⁻⁶, MLH1 2.4 × 10⁻⁶, B2M 7.5 × 10⁻⁷ per allele per year,
KRAS 2.3 × 10⁻⁸ (≈ 10 activating substitutions). They are order-of-magnitude estimates,
not fits; the 0.08 % they give sits below Lee-Six's 1 % as it must, since most drivers
they found in normal crypts are in genes the model does not have.

**Still open.** The APC-null count per colon (tens) has no direct data to check against
yet; it should be compared with dysplastic aberrant-crypt-focus and adenoma counts.

## A full hybrid run (`scripts/run_hybrid.py`)

One colon, 10⁷ crypts, followed from birth to age 60 in the niche model at human rates;
every crypt whose niche was then APC-null was handed to the human 2D agent model (as the
middle of three crypts, same mutation rates) and followed for 90 days.

**Colon at 60.** 0.105 % of crypts carry a fixed hit in a driver gene, and 5,413 have one
APC allele hit in every stem cell. **28 crypts are APC-null**, having become so between
ages 10 and 60 (median 47). All 28 carry APC loss alone; one also has an MLH1 first hit in
5 of its 7 stem cells. None carries KRAS.

**Spatial phase.** In all 28, the APC-null stem cells convert the whole crypt within about
5 days (base and walls 5.1 days, whole epithelium 5.3, median). The crypt stays a
monolayer: misoriented divisions put about 22 cells a day off the layer, where they die by
anoikis (about 2,000 per crypt over 90 days, never more than 5 off the layer at once), and
T and NK cells kill about 230 cells per crypt. No crypt reaches the adenoma milestone, and
no new mutation arises in 90 days at human rates. These are stable dysplastic crypts,
like aberrant crypt foci, which is what APC loss alone should give.

**What this showed was missing.** Progression needs a second driver, and at human rates
a 7-cell APC-null niche practically never gets one: KRAS activation arrives at about
6 × 10⁻⁷ per crypt per year. In the colon, adenomas grow first, mainly by crypt fission,
and the larger lesion then collects further hits.

## Lesion growth by APC-driven crypt fission

APC-null crypts now divide `apc_fission_factor` times faster than normal ones (crypt
lineage labels make a lesion the set of APC-null crypts descended from one crypt). Baker
et al. 2014 report adenoma crypts dividing "at least an order of magnitude" faster; their
2019 correction lowered the normal rate to 0.009 per crypt per year (close to Nicholson's
0.0068) but gave no revised adenoma value. So the factor was calibrated to screening
colonoscopy: at 50–59, average-risk cohorts have an adenoma in about 14–33 % of people
(roughly 0.15–0.4 per person, detection from about 2 mm ≈ 600 crypts at ≈ 2 × 10⁴ crypts
per cm²) and an advanced adenoma (≥ 1 cm, ≈ 16,000 crypts) in about 2.4–4.1 %.

| APC fission | Colons (10⁷ crypts) | Lesions at 60 | ≥ 600 crypts | ≥ 16,000 crypts | Lesions with a 2nd driver |
|---|---|---|---|---|---|
| 10× | 1 | 40 | 0 | 0 | 0 |
| 15× | 2 | 33 | 0.5 | 0 | 0 |
| **20× (adopted)** | 2 | 24.5 | 0.5 | 0 | 0 |
| 25× | 2 | 27.5 | 2.5 | 0 | 0 |
| 30× | 1 | 31 | 5 | 1 | 0 |
| 100× | 1 | 13 | 9 | 7 | 4 (lesions engulf whole batches) |

**Lesion-level simulation.** Progression is too rare to see in a handful of colons, so
`LesionPopulation` follows lesions on their own: 100 colons' worth (28 initiations per
colon, at the initiation ages of the first hybrid run), each grown crypt by crypt from one
APC-null crypt (fission adds crypts; normal neighbours' fission removes them), with full
mutation, to age 80 (`scripts/run_hybrid.py lesions`).

| Age | People with an adenoma ≥ 600 crypts | Adenomas per person | Advanced (≥ 16,000) | A crypt with APC + KRAS | + TP53⁻/⁻ | + SMAD4⁻/⁻ |
|---|---|---|---|---|---|---|
| 50 | 0 % | 0 | 0 % | 0 % | 0 % | 0 % |
| 60 | **28 %** | **0.36** | 0 % | 0 % | 0 % | 0 % |
| 70 | 55 % | 0.86 | 0 % | 0 % | 0 % | 0 % |
| 80 | 93 % | 2.4 | 17 % | 2 % | 4 % | 1 % |

At 60 the model matches screening (14–33 %, 0.15–0.4 per person), which the colon-level
calibration was not fitted to in this form. Progression to a second driver appears in a
few percent of people by 80, the order of lifetime colorectal cancer risk (≈ 4–5 %).

**Spatial phase for the advanced crypts.** The 7 crypts carrying APC loss and KRAS at 80
(from 2 lesions) were handed to the human 2D agent model inside an APC-null lesion. All 7
reach the adenoma milestone in about 4 days and grow 316–387 cells into the crypt lumen by
day 90, with no invasion and about 2,000 immune kills. APC loss alone (the 28 crypts
above) never forms an adenoma. The hybrid now carries a lesion from initiation over
decades to a spatial adenoma.

**What was wrong with one growth rate.** The age curve was too steep: no adenomas at 50, a
realistic 28 % at 60, 93 % at 80, whereas screening finds about 12 % in the 40s and fewer
than half of people beyond 70. One exponential rate cannot give that shape.

## The adenoma age curve: variable, saturating growth

Two changes (`NicheModelParams`):
* **Variable growth.** Each lesion draws its own APC fission factor, log-normal with
  median `apc_fission_factor` and spread `apc_fission_sigma`.
* **Saturating growth.** Fission slows as the lesion grows, by 1 / (1 + crypts /
  `lesion_saturation_crypts`), so many lesions stop small.

**Targets** (screening colonoscopy, average risk, sex-averaged): advanced adenoma (≥ 1 cm,
≈ 10⁴ crypts) ≈ 2 % in the 40s (Korean, Israeli and US cohorts, 1–2 %), ≈ 4.5 % in the
50s (Austria, Ferlitsch et al. 2011, 4.0 % at 50–54; Bavaria 5.9 % at 55–59), ≈ 7.8 % in
the 60s and ≈ 9.5 % in the 70s (Bavarian screening colonoscopy, PLoS ONE 2011, 180,904
screening colonoscopies, Table 2); any adenoma (≥ ≈ 2 mm, 600 crypts) ≈ 12 % in the 40s
and ≈ 18 % in the 50s. No sourced any-adenoma figures for the 60s and 70s were found, so
they are not targeted. Crypt counts per adenoma size are uncertain within about 2×.

**Fit.** Lesion size depends only on crypt fissions and losses, not on the stem cells
inside, so the three parameters were fitted with a fast birth–death model of lesion size
(`lesion_sizes`; 2 × 300 colons per point, 144 + 80 grid points), then checked with the
full lesion simulation (300 colons, stem cells and mutation included):

| Age | Any adenoma: data | model | Advanced: data | model | One rate (20×), advanced |
|---|---|---|---|---|---|
| 45 | 12 % | 6 % | 2 % | 0.7 % | 0 % |
| 55 | 18 % | **18 %** | 4.5 % | 2.0 % | 0 % |
| 65 | — | 40 % | 7.8 % | **5.7 %** | 0.3 % |
| 75 | — | 67 % | 9.5 % | 12 % | 18 % |
| 80 | — | 77 % | — | 15 % | 33 % |

Fitted values: median factor **6**, spread **1.0** (mean factor ≈ 10, in line with Baker's
"at least an order of magnitude"), saturation **1,500 crypts**. The full simulation agrees
with the fast model (e.g. advanced 5.7 % vs 5.5 % at 65; any adenoma 40 % vs 42 %).

![Adenoma prevalence by age](figures/adenoma_age_curve.png)

**Progression.** With the fitted growth, a crypt with APC loss and KRAS appears in 0.3 % of
people by 65 and 1 % by 80, and APC with TP53 or SMAD4 loss in 0.3–0.7 % by 80. That is
below the lifetime colorectal cancer risk (≈ 4–5 %), as expected for a model with only
four driver genes. Crypts with APC loss and KRAS form adenomas in the agent model.

**Open issues.**
* The curve is still somewhat too steep: too few adenomas in the 40s (6 % vs 12 %; advanced
  0.7 % vs 2 %) and slightly too many advanced ones in the 70s (12 % vs 9.5 %). The
  residual probably comes from initiation, not growth: initiation ages are taken from
  one colon (28 events, median 47) at order-of-magnitude mutation rates, and earlier
  initiations would flatten the curve.
* Size thresholds rest on a crypt-density estimate that is uncertain within about 2×.
* Any-adenoma prevalence in the 60s and 70s is predicted (40 % and 67 %), not checked.
* The agent model's spatial phase lasts 90 days and has no crypt fission, so it shows
  each lesion's immediate fate, not years of adenoma growth.

## Proposed order

1. ~~Niche turnover (targets 6–8)~~ done in 2D (λ; conversion time still to test).
2. ~~Proliferation profile (targets 2–5)~~ done in 2D.
3. ~~Mutant niche advantage (target 9)~~ emerges in 2D for APC and KRAS.
4. ~~Geometry scaled to human crypts (target 1)~~ done in 2D; the 3D patch is next.
5. ~~The hybrid time-scale model (targets 8, 10–12)~~ niche model with variable,
   saturating APC-driven fission fitted to screening prevalence by age; the hybrid
   carries lesions to spatial adenomas. Next: initiation ages from several colons (or a
   fitted initiation rate), crypt fission in the agent model, and the 3D patch at human
   size.
