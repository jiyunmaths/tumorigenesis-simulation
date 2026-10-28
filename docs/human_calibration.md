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
calibration was not fitted to in this form. A crypt with a second driver appears in a few
percent of people by 80. That is a precursor frequency, not a cancer endpoint, so it is not
compared with colorectal cancer incidence.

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
≈ 11,800 crypts) ≈ 2 % in the 40s (Korean, Israeli and US cohorts, 1–2 %), ≈ 4.5 % in the
50s (Austria, Ferlitsch et al. 2011, 4.0 % at 50–54; Bavaria 5.9 % at 55–59), ≈ 7.8 % in
the 60s and ≈ 9.5 % in the 70s (Bavarian screening colonoscopy, PLoS ONE 2011, 180,904
screening colonoscopies, Table 2); any adenoma (≥ 2 mm, ≈ 470 crypts) ≈ 12 % in the 40s
and ≈ 18 % in the 50s. No sourced any-adenoma figures for the 60s and 70s were found, so
they are not targeted. Crypt counts per adenoma size are uncertain within about 2×.

**The advanced endpoint.** Clinically (Kolligs et al. 2011), an advanced adenoma is ≥ 10 mm
*or* has high-grade dysplasia *or* villous / tubulovillous histology. The model now
computes this endpoint itself. Each lesion gains advanced histology for good at a hazard
`histology_rate_per_year` × (crypts / 4,241)^`histology_size_exponent` per year (4,241
crypts ≈ 6 mm). This is phenomenological: it ties histology to size and time, not to
drivers, and it does not change growth. A person has a clinical advanced adenoma if any
lesion is ≥ 10 mm or any adenoma has advanced histology. The fast model and the crypt-level
lesion simulation both track each lesion's exposure ∫ (n / 4,241)^β dt, so the
probability of advanced histology, 1 − exp(−rate × exposure), is computed exactly per
person rather than drawn.

**Histology data.** Lieberman et al. 2008 (Gastroenterology 135:1100; 13,992 average-risk
screening colonoscopies) classify people by their largest polyp and report advanced
histology by component (Table 3a). Among people with an adenoma, leaving out serrated
lesions (another pathway) and cancers, advanced histology (villous or high-grade dysplasia)
is 45 / 1,862 = 2.4 % for a largest adenoma of 1–5 mm, 62 / 794 = 7.8 % for 6–9 mm and
249 / 737 = 33.8 % for ≥ 10 mm. The model reads the same per-person quantity, by largest
adenoma, pooled over the cohort's age bands (< 50, 50s, 60s, ≥ 70 weighted 1,075 / 6,770 /
3,877 / 2,270). Pathologists read villous change inconsistently (Tsai & Strum 2011 report
10 % of ≤ 5 mm and 27 % of 6–9 mm polyps; Butterly et al. 2006 1.7 % of ≤ 4 mm and 10.1 %
of 5–10 mm adenomas), so the histology targets are also fitted at half and twice these
values (`HIST_SCALES`).

An earlier version had no histology and compared size ≥ 10 mm with an assumed share
(0.31–0.94) of the clinical prevalence; whether lesions had to stop growing depended on
that share. The histology fit replaces it.

**Initiation.** Lesion start ages are pooled from five colons (10⁷ crypts each) run to age
80 without APC-driven fission, logging the age at which each crypt lineage first became
APC-null (`colon --tag initiations`): 352 initiations, 70 per colon by 80 (40 by 60), at a
rate rising with age (0.6, 3.4, 4.2, 6.8, 13, 12, 14, 16 per colon per decade from birth).
The niche model's second hit now follows the agent model (`genotype.mutate`): a point
mutation, raised by MMR loss, plus LOH, which is not. It used to multiply LOH by the MMR
factor (1,000 μ instead of 110 μ once MLH1 is lost; 10 μ instead of 11 μ otherwise), and a
test now checks the two models against each other. The pool under the old rule had 306
initiations; the new one has 15 % ± 9 % more with the same age distribution
(Kolmogorov–Smirnov p = 0.59), which the initiation multiplier absorbs. An earlier fit drew
start ages from a single colon run only to 60, so no lesion could start after 60; that was
wrong for prevalence at 65–80. Lesions per colon are Poisson, with a
mean scaled by an initiation-rate multiplier, since the initiation rate rests on the
order-of-magnitude mutation rates. The pooled ages are tracked in
`configs/lesion_initiations.json` (written by `run_hybrid.py pool-initiations`), so fits do
not depend on untracked outputs.

**Prevalence alone cannot separate growth from initiation.** Fitting growth and an
initiation multiplier to the six prevalence targets with a fast birth–death model of lesion
size (`lesion_sizes`; `run_hybrid.py fitgrowth`) leaves a ridge: fewer initiations trade
off against more variable growth, and settings from (factor 2, spread 2.0, saturation 400,
initiation ×0.25) to (factor 4, spread 1.2, saturation 1,200, initiation ×0.5) score within
sampling noise. The interior point of that ridge (factor 3, spread 1.4, saturation 800,
initiation ×0.5) also fails the growth check below: it predicts that **no** 6–9 mm
adenoma grows over 2.3 years, because early saturation stalls lesions at that size, and
that is what led to lesion arrest.

**Size and growth data, and how they may be used.** Neither data set matches the model's
read-out closely enough to be a fitting target:

* *Size mix.* Tsai & Strum (2011; 75 / 18 / 7 % ≤ 5 / 6–9 / ≥ 10 mm of 1,361 polyps)
  includes non-adenomatous polyps and records the most advanced lesion per patient, while
  the model counts every adenoma. No adenoma-only size distribution with a matching
  sampling rule was found, so the model's size mix is **reported, not fitted**.
* *Growth.* On repeat CT colonography (Pickhardt et al. 2013, Lancet Oncol; 306 polyps of
  6–9 mm, mean age 57, mean interval 2.3 years), 52 of the 107 proven adenomas grew by
  ≥ 20 % volume a year. Removal was prompted by growth, so proven adenomas are enriched for
  growers, and 174 polyps had no histology. Of the 68 growers among all 306 polyps, at most
  15 lie outside the proven adenomas; if 40–60 % of 6–9 mm polyps are adenomas, the growth
  fraction among all of them is ≈ 0.28–0.54. That **band is a consistency filter**, not a
  target (`GROWTH_BAND` in `run_hybrid.py`; figures from secondary summaries of the paper).
  The study annualizes volume change linearly against baseline (203 % over 16 months is
  reported as 153 % a year), so a lesion "grew" if its volume rose by ≥ 0.2 × 2.3 = 46 %
  over the follow-up, i.e. its crypt count by ≥ 1.46^(2/3) ≈ 1.29; "shrank" is ≤ 0.54^(2/3)
  ≈ 0.66. An earlier version compounded 20 % a year and missed lesions just above the
  threshold.

Crypt counts per size come from one density, 1.5 × 10⁴ per cm² (2 mm ≈ 470 crypts, 6 mm ≈
4,240, 10 mm ≈ 11,800); volume scales as crypts^(3/2).

**Lesion arrest.** At rate `lesion_arrest_per_year` a growing lesion stops its APC-driven
extra fission for good and then drifts at the normal crypt rate (birth = death, no
saturation). The same rule (`lesion_boost`) runs in the fast size model, the lesion
simulation and the colon-scale niche model, and tests check that the fast and lesion models
agree with arrest enabled. An earlier version let arrested lesions keep the saturation
term in the fast model only, so the fitting and full models differed.

**The fit** (`run_hybrid.py fitgrowth`, results in `outputs/hybrid/growth_fit_v7.json`).
Growth (factor 3–50, spread 0.25–1.4, saturation 800–3 × 10⁴), arrest (0–0.4 per year),
the initiation multiplier (×0.125–8), the histology rate (0.001–0.512 per year at 6 mm,
doubling) and the histology size exponent β (0–2) span 151,200 settings, each scored with
the fast size model over 4 × 1,000 colons. All multipliers and histology parameters of a
growth setting share one set of lesions: multipliers by thinning the lesions drawn at the
largest one (thinning a Poisson count keeps it Poisson), histology because it does not
change sizes. Every growth setting with a row within 3 × the cutoff of the best at any
histology scale (156 settings, 54,600 rows) is re-scored on fresh seeds, so the selection
does not reuse the noise it selected on; everything below is from that second stage.

* *Loss.* Squared misfit to nine targets (clinical advanced prevalence at 45, 55, 65, 75;
  any adenoma at 45, 55; advanced histology for the three largest-adenoma classes), each
  with an assumed tolerance of 0.3 × target + 0.5 points. The tolerances are not measured
  standard deviations, and settings are whole parameter points rather than profiles over
  nuisance parameters, so the loss is **not a likelihood** and the cutoff is **not a
  confidence region**. A setting "fits" if its loss is within a heuristic Δ = 4 of the best
  at that histology scale (about one target off by two more tolerances than the best
  setting); results are also shown at Δ = 2 and 8.
* *Simulation noise.* The colons of each replicate are split into 10 blocks (40 in all),
  shared by every setting through common seeds. A bootstrap resamples the same blocks for
  every setting, recomputes the loss of the averaged read-outs (histology as a ratio of
  summed numerators and denominators) and subtracts that draw's minimum over settings,
  giving the SD of Δloss and the fraction of draws in which a setting stays within the
  cutoff. The SD of Δloss is about 0.5–0.6 (at most 1.4) among settings that fit.
* *Growth.* Growth among 6–9 mm lesions at 57 does not depend on the initiation multiplier
  or histology, so it pools every lesion of every replicate: 90–13,000 lesions per growth
  setting, with a 95 % Wilson interval. A setting is "growth-consistent" if that interval
  overlaps the band.

**Results by histology scale.**

| Histology targets | × 0.5 | × 1 (primary) | × 2 |
|---|---|---|---|
| Fit (Δ ≤ 4) | 112 | 72 | 115 |
| … and growth-consistent: Δ ≤ 2 / 4 / 8 | 7 / 32 / 99 | 2 / 15 / 97 | 4 / 18 / 139 |
| Growth factor (Δ ≤ 4, consistent) | 3–30 | 3–20 | 3–30 |
| Spread | 0.25–1.4 | 1.0–1.4 | 0.25–1.4 |
| Saturation | 3,000–3 × 10⁴ | 3,000–3 × 10⁴ | 3,000–3 × 10⁴ |
| Initiation multiplier | ×0.125–8 | ×0.125–8 | ×0.125–8 |
| Arrest per year | 0–0.2 | 0.025–0.2 | 0.05–0.2 |
| Histology rate per year at 6 mm | 0.001–0.002 | 0.002–0.004 | 0.008–0.016 |
| Histology size exponent β | 0.5–1.5 | 0.5–1.5 | 1.0–2.0 |
| Best consistent Δ with no arrest | 3.9 | 5.9 | 5.9 |
| Size ≥ 10 mm, share of clinical advanced | 0.89–0.99 | 0.86–0.97 | 0.57–0.94 |

The ranges are among the grid values accepted, not biological bounds; several reach the
edge of the grid (initiation ×0.125 and ×8, growth factor 3, spread 0.25 and 1.4,
saturation 3 × 10⁴, histology rate 0.001, β = 2), so values beyond it are not excluded.

* **Size carries most of the clinical endpoint.** With histology fitted to Lieberman et
  al., adenomas ≥ 10 mm account for 86–97 % of clinical advanced prevalence across the
  primary ensemble; histology in smaller adenomas adds the rest. Only if pathologists call
  advanced histology twice as often does that share fall to 57 %. This settles the
  ambiguity of the earlier size-share fit at the high end (it was 0.31–0.94).
* **Growth and initiation are still not separable.** At every scale, fits span up to a
  10-fold range of growth factor and a 64-fold range of initiation.
* **Arrest is favoured, not established.** At the primary scale the best fit without
  arrest is at Δ = 5.9, outside the heuristic cutoff of 4 but inside 8; at half the
  histology targets it is at 3.9, just inside. Among the grid values tested, accepted
  positive arrest rates are 0.025–0.2 per year, and 0.4 per year has no growth-consistent
  fit near the best.
* **Histology grows with size about linearly.** β = 1 is in every scale's best fit; the
  rate scales with the histology targets, 0.002–0.004 per year at 6 mm for the primary
  ones (a 6 mm adenoma held for 10 years has a 2–4 % chance).
* **The growth data still exclude stalling growth.** Settings that fit prevalence best
  without the growth check let lesions saturate or vary so much that few 6–9 mm adenomas
  still grow; they are excluded. Accepted fits sit at the lower end of the band (25–35 %).

The default fit is E01, the best at the primary scale: factor 3, spread 1.4, saturation
3,000, initiation ×1, arrest 0.1 per year, histology 0.004 × (n / 4,241) per year
(Δ = 0.5). It gives clinical advanced 2.4 / 4.5 / 7.4 / 11.0 % at 45–75 (data 2 / 4.5 /
7.8 / 9.5 %), any adenoma 9 / 17 % at 45 / 55 (12 / 18 %) and advanced histology 1.9 / 7.9 /
33.2 % by largest adenoma (2.4 / 7.8 / 33.8 %), with 27 % of 6–9 mm adenomas growing
(95 % interval 25–29 %). `NicheModelParams` defaults are that fit, and a test checks that
the two agree. The ensemble in `configs/lesion_fits.json` holds the 65 settings that fit
at one or more scales, each with its Δloss, bootstrap SD and within-cutoff fraction at each
scale and its growth fraction. Six representatives span it: the default, the best at × 0.5
(E16) and × 2 (E20), both the default's growth with another histology rate, and the fits
with the lowest and highest initiation and the lowest arrest. Full lesion simulations of
each (300 colons, seed independent of the fit):

| | Data | E01 (default) | E16 (best × 0.5) | E20 (best × 2) | E17 | E29 | E63 |
|---|---|---|---|---|---|---|---|
| Factor, spread, saturation | | 3, 1.4, 3,000 | 3, 1.4, 3,000 | 3, 1.4, 3,000 | 20, 1.0, 3,000 | 3, 1.0, 3 × 10⁴ | 6, 1.0, 3,000 |
| Initiation, arrest | | ×1, 0.1 / yr | ×1, 0.1 / yr | ×1, 0.1 / yr | ×0.125, 0.1 / yr | ×8, 0.1 / yr | ×0.25, none |
| Histology rate, β | | 0.004, 1 | 0.002, 1 | 0.008, 1 | 0.002, 1 | 0.002, 0.5 | 0.002, 1 |
| Lesions per colon by 80 | | 71 | 71 | 71 | 9 | 564 | 18 |
| Any adenoma, 45 / 55 | 12 / 18 % | 11 / 17 % | 11 / 17 % | 11 / 17 % | 12 / 18 % | 6 / 12 % | 6 / 13 % |
| Any adenoma, 65 / 75 / 80 | — | 25 / 34 / 39 % | 25 / 34 / 39 % | 25 / 34 / 39 % | 26 / 35 / 39 % | 19 / 29 / 34 % | 29 / 44 / 51 % |
| Clinical advanced, 45 / 55 / 65 / 75 | 2 / 4.5 / 7.8 / 9.5 % | 1.9 / 5.1 / 8.8 / 12.9 % | 1.8 / 4.9 / 8.4 / 12.3 % | 2.1 / 5.5 / 9.5 / 13.9 % | 1.8 / 4.9 / 8.5 / 10.9 % | 1.7 / 3.8 / 4.3 / 7.0 % | 0.7 / 2.1 / 5.9 / 11.8 % |
| … of which ≥ 10 mm | | 1.7 / 4.7 / 8.0 / 11.7 % | same | same | 1.7 / 4.7 / 8.0 / 10.0 % | 1.7 / 3.7 / 4.0 / 6.3 % | 0.7 / 2.0 / 5.7 / 11.3 % |
| Size mix ≤ 5 / 6–9 / ≥ 10 mm (report) | polyps: 75 / 18 / 7 % | 48 / 25 / 27 % | same | same | 39 / 36 / 25 % | 57 / 14 / 29 % | 54 / 34 / 12 % |
| APC + KRAS crypt by 80 | — | 1.7 % | same | same | 1.0 % | 0.3 % | 1.0 % |

The full simulations follow the fast model within their noise (SD ≈ 2 points at 10 % with
300 colons), though most sit above the 75-year target. The fast model's growth fractions
(from hundreds to thousands of lesions) are the growth check; the full simulations follow
only 6–19 lesions of 6–9 mm each, too few to check growth.

![Adenoma prevalence by age](figures/adenoma_age_curve.png)

**Progression.** Across the representatives, a crypt carrying APC loss and KRAS appears in
0.3–1.7 % of people by 80 (1–5 of 300 colons each, too few to rank the fits), and APC with
TP53 or SMAD4 loss in up to about 2 %. These are precursor frequencies. The model has four
driver genes and no step from them to invasive cancer, so they are **not** compared with
colorectal cancer incidence and do not validate malignant progression; that needs a cancer
endpoint in the model. Histology here is phenomenological and is not linked to these
drivers. Downstream predictions should be shown across the ensemble, not from the default
alone. Crypts with APC loss and KRAS form adenomas in the agent model (all 12 handed over in
earlier runs).

**Open issues.**
* Histology is tied to size and time only. A mechanistic version would link high-grade
  dysplasia and villous change to drivers inside the lesion; the model's rate of KRAS
  inside lesions looks far below adenoma data (*ras* mutations, mostly KRAS, in 9 % of
  adenomas < 1 cm and 58 % of those > 1 cm; Vogelstein et al. 1988, NEJM), which that work
  would have to address first.
* The histology targets come from one cohort, per person by largest polyp; its adenoma
  denominators are derived (tubular adenoma plus advanced histology per group).
* Most fits fall short of any-adenoma prevalence in the 40s (6–11 % against 12 %), and the
  full simulations overshoot clinical advanced at 75.
* Separating growth from initiation needs data that measure one of them directly: an
  adenoma-only size distribution counting every lesion, growth on repeat imaging without
  selective removal, or lesion counts per person by age.
* The cutoff is heuristic. A coverage statement would need a likelihood for the screening
  data (cohort sizes and between-cohort spread) and profiling over nuisance parameters.
* Accepted fits reach several edges of the grid (listed above), so the ensemble's ranges
  are lower bounds on the true spread.
* Regression is not modelled: 28 % of all 6–9 mm polyps shrank on CT colonography, and no
  model lesion shrinks that much in 2.3 years. Part of that may be measurement variability.
* The niche model omits the agent model's DNA-damage term on point mutations; damage is
  small in the human configuration.
* The size thresholds rest on a crypt density uncertain within about 2×.
* The agent model's spatial phase lasts 90 days and has no crypt fission, so it shows
  each lesion's immediate fate, not years of adenoma growth.

## A cancer endpoint, predicted

Goal: predict colorectal cancer incidence from drivers, without fitting it, and compare
with SEER 1975–1979 (before screening; Rutter et al. 2018, Table 2, colon + rectum averaged
over sex). Cancer starts when a lesion crypt loses both TP53 and SMAD4 on top of APC (the
agent model's invasion rule, `genotype.invasive`) and is diagnosed after a preclinical
sojourn (Weibull, shape 5 as in CRC-SPIN, mean 2 or 3 years; CRC-SPIN's posterior means are
1.75 colon and 2.13 rectum, TAMACS 2.85). `run_hybrid.py genetics` reads drivers inside
adenomas, `incidence` predicts incidence, `incidence-summary` pools runs and draws the
figure.

**Drivers inside adenomas.** With normal-crypt mutation rates lesions almost never gain
them (no adenoma < 1 cm and 0–4 % of those ≥ 1 cm carry KRAS in ≥ 10 % of cells; almost none
loses TP53 or SMAD4), so the invasion rule would almost never fire. Two lesion-only factors
were added, calibrated to adenoma genetics, not to incidence:
* `adenoma_mutation_factor` M: adenoma crypts are enlarged and proliferative throughout, so
  they hold far more mutating cells than a normal crypt's 7 stem cells;
* `adenoma_loh_factor` C: chromosomal instability adds LOH of any intact SMAD4 allele (18q;
  `CIN_GENES`) at C × the normal LOH rate. Not TP53, whose 17p loss is late ("usually only
  in carcinomas"), nor MLH1, whose loss is a separate pathway (an earlier version that let
  CIN remove MLH1 turned lesions into mutators).

Defaults 1 and 0 leave all results above unchanged; the calibrated values are tracked per
fit in `configs/adenoma_genetics.json`.

Targets (cells carrying the driver ≥ 10 %, adenomas pooled at 55, 65 and 75): KRAS in about
20 % of adenomas < 1 cm and 55 % ≥ 1 cm (ras in 9 % and 58 %, Vogelstein et al. 1988; KRAS in
31 % of non-advanced and 57.5 % of advanced adenomas, Pathol Oncol Res 2012); 18q loss in
11–13 % of early and 47 % of advanced adenomas; 17p loss rare. Sweeps over M and C (default
fit E01, 300 colons each, `outputs/hybrid/genetics/sweep*`):

| M, C | KRAS < 1 / ≥ 1 cm | SMAD4 hit < 1 / ≥ 1 cm | TP53 hit < 1 / ≥ 1 cm | People with invasion by 80 |
|---|---|---|---|---|
| 1, 0 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0 % |
| 30, 0 | 0.01 / 0.20 | 0.03 / 0.00 | 0.01 / 0.00 | 4.7 % |
| **30, 0.6** | **0.01 / 0.28** | **0.24 / 0.12** | **0.00 / 0.00** | **9.0 %** |
| 30, 1 | 0.01 / 0.20 | 0.46 / 0.44 | 0.03 / 0.00 | 10 % |
| 100, 0 | 0.02 / 0.50 | 0.02 / 0.14 | 0.12 / 0.22 | 43 % |
| 300, 0 | 0.14 / 0.91 | 0.49 / 0.64 | 0.65 / 0.76 | 99 % |
| Data | ≈ 0.2 / 0.55 | 0.12 / 0.47 (18q) | rare (17p) | |

M is bounded from both sides: below ×30 KRAS in large adenomas falls further short, and at
×100 TP53 loss in adenomas is no longer rare (12–22 %). M = 30; C = 0.6 matches 18q loss
pooled over adenomas (0.21 against 0.19, the data's two classes weighted by the model's size
mix). The calibration is partial: KRAS in small adenomas stays near 0 % (about 20 %
observed) and KRAS in large ones at 20–28 % (55 %), and SMAD4 loss has no size gradient
(0.24 / 0.12 against 0.12 / 0.47), because without selection a SMAD4 loss never expands into
a clone that bulk DNA would see; a real 18q loss gradient implies selection, which is not
modelled.

**Predicted incidence** (default fit E01, M = 30, C = 0.6, 3,000 colons to 85; nothing
fitted to incidence; cases in brackets):

| Age | Model, sojourn 2 y | Model, sojourn 3 y | SEER 1975–79 (tolerance) |
|---|---|---|---|
| 20–49 | 15.6 [14] | 14.5 [13] | 6.8 (3.4–10.1) |
| 50–59 | 101 [30] | 81 [24] | 70 (48–91) |
| 60–69 | 188 [55] | 194 [57] | 168 (129–207) |
| 70–84 | 386 [164] | 373 [159] | 344 (291–403) |

![Predicted colorectal cancer incidence](figures/crc_incidence.png)

At 60–84 the prediction falls within SEER's tolerance at both sojourn times, and at 50–59
with a 3-year sojourn; below 50 it is about twice too high. 7 % of people have an invasive
crypt by 80 and about 6 % a diagnosed cancer. SEER also counts cancers from the serrated
pathway (often put at 15–30 %), which this model does not produce, so a model of the
conventional pathway alone should sit somewhat below SEER; here it sits 10–25 % above in the
older bands.

**How much weight this carries.** The agreement is a prediction in the sense that no
parameter was tuned to incidence, but it is not a strong test:
* incidence depends steeply on M (4.7 % with invasion by 80 at M = 30, C = 0; 43 % at
  M = 100), and M is pinned only by a bracket between two loose constraints;
* the adenoma calibration is partial (KRAS too low, no 18q size gradient);
* it is one growth fit (E01); the other representative fits, each calibrated in the same
  way, spread by up to 1.7× (below);
* Poisson error is 18–27 % in the bands below 70.

**Across the ensemble.** The same procedure for the representative fits of
`configs/lesion_fits.json`: M and C from adenoma genetics alone (sweeps over M ∈ {10, 30,
100} and C ∈ {0.3, 0.6, 1}, 300 colons each, `outputs/hybrid/genetics/sweep_<fit>`), then
incidence from 6 × 500 colons (seeds 101–106, `outputs/hybrid/incidence/ensemble/<fit>`,
pooled by `incidence-summary --tag ensemble/<fit> --figure none`; `incidence-ensemble`
draws the figure below).
E16 and E20 share E01's growth and differ only in the histology hazard, which does not
enter the lesion simulation or its random numbers, so their drivers and incidence are
E01's exactly.

| Fit | Growth: factor, σ, K, initiation, arrest | M, C | KRAS < 1 / ≥ 1 cm | SMAD4 hit < 1 / ≥ 1 cm (pooled, target) | TP53 hit < 1 / ≥ 1 cm |
|---|---|---|---|---|---|
| E01, E16, E20 | 3, 1.4, 3,000, ×1, 0.1 | 30, 0.6 | 0.01 / 0.28 | 0.24 / 0.12 (0.21, 0.19) | 0.00 / 0.00 |
| E17 | 20, 1.0, 3,000, ×0.125, 0.1 | 30, 0.6 | 0.00 / 0.26 | 0.20 / 0.18 (0.19, 0.23) | 0.01 / 0.00 |
| E29 | 3, 1.0, 30,000, ×8, 0.1 | 30, 0.6 | 0.04 / 0.43 | 0.23 / 0.17 (0.22, 0.20) | 0.01 / 0.03 |
| E63 | 6, 1.0, 3,000, ×0.25, 0 | 30, 0.45 | 0.03 / 0.30 | 0.13 / 0.25 (0.15, 0.19) | 0.06 / 0.03 |
| Data | | | ≈ 0.2 / 0.55 | 0.12 / 0.47 (18q) | rare (17p) |

The bracket on M is the same for every fit: at M = 10 KRAS in adenomas ≥ 1 cm is 4–20 %,
and at M = 100 TP53 loss reaches 7–30 % of adenomas (37–92 % of people with an invasive
crypt by 80), so M = 30 throughout. SMAD4 loss rises steeply with C (pooled 0.03–0.11 at
0.3, 0.42–0.62 at 1), so C is 0.6 except for E63, where 0.3 and 0.6 straddle the target
and 0.45 was added. E63's TP53 hits (3–13 % across C at M = 30) are the highest of the four
at that M: its lesions never arrest. The values are in `configs/adenoma_genetics.json`.

Predicted incidence (per 100,000 per year; sojourn 2 y / 3 y, cases at 2 y in brackets;
3,000 people per fit):

| Age | E01, E16, E20 | E17 | E29 | E63 | SEER 1975–79 (tolerance) |
|---|---|---|---|---|---|
| 20–49 | 16 / 14 [14] | 14 / 13 [13] | 14 / 12 [13] | 4 / 4 [4] | 6.8 (3.4–10.1) |
| 50–59 | 101 / 81 [30] | 114 / 111 [34] | 125 / 118 [37] | 70 / 54 [21] | 70 (48–91) |
| 60–69 | 188 / 194 [55] | 205 / 181 [60] | 267 / 225 [78] | 255 / 241 [75] | 168 (129–207) |
| 70–84 | 386 / 373 [164] | 356 / 341 [151] | 543 / 523 [226] | 592 / 565 [248] | 344 (291–403) |
| Diagnosed by 80 | 6.4 % | 6.4 % | 8.7 % | 8.4 % | |

![Predicted incidence across the representative fits](figures/crc_incidence_ensemble.png)

* E01 and E17, which differ eightfold in initiation and sevenfold in growth factor, predict
  nearly the same incidence: within SEER's tolerance at 60–84, 1.2–1.6× SEER at 50–59
  and 2× too high below 50.
* E29 (8× initiation, saturation 30,000) and E63 (no arrest) predict 1.5–1.7× SEER at
  70–84 and 1.3–1.6× at 60–69, outside its tolerance in both bands. With 150–250 cases per fit in that
  band (Poisson ±7–8 %) the gap is not noise. E63 is the only fit right below 60: lesions
  that never arrest put their risk late.
* Because SEER also counts serrated-pathway cancers, a conventional-pathway model should
  sit at or below SEER, so E29 and E63 are harder to reconcile than E01 and E17. This is
  a candidate constraint on growth, not one used here, and it holds only at M = 30: M is
  taken on a coarse grid, and incidence moves more between M = 10 and 100 than across the
  ensemble, so a fit-specific M between grid points could close some of the gap.

**Next.** Refine M between grid points per fit to see how much of the ensemble spread
survives; add selection for SMAD4 loss inside adenomas (the 18q gradient) and lesions that
start in KRAS-mutant crypts (KRAS in small adenomas); then a sharper test, e.g. cancers
found in adenomas by size, or stage and size at diagnosis.

## Validation across scales

*Computed under lesion rule 1: arrested KRAS-mutant lesions were not size-regulated
(see [the KRAS section](#a-kras-mechanism-first-look-e01)). Not yet rerun under rule 2.*

[validation.md](validation.md) puts every level in one table for the six representative
fits: the normal-crypt inputs and checks, adenoma prevalence, histology and growth,
adenoma genetics and the predicted cancer incidence. Every row says what the number was used
for (input, calibrated, fitted, filter, check, predicted or reported), so the one test
nothing was tuned to stands apart. `python -m scripts.run_hybrid validate` regenerates it
from tracked configs and saved outputs (the fitted read-outs are recomputed and reproduce
the fit exactly: E01 2.4 / 4.5 / 7.4 / 11.0 %, 27 % growing). A † marks a value outside one
assumed tolerance, so a few are expected even in a good fit.

What it shows:
* **Normal crypts do not discriminate between fits.** They are shared inputs, and their
  checks pass (neutral conversion 5.2 / 11.5 y against 6.3 / 13 y, a consistency check since
  λ was inferred under the same model; driver crypts at 50, 0.08 %, below the 1 % bound).
* **Prevalence and growth are fitted by every fit; histology at ×1 by only one growth.**
  Only E01 fits Lieberman's histology as reported (misfit 1.1); E16 and E20 share its
  growth with histology fitted to half and twice the targets, and E17, E29 and E63 were
  accepted only at half (misfit at ×1 5.1–12.2). Three of the four distinct growths
  therefore assume pathologists call advanced histology about twice as often as the
  model's lesions have it.
* **Genetics do not discriminate either.** Every growth calibrates to M = 30 and C ≈ 0.6
  and shares the same gaps: KRAS in large adenomas 0.26–0.43 against 0.55, almost none in
  small ones against 0.2, and no 18q size gradient.
* **Cancer incidence, not used to set any parameter, does.** E01 is inside SEER's tolerance from
  50 to 84 and E17 from 60 to 84 (1.6× at 50–59); E29 is above it in every band and E63 at
  60–84. All but E63 are about 2× too high below 50. Prevalence could not separate these
  growths; incidence disfavours very high initiation (E29, ×8) and lesions that never
  arrest (E63), and barely separates E01 from E17, which differ eightfold in initiation.

So one setting, E01, is consistent from normal crypts to cancer incidence at 50–84 with
histology as reported, with two known misses: early-onset incidence (2×) and the adenoma
genetics gaps. The claim rests on six representatives out of 65, on M from a coarse grid
(incidence moves more between M = 10 and 100 than across the fits), and on a conventional
pathway that should sit at or below SEER, which also counts serrated cancers. The next
section tests it on the whole ensemble with an M range.

## The whole ensemble at three M

*Computed under lesion rule 1: arrested KRAS-mutant lesions were not size-regulated
(see [the KRAS section](#a-kras-mechanism-first-look-e01)). Not yet rerun under rule 2.*

`run_hybrid ensemble` repeats the procedure for all 65 fits, grouped into their 18 distinct
growth settings (the histology parameters do not enter the crypt-level lesions), at
M = 15, 30 and 60. For each setting and M, C is searched on a ladder until neighbouring
rungs bracket the SMAD4 data (300 colons, seed 7). An M is ruled out if TP53 loss is then
not rare (pooled > 0.10). Incidence is predicted for the rest from 1,500 people
(5 × 300 colons, seeds 101–105; 3,000 where the representative runs were reused). Nothing
is set from incidence. It took 15 h on 11 workers after a stop and restart (about a day in
all). `ensemble-summary` pools it and `validate` adds it to [validation.md](validation.md#the-whole-growth-ensemble).

| | M = 15 | M = 30 | M = 60 |
|---|---|---|---|
| C, median [range] | 1.3 [0.8–1.3] | 0.6 [0.3–0.8] | 0.2 [0.15–0.3] |
| TP53 rare: settings (fits) | 18 (65) | 18 (65) | 16 (63) |
| KRAS in ≥ 1 cm adenomas (data ≈ 0.55) | 0.12 [0.02–0.31] | 0.31 [0.20–0.57] | 0.48 [0.34–0.69] |
| Incidence 70–84, sojourn 2 y (SEER 344, 291–403) | 115 [63–159] | 462 [308–892] | 1191 [723–3055] |
| Within SEER at 70–84 | 0 of 18 | 8 of 18 | 0 of 16 |
| Within SEER in every band from 50 | 0 | 4 settings (21 fits) | 0 |

What it shows:
* **Genetics fix only M·C.** C falls as 18/M at every growth setting, so the SMAD4 data
  cannot choose M. TP53 rules out M = 60 for only two settings (E63 and E45).
* **Incidence brackets M between 15 and 60 for every growth setting.** M = 15 predicts
  0.2–0.5× SEER at 70–84 for all 18 settings, and M = 60 2–9× for all 16 admissible ones.
  M moves incidence about tenfold over this range, the growth settings about threefold at
  a fixed M. Three grid values bracket a region; they do not estimate M, and M = 30 is
  only the grid value inside it. Used this way, SEER becomes a joint constraint on M and
  growth, that is, model selection. It is no longer an independent test of either: the
  settings it favours below were picked by SEER, so their agreement with SEER does not
  validate them. Validation needs observations withheld from these choices.
* **At M = 30 the ensemble errs high, never low.** The lowest prediction at 70–84 is 308
  (E04, E09). Ten settings lie above SEER's tolerance, up to 892 (2.6×, E45). Four settings
  are inside it in every band from 50: E01, E03, E09 and E13, all with saturation 3,000,
  21 of the 65 fits. None of the eight saturation-30,000 settings is: lesions that may grow
  to 30,000 crypts put more crypts at risk late in life. Since SEER also counts serrated
  cancers, a conventional-pathway model should sit at or below it, which favours these
  four and disfavours large saturation.
* **Early onset is mostly too high.** At M = 30, 7 of 18 settings are inside SEER at
  20–49 (E13 is the only one inside in every band). The other 11 are up to 4× too high
  (E36, 27). That band has 3–14 cases per setting, but the excess repeats across settings.
* **KRAS in large adenomas is not reached where incidence fits.** At M = 30 the median is
  0.31 against 0.55. Only E45 reaches it, and E45 predicts 2.6× SEER. At M = 60 KRAS gets
  close (0.48), but incidence is 3.5× too high. Mutation supply cannot close the KRAS gap
  without breaking incidence, so it needs a mechanism: a growth advantage that carries
  KRAS-mutant lesions to 1 cm, or lesions that start in KRAS-mutant crypts.

Caveats: 1,500 people give 6–24 cases at 50–59 (Poisson ±20–40 %), so single † marks there
are weak (E38 at 101 against 91.4). M is on a factor-2 grid, and a setting-specific M
between 15 and 30 would bring the high settings down, but choosing it would be tuning to
incidence. The criterion (TP53 ≤ 0.10, C from SMAD4 alone) is the same as for the
representatives.

Commands:

```bash
OMP_NUM_THREADS=1 setsid nohup python -m scripts.run_hybrid ensemble --workers 11 > outputs/hybrid/logs/ensemble_m.log 2>&1 < /dev/null &
python -m scripts.run_hybrid ensemble-summary
python -m scripts.run_hybrid validate
```

## A KRAS mechanism, first look (E01)

The ensemble leaves KRAS in large adenomas at about 0.3 where incidence fits (data:
0.20 below 1 cm, 0.55 at 1 cm or more). In E01 at M = 30, C = 0.6, 95 % of ≥ 1 cm adenomas
hold a KRAS clone by 75, but 70 % hold it below the 10 % detection threshold. Small
adenomas rarely have one. The 10× fission factor multiplies a lesion rate of about 0.7 %
a year, and three quarters of adenomas are arrested, so KRAS clones spread slowly. Two
parameters of the crypt-level lesions (`NicheModelParams`) test two candidate mechanisms:

* `lesion_kras_factor` k_L: how much faster a KRAS-mutant lesion crypt divides
  (default: Nicholson's normal-mucosa 10, carried into adenomas by assumption). k_L above
  10 with no KRAS-first lesions is the **growth advantage**.
* `kras_first_fraction` q: the share of lesions that start in a KRAS-mutant crypt (APC loss
  inside a KRAS patch). q > 0 is **KRAS-first**.

**Lesion rule 2 (the arrest fix).** In a growing lesion KRAS multiplies the APC boost,
which is size-regulated: (1 + (a − 1)·APC share)(1 + (k − 1)·KRAS share) / (1 + n/K).
Arrest stops APC's extra fission. In rule 1 an arrested lesion's crypts divided at
1 × (1 + (k − 1)·KRAS share) with no size term. So any KRAS-mutant crypt in an arrested
lesion outgrew crypt loss at any size: a 3-million-crypt lesion with k = 20 went from
net −0.007 to +0.13 a year on arrest. Arrest, not the multiplication, was what let
lesions run away. Rule 2 keeps KRAS's extra fission size-regulated after arrest,
max(1, (1 + (k − 1)·KRAS share) / (1 + n/K)), so arrested lesions without KRAS still
drift neutrally and KRAS-mutant ones stop near n = K(k − 1) (`arrested_kras_boost`;
`LESION_RULE` = 2). The fitted fast model has no KRAS, so the growth fits are
unchanged. **Every crypt-level result with KRAS at its default before this section was
computed under rule 1**: the C calibrations, the representative and ensemble incidence,
and the KRAS scans of E03, E09 and E13 below. They have not been rerun yet.

Every crypt-level run now saves a fingerprint of its fit, every model parameter and the
lesion rule (`run_config`). `ensemble` and `ensemble-summary` use only calibration and
incidence runs that match the current fingerprint; older ones are reported as stale and
overwritten when their run comes up, so a rerun cannot mix rules. `incidence-summary`
refuses to pool runs with different fingerprints. `kras` rebuilds its summary from the
saved runs that match. `validate` labels the genetics, incidence and ensemble sections of
[validation.md](validation.md) as legacy while they come from older runs.

`run_hybrid kras` scans q × k_L. Each point runs 2 × 500 colons, with genetics pooled at
55, 65 and 75. It also gives the read-outs the growth fit was fitted to (prevalence,
advanced histology, growth), from the crypt-level lesions. Numerators, denominators and
counts are pooled over runs before fractions are taken, as `fitgrowth` pools blocks.
Runs whose lesions pass 40 million crypts, or whose step cannot be held in memory, stop
and are marked exploded. Pooled KRAS (weighted by each run's size mix) is the
calibration target. The < 1 / ≥ 1 cm split and the growth misfit are the tests.
Incidence is not used. Cached runs are reused only with the same fit, parameters, lesion
rule and colons.

E01 under rule 2:

| q | k_L | KRAS < 1 / ≥ 1 cm | pooled gap | growth misfit | advanced at 75 (data 9.5 %) | largest lesion by 75 (crypts) |
|---|---|---|---|---|---|---|
| 0 | 1 / 2 / 3 | 0.00 / 0.00 – 0.00 / 0.01 | −0.29 | 1.0–2.2 | 9.6–11.9 % | 0.2 million |
| 0 | 10 (default) | 0.01 / 0.15 | −0.25 | 2.3 | 11.5 % | 1.0 million |
| 0 | 20 | 0.00 / 0.48 | −0.16 | 3.3 | 11.4 % | 6.9 million |
| 0 | 40 | exploded at 75 | | | | |
| 0.3 | 1 | 0.29 / 0.34 | +0.01 | 1.4 | 10.7 % | 0.15 million |
| 0.1 | 2 | 0.20 / 0.27 | −0.07 | 5.2 | 14.2 % | 0.5 million |
| 0.05 | 3 | 0.20 / 0.38 | −0.04 | 6.5 | 15.3 % | 0.8 million |
| 0.05–0.3 | 2–10 (other points) | 0.39–0.71 / 0.48–0.88 | +0.13 to +0.44 | 6.9–396 | 16–42 % | |
| > 0 | 10–40 | exploded (at 59–75) except q 0.05 and 0.1 at k_L 10 | | | | |

(At k_L = 1 KRAS has no effect on growth, so all q give the same read-outs, the same as
under rule 1. Identical models score 1.4 and 2.2 on different seeds, so misfit
differences below about 1 are noise. E01's own misfit is about 1.1.)

What it shows, within this model family and with growth held fixed:
* **The growth advantage alone gives no KRAS in small adenomas.** Under rule 2 it no
  longer runs away at k_L 20. There it brings KRAS in ≥ 1 cm adenomas to 0.48 (data 0.55),
  with the prevalence fit still acceptable (misfit 3.3). But KRAS in < 1 cm adenomas stays
  at 0.00 against 0.20, and the largest lesion holds 6.9 million crypts, most of a colon.
  The fit has no target on the largest lesions, so their size is a warning, not a
  measured misfit. Rule 1 rejected this mechanism through the arrest artefact. Rule 2
  rejects it only through the small adenomas.
* **KRAS-first lesions fit the pooled KRAS share without touching growth.** With no
  advantage inside lesions (k_L = 1), q ≈ 0.3 fits pooled KRAS, and SMAD4, TP53 and the
  growth read-outs stay unchanged. But KRAS is flat by size (0.29 / 0.34).
* **A size gradient costs the growth fit here.** Along the zero-gap curve, the ratio of
  KRAS in ≥ 1 cm to < 1 cm adenomas rises from 1.2 (k_L 1) to 1.9 (k_L 3), against 2.75 in
  the data. Meanwhile the misfit rises from 1.4 to 6.5, because faster KRAS-first lesions
  add advanced adenomas (15 % at 75). These are candidate explanations, not established
  ones. A mixture of the two mechanisms (q > 0 with k_L near 20) was not tested below the
  explosion cap, and growth was not refitted with either.

Incidence at the calibrated KRAS-first point (q = 0.3, k_L = 1) against E01 without the
mechanism (q = 0, k_L = 10), both run under rule 2 on the same seeds and people
(6 × 500 colons, seeds 101–106). KRAS does not enter invasion, so this is the effect of
removing KRAS's advantage inside lesions:

| per 100,000 per year, sojourn 2 y (3 y) | 20–49 | 50–59 | 60–69 | 70–84 |
|---|---|---|---|---|
| SEER 1975–79 | 6.8 (3.4–10.1) | 70 (48–91) | 168 (129–207) | 344 (291–403) |
| E01, q 0, k_L 10, rule 1 (ensemble) | 16 (14) | 101 (81) | 188 (194) | 386 (373) |
| E01, q 0, k_L 10, rule 2 | 16 (12) | 94 (94) | 150 (146) | 361 (337) |
| E01, q 0.3, k_L 1 (same under both rules) | 18 (14) | 64 (74) | 177 (156) | 297 (298) |

Rule 2 moves E01's default incidence by −25 % to +16 % across bands and sojourns (154
against 164 cases at 70–84, within Poisson noise). At 50–59 it is now just above SEER's upper bound at both sojourns (94
against 91.4, 28 cases). Removing KRAS's advantage inside lesions lowers incidence at
70–84 by a further sixth (154 to 127 cases, about 1.6 SE). It stays inside SEER from 50
and leaves early onset about 2.5× too high. q = 0.3 also needs independent support:
KRAS-mutant crypts are rare in normal mucosa, so lesions would have to arise in KRAS
patches far more readily than elsewhere.

### E03, E09, E13 (lesion rule 1, not yet rerun)

The same scan under rule 1, with growth held fixed, at each setting's ensemble M = 30 and
C (0.6, 0.45, 0.6): q = 0 with k_L 1–10, then q 0.05–0.3 with k_L 1–3, and for E09 k_L
4–5 at q 0.05–0.15. Read-outs were then averaged as fractions over the two runs, not
pooled from counts (the difference shown for E01 growth was 16.1 % against 15.4 %).
Each setting's own misfit is 2–3 (E03), 6–7 (E09) and 4–5 (E13), and seeds differ by
1–3. At k_L ≤ 3 the arrest artefact matters little, because arrested KRAS lesions grow
at most k_L − 1 times the normal rate. At k_L 10 it does: the E01 rule-1 numbers are
shown for comparison.

| rule 1 | E01 | E03 | E09 | E13 |
|---|---|---|---|---|
| growth advantage only (k_L 10): KRAS < 1 / ≥ 1 cm | 0.01 / 0.25 | 0.01 / 0.26 | 0.01 / 0.22 | 0.01 / 0.21 |
| KRAS-first, k_L 1, q 0.3 | 0.29 / 0.34 | 0.34 / 0.26 | 0.33 / 0.26 | 0.28 / 0.28 |
| steepest split with pooled gap within ±0.07 and misfit near the setting's own | 0.32 / 0.35 (q 0.2, k_L 1.5; 1.7) | 0.27 / 0.31 (q 0.1, k_L 2; 3.2) | **0.21 / 0.42** (q 0.05, k_L 4; 2.2) | 0.32 / 0.31 (q 0.2, k_L 1.5; 2.8) |
| a steeper split costs | misfit 5–8 | misfit 5–16 | misfit 8–18 | misfit 6–25 |

* KRAS-first lesions with no advantage fit pooled KRAS at q ≈ 0.3 in every setting, flat
  by size (ratio 0.8–1.2).
* Only E09 took a size gradient within its growth fit: at q = 0.05, k_L = 4, 0.21 / 0.42
  against 0.20 / 0.55, misfit 2.2. Its advanced prevalence at 75 rises to 13.4 % against
  9.5 %. The misfit tolerates this because E09 alone predicts too few adenomas of any size
  (6 % and 12 % at 45 and 55, data 12 % and 18 %). SMAD4 drifts to −0.07 to −0.10, so C
  would need re-searching. ≥ 1 cm KRAS is still 0.13 short.
* Incidence at that point (rule 1, 6 × 500 colons) rose by about a third against the
  ensemble run of E09: 411 (2 y) and 386 (3 y) at 70–84 against 308 (293), SEER 344
  (291–403). That puts it at SEER's upper edge before C is re-searched.

What the scans support so far: within this model family, and with growth held fixed,
KRAS-first lesions that grow somewhat faster are one candidate for KRAS by size. A
growth advantage alone is another for large adenomas only, at implausible lesion sizes.
Neither reproduces 0.20 / 0.55 with the prevalence fit and SMAD4 intact. Next: rerun the
other settings under rule 2, test mixtures, and refit growth jointly with q and k_L,
with uncertainty, against prevalence, histology and KRAS by size, keeping some
observations out for validation.

Commands:

```bash
OMP_NUM_THREADS=1 setsid nohup python -m scripts.run_hybrid kras --fit E01 --q 0 0.05 0.1 0.2 0.3 --k 1 2 3 10 20 40 > outputs/hybrid/logs/kras_E01.log 2>&1 < /dev/null &
python -m scripts.run_hybrid kras-incidence --fit E01 --q 0.3 --k 1
python -m scripts.run_hybrid kras --fit E09 --M 30 --C 0.45 --q 0 0.05 0.1 0.2 0.3 --k 1 1.5 2 3 10
```

## Proposed order

1. ~~Niche turnover (targets 6–8)~~ done in 2D (λ; conversion time still to test).
2. ~~Proliferation profile (targets 2–5)~~ done in 2D.
3. ~~Mutant niche advantage (target 9)~~ emerges in 2D for APC and KRAS.
4. ~~Geometry scaled to human crypts (target 1)~~ done in 2D; the 3D patch is next.
5. ~~The hybrid time-scale model (targets 8, 10–12)~~ niche model with APC-driven fission,
   variable and saturating growth and optional lesion arrest, fitted to screening
   prevalence, with a size- and time-dependent histology hazard so the clinical advanced
   endpoint is computed, fitted to advanced histology by largest adenoma, and with
   repeat-imaging growth as a consistency filter; an ensemble of 65 fits remains, so
   growth and initiation are not yet separated, and arrest is favoured but not
   established. The hybrid carries lesions to spatial adenomas. Next: data that separate
   growth from initiation, lesion regression, crypt fission in the agent model, and the
   3D patch at human size.
6. Cancer endpoint: invasion when a lesion crypt loses TP53 and SMAD4, diagnosis after a
   preclinical sojourn. With inside-adenoma mutation supply and 18q instability calibrated
   (partly) to adenoma genetics, predicted incidence for the default fit falls within
   SEER 1975–79 tolerance at 50–84 and is about twice too high below 50. Across the
   representative fits (each calibrated the same way, M = 30, C 0.45–0.6) incidence at
   70–84 spans 1.0–1.7× SEER: E01 and E17 agree, E29 and E63 are too high. Next: M between
   grid points, selection for 18q loss, KRAS-first lesions.
7. One validation table across scales (`validate`, [validation.md](validation.md)):
   incidence is the only level that separates the growth fits. Across the whole ensemble
   at M = 15, 30, 60, incidence brackets M between 15 and 60 for every growth setting
   (model selection, not validation). At M = 30, 4
   settings (21 of 65 fits, all with saturation 3,000) are inside SEER from 50 to 84, and
   the rest are too high. KRAS in large adenomas stays at about 0.3 against 0.55 wherever
   incidence fits.
8. KRAS mechanism (E01; lesion rule 2 after a review found arrested KRAS lesions escaped
   size regulation): with growth held fixed, a growth advantage alone reaches 0.48 in
   ≥ 1 cm adenomas at k_L 20 but none in small ones, with lesions of millions of crypts.
   KRAS-first lesions (q ≈ 0.3, no advantage inside lesions) fit pooled KRAS with growth
   unchanged but flat by size. A size gradient from faster KRAS-first lesions costs the
   prevalence fit. These are candidate explanations within the model family. Under rule 1,
   E09 came closest (q 0.05, k_L 4: 0.21 / 0.42), with incidence at SEER's upper edge.
   Next: rerun the ensemble and the other settings under rule 2, then a joint refit of
   growth with q and k_L, with uncertainty and held-out validation data, then early-onset
   incidence.
