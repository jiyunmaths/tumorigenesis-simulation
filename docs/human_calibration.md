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
*or* has high-grade dysplasia *or* villous / tubulovillous histology. The model has size
only, so its ≥ 10 mm prevalence is compared with a **share** of the clinical prevalence,
assumed constant with age. The share is uncertain:
* 31 %: 76 of 248 polyps with advanced histology were ≥ 10 mm in a screening cohort with
  measured sizes (Tsai & Strum 2011; per polyp, not per person);
* 94 %: 116 of 123 advanced adenomas were ≥ 10 mm at CT colonography screening (Kim,
  Pickhardt & Taylor 2007, AJR; lesions ≥ 6 mm only, so diminutive ones are missing).

The fit runs at 0.31, 0.6 and 0.94 (`SIZE_SHARES`); 0.6, the midpoint, picks the default.
Earlier fits compared size ≥ 10 mm with the full clinical prevalence, in effect a share of
1.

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

**The fit** (`run_hybrid.py fitgrowth`, results in `outputs/hybrid/growth_fit_v6.json`).
Growth (factor 3–50, spread 0.25–1.4, saturation 800–3 × 10⁴), arrest (0–0.4 per year)
and the initiation multiplier (×0.125–8) span 3,024 settings, each scored on prevalence
with the fast size model over 4 × 1,000 colons. All multipliers of a growth setting share
one set of lesions, thinned from the largest multiplier (thinning a Poisson count keeps it
Poisson). Every setting within 3 × the cutoff of the best at any share (1,267) is
re-scored on fresh seeds, so the selection does not reuse the noise it selected on;
everything below is from that second stage.

* *Prevalence loss.* Squared misfit to the six screening targets (the advanced ones scaled
  by the share), each with an assumed tolerance of 0.3 × target + 0.5 points. The
  tolerances are not measured standard deviations, and settings are whole five-parameter
  points rather than profiles over nuisance parameters, so the loss is **not a
  likelihood** and the cutoff is **not a confidence region**. A setting "fits prevalence"
  if its loss is within a heuristic Δ = 4 of the best at that share (about one target off
  by two more tolerances than the best setting); results are also shown at Δ = 2 and 8.
* *Simulation noise.* The colons of each replicate are split into 10 blocks (40 in all),
  shared by every setting through common seeds. A bootstrap resamples the same blocks for
  every setting, recomputes the loss of the averaged prevalence and subtracts that draw's
  minimum over settings, giving the SD of Δloss and the fraction of draws in which a setting
  stays within the cutoff. The SD of Δloss is about 0.6 (at most 1.5) among settings that
  fit prevalence.
* *Growth.* Growth among 6–9 mm lesions at 57 does not depend on the initiation multiplier,
  so it pools every lesion of every replicate: 90–13,000 lesions per growth setting, with a
  95 % Wilson interval. A setting is "growth-consistent" if that interval overlaps the band.

**Results by share.**

| ≥ 10 mm share of clinical advanced | 0.31 | 0.6 (primary) | 0.94 |
|---|---|---|---|
| Fit prevalence (Δ ≤ 4) | 40 | 51 | 45 |
| … and growth-consistent: Δ ≤ 2 / 4 / 8 | 0 / 2 / 8 | 3 / 8 / 24 | 6 / 16 / 33 |
| Growth factor (Δ ≤ 4, consistent) | 3–20 | 3–30 | 3–20 |
| Initiation multiplier | ×4–8 | ×0.125–4 | ×0.125–8 |
| Arrest per year | 0.1 | 0.05–0.2 | 0–0.2 |
| (grid values tested) | | | 0, 0.025, 0.05, 0.1, 0.2, 0.4 |
| Best consistent Δ with no arrest | 13.6 | 6.9 | 3.4 |
| Best consistent Δ at 0.4 per year | 11.7 | 18.8 | 24.3 |

* **Growth and initiation are not separable.** At every share, fits span up to a 10-fold
  range of growth factor and up to a 64-fold range of initiation: fast growth from few
  lesions fits as well as slow growth from many. All ranges in the table are among the
  grid values accepted, not biological bounds, and several reach the edge of the grid, so
  values beyond it are not excluded: initiation ×0.125 and ×8, growth factor 3, spread
  0.25 and 1.4, and saturation 3 × 10⁴. An earlier claim that the
  data pin initiation at ×1 came from fitting the size mix as if it were an adenoma-only
  target and is withdrawn.
* **Whether lesions must stop growing depends on the advanced endpoint.** If nearly all
  clinical advanced adenomas are ≥ 10 mm (0.94), a fit without arrest passes (Δ = 3.4,
  factor 6, initiation ×0.25), as in the previous fit. At 0.6 the best no-arrest fit is at
  Δ = 6.9 and at 0.31 at Δ = 13.6, outside the cutoff: the fewer advanced adenomas are
  large, the more lesions must stop short of 10 mm. Among the grid values tested (0, 0.025,
  0.05, 0.1, 0.2, 0.4 per year), the accepted positive arrest rates are 0.025–0.2 per year
  (0.025 only at 0.94, in E11 and E22); 0.4 per year (2.5 years of growth) fails at every
  share. That is a statement about the tested values, not a biological bound: rates
  between grid points were not tried. These data do not establish arrest; they tie it to
  the size share, which needs per-person size and histology data to pin down.
* **The growth data constrain growth, and conflict with prevalence at low shares.** The
  settings that fit prevalence best let lesions saturate or vary so much that only 8–17 %
  of 6–9 mm adenomas still grow, below the band; they are excluded. At 0.31 no setting
  fits both within Δ = 2, and the two within Δ = 4 sit at the lower edge of the band or
  above it with initiation ×4–8.

The default fit is E01, the best at the primary share: factor 20, spread 0.5, saturation
3 × 10⁴, initiation ×4, arrest 0.2 per year (Δ = 1.0 at 0.6). `NicheModelParams` defaults
are that fit, and a test checks that the two agree. The ensemble in
`configs/lesion_fits.json` holds the 24 settings that fit at one or more shares, each with
its Δloss, bootstrap SD and within-cutoff fraction at each share and its growth fraction.
Six representatives span it: the default, the best at 0.31 and at 0.94, and the fits with
the lowest and highest initiation and the lowest arrest. Full lesion simulations of each
(300 colons, seed independent of the fit):

| | Data | E01 (default, 0.6) | E15 (best at 0.31) | E09 (best at 0.94) | E10 | E14 | E21 |
|---|---|---|---|---|---|---|---|
| Factor, spread, saturation | | 20, 0.5, 3 × 10⁴ | 3, 1.0, 3,000 | 3, 1.4, 3,000 | 20, 1.0, 3,000 | 3, 1.0, 3 × 10⁴ | 6, 1.0, 3,000 |
| Initiation, arrest | | ×4, 0.2 / yr | ×8, 0.1 / yr | ×1, 0.1 / yr | ×0.125, 0.1 / yr | ×8, 0.1 / yr | ×0.25, none |
| Lesions per colon by 80 | | 282 | 564 | 71 | 9 | 564 | 18 |
| Any adenoma, 45 / 55 | 12 / 18 % | 9 / 14 % | 6 / 11 % | 11 / 17 % | 12 / 18 % | 6 / 12 % | 6 / 13 % |
| Any adenoma, 65 / 75 / 80 | — | 27 / 39 / 43 % | 21 / 31 / 38 % | 25 / 34 / 39 % | 26 / 35 / 39 % | 19 / 29 / 34 % | 29 / 44 / 51 % |
| ≥ 10 mm, 45 / 55 / 65 / 75 | share × 2 / 4.5 / 7.8 / 9.5 % | 1.0 / 2.3 / 4.3 / 4.7 % | 0.3 / 0.3 / 1.7 / 3.3 % | 1.7 / 4.7 / 8.0 / 11.7 % | 1.7 / 4.7 / 8.0 / 10.0 % | 1.7 / 3.7 / 4.0 / 6.3 % | 0.7 / 2.0 / 5.7 / 11.3 % |
| Size mix ≤ 5 / 6–9 / ≥ 10 mm (report) | polyps: 75 / 18 / 7 % | 64 / 22 / 14 % | 78 / 20 / 2 % | 48 / 25 / 27 % | 39 / 36 / 25 % | 57 / 14 / 29 % | 54 / 34 / 12 % |
| APC + KRAS crypt by 80 | — | 0.7 % | 0.3 % | 1.7 % | 1.0 % | 0.3 % | 1.0 % |

The full simulations follow the fast model within their noise. The fast model's growth
fractions (from hundreds to thousands of lesions) are the growth check; the full
simulations follow only 6–19 lesions of 6–9 mm each, too few to check growth.

![Adenoma prevalence by age](figures/adenoma_age_curve.png)

**Progression.** Across the representatives, a crypt carrying APC loss and KRAS appears in
0.3–1.7 % of people by 80 (1–5 of 300 colons each, too few to rank the fits), and APC with
TP53 or SMAD4 loss in up to about 2 %. These are precursor frequencies. The model has four
driver genes and no step from them to invasive cancer, so they are **not** compared with
colorectal cancer incidence and do not validate malignant progression; that needs a cancer
endpoint in the model. Downstream predictions should be shown across the ensemble, not from
the default alone. Crypts with APC loss and KRAS form adenomas in the agent model (all 12
handed over in earlier runs).

**Open issues.**
* The advanced endpoint rests on an assumed size share, constant with age. Pinning it
  down needs per-person data on the largest adenoma and its histology by age, or a
  histology model (dysplasia grade, villous change) so the clinical endpoint can be
  computed directly.
* At low shares, prevalence and growth pull against each other, and most fits fall short
  of any-adenoma prevalence in the 40s (6–9 % against 12 %).
* Separating growth from initiation needs data that measure one of them directly: an
  adenoma-only size distribution counting every lesion, growth on repeat imaging without
  selective removal, or lesion counts per person by age.
* The cutoff is heuristic. A coverage statement would need a likelihood for the screening
  data (cohort sizes and between-cohort spread) and profiling over nuisance parameters.
* Accepted fits reach the edges of the grid (initiation ×0.125 and ×8, growth factor 3,
  spread 0.25 and 1.4, saturation 3 × 10⁴), so the ensemble's ranges are lower bounds on
  the true spread.
* Regression is not modelled: 28 % of all 6–9 mm polyps shrank on CT colonography, and no
  model lesion shrinks that much in 2.3 years. Part of that may be measurement variability.
* The niche model omits the agent model's DNA-damage term on point mutations; damage is
  small in the human configuration.
* The size thresholds rest on a crypt density uncertain within about 2×.
* The agent model's spatial phase lasts 90 days and has no crypt fission, so it shows
  each lesion's immediate fate, not years of adenoma growth.

## Proposed order

1. ~~Niche turnover (targets 6–8)~~ done in 2D (λ; conversion time still to test).
2. ~~Proliferation profile (targets 2–5)~~ done in 2D.
3. ~~Mutant niche advantage (target 9)~~ emerges in 2D for APC and KRAS.
4. ~~Geometry scaled to human crypts (target 1)~~ done in 2D; the 3D patch is next.
5. ~~The hybrid time-scale model (targets 8, 10–12)~~ niche model with APC-driven fission,
   variable and saturating growth and optional lesion arrest, fitted to screening
   prevalence (size ≥ 10 mm against 0.31–0.94 × the clinical advanced endpoint) with
   repeat-imaging growth as a consistency filter; an ensemble of 24 fits remains, so
   growth and initiation are not yet separated, and whether lesions must stop growing
   depends on the size share. The hybrid carries lesions to spatial adenomas. Next: data that separate
   growth from initiation, lesion regression, crypt fission in the agent model, and the
   3D patch at human size.
