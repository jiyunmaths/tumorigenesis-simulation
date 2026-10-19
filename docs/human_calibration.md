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

## Proposed order

1. Niche turnover: asymmetric niche divisions with a calibrated replacement probability
   (targets 6–8), validated by repeating the niche-competition experiment.
2. Proliferation profile (targets 2–5).
3. Mutant niche advantage (target 9).
4. Geometry scaled to human crypts (target 1).
5. Crypt fission and the time-scale strategy (targets 10–12).
