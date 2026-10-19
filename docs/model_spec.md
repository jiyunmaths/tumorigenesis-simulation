# Colon-crypt tumorigenesis model — specification

A multiscale hybrid agent-based model of a colonic mucosa in which tumour cells are
**not labelled** but emerge when stochastic mutations disable the controls that keep
a crypt in homeostasis.

```
 TISSUE (agents on a 2D grid)  ◄── local O2, glucose, Wnt, BMP, EGF ──  MICROENVIRONMENT
   epithelial chain per crypt                                            steady-state
   (later: immune cells, free cells) ── uptake / secretion ──────────►   reaction–diffusion
        │  ▲
        ▼  │ inputs / phenotype (commit to S, arrest, apoptosis)
 INTRACELLULAR (ODE per cell): Wnt/β-catenin, KRAS–ERK, MYC, CycD/E, Rb–E2F switch,
                               p53–p21, p27, p15 (BMP/SMAD4)
 GENOTYPE (per cell): APC, KRAS, TP53, SMAD4, MLH1, RB1 — two alleles each
```

## 1. Roadmap

| Phase | Content | Status |
|---|---|---|
| 1 | Crypt geometry, O2/glucose/Wnt/BMP/EGF fields, ODE cell cycle, conveyor-belt epithelium, **homeostasis validation** | done |
| 2 | Stochastic mutation at division (two-hit TSGs, LOH, dominant KRAS, MMR mutator), sporadic / FAP / Lynch scenarios, escape from the monolayer, anoikis, contact inhibition, invasion, milestones | built (§6–§8) |
| 3 | Immune cells (CD8 T / NK): mutation burden → neoantigens, chemokine recruitment, killing, B2M / PD-L1 evasion | built (§11) |
| 4 | VEGF from hypoxic cells, sprouting, tip migration, perfusion of new vessels | built (§10) |
| 5 | 3D patch of 3 × 3 crypt tubes: sheet epithelium, matrix-free field solver, domain-scaled caps, 3D GUI view, driver controls | built (§12) |

## 2. Geometry (2D longitudinal section through a row of crypts)

Grid spacing `dx = 10 µm` (≈ one cell). Rows run from the gut lumen (top) down to the
submucosa; the domain is periodic in x.

```
 row 0      ~~~~~~~~~~~~~~ gut lumen (anaerobic, bacterial O2 sink) ~~~~~~~~~~~~~~
 surface    E E E E E . . . E E E E E E E . . . E E E E E   ← surface epithelium, shedding
            s s s s E . . . E s s V s s E . . . E s s s s     at the mid-point between crypts
            s s s s E . . . E s s s s s E . . . E s s s s   E epithelial slot
            s s s s E . . . E s s s s s E . . . E s s s s   . crypt lumen
                    ...  crypt depth ≈ 400 µm ...           s lamina propria (stroma)
            s s s s E E E E E s s s s s E E E E E s s s s   V capillary (O2/glucose source)
            s s s s s s V s s s s s s s s s V s s s s s s   Wnt sources: stroma around crypt base
            s s s s s s s s s s s s s s s s s s s s s s s   BMP sources: upper intercrypt stroma
```

Defaults: 8 crypts, pitch 120 µm, crypt lumen 30 µm, depth 400 µm, 300 µm of gut lumen above
the surface (room for polyps), 81 × 96 sites.

**Epithelial chain (conveyor belt).** Each crypt owns an ordered list of slots running
from the left surface extrusion point, down the left wall, across the base, up the right
wall to the right extrusion point (~92 slots). A dividing cell places its daughter in the
adjacent slot and pushes neighbours toward the nearer chain end (a random direction at the
base). Pushing stops at the first empty slot (a gap left by apoptosis). A cell pushed past a
chain end is **shed** into the lumen. Homeostatic flow, the location of the stem-cell niche
and monoclonal conversion all come out of this rule. Nothing about them is hard-coded.

## 3. Microenvironment

Each field is solved at quasi-steady state (diffusion takes seconds to minutes, much shorter
than a cell cycle of about a day):

  0 = D∇²c − λ(x)·c + κ_v(x)·(c_blood − c) + s(x)

Dividing by D and writing it in grid units gives `∇²c − (dx/L(x))² c + κ_v (c_b − c) + s = 0`,
so every sink is set by a **diffusion length L**. Solved with a sparse direct solver,
periodic in x, zero-flux top and bottom.

| Field | Source | Sink (diffusion length) | Use |
|---|---|---|---|
| O2 (mmHg) | capillaries, c_b = 40 | epithelial cell 100 µm, stroma 250 µm, gut lumen 30 µm | hypoxia slows the cycle; necrosis < 0.5 mmHg |
| Glucose (mM) | capillaries, c_b = 5 | cell 300 µm, stroma 800 µm | nutrient factor; starvation death |
| Wnt (norm.) | stroma around crypt base (pericryptal myofibroblasts) | decay length `L_wnt` | β-catenin |
| BMP (norm.) | upper intercrypt stroma | decay length `L_bmp` | p15 via SMAD4 |
| EGF (norm.) | all stroma | decay length | KRAS–ERK |

O2 and glucose are re-solved every 0.5 h because the cell layout changes. Wnt, BMP and EGF
are static in Phase 1. The signalling fields are normalised to a maximum of 1 over the
epithelium.

## 4. Intracellular ODE model (per cell, hours)

Core: the Rb–E2F bistable switch (Yao et al., *Nat Cell Biol* 2008). Rb phosphorylation and
dephosphorylation rates were re-tuned to `k_P1 = k_P2 = 30`, `k_DP = 1.8`, which gives a
switch threshold at S ≈ 0.25 and hysteresis. Inputs from the colon pathways feed into it.

**Upstream signalling**

- β-catenin: `dβ/dt = k_β [1 − β (1 + r_dc · APC · (1 − Wnt))]`. The steady state is 1 at
  full Wnt and 1/(1+r_dc) without Wnt. With **APC lost**, β = 1 regardless of Wnt.
- RAS activity: `ras = KRAS* ? 1 : EGF/(EGF+K_egf)`. ERK relaxes to `ras`.
- Mitogenic drive: `S = f_O2 · f_glc · (w_β β + w_E ERK)`, where `f_O2 = min(1, O2/O2_hyp)`
  and `f_glc = min(1, glc/glc_low)`.

**Rb–E2F switch** (M = MYC, CD = cyclin D, CE = cyclin E, E = free E2F, R = Rb,
RP = phospho-Rb, RE = Rb·E2F)

```
dM/dt  = k_M S/(K_S+S) − d_M M
dCD/dt = k_CD M/(K_M+M) + k_CDS S/(K_S+S) − d_CD CD
dCE/dt = k_CE M/(K_M+M) E/(K_E+E) − d_CE CE
dE/dt  = k_E M/(K_M+M) E/(K_E+E) + k_b M/(K_M+M) + φ(RE) − d_E E − k_RE R E
dR/dt  = RB1·k_R + k_DP RP/(K_RP+RP) − k_RE R E − φ(R) − d_R R
dRP/dt = φ(R) + φ(RE) − k_DP RP/(K_RP+RP) − d_RP RP
dRE/dt = k_RE R E − φ(RE) − d_RE RE
φ(X)   = k_P1 CD* X/(K_CD+X) + k_P2 CE* X/(K_CE+X)
```

CDK inhibitors scale the active kinase: `CD* = CD / (1 + (p15+p21+p27)/K_I)` and
`CE* = CE / (1 + (p21+p27)/K_I)`.

**Checkpoint and stress arm**

```
dp53/dt = TP53·(k53₀ + k53_dmg·damage + k53_arf·Hill(M; K_arf, 4)) − d53 p53
dp21/dt = k21₀ + k21·p53 + k21_K·KLF4 − d21 p21
dp27/dt = k27₀ + k27_c·Hill(contact; 0.8, 6) − d27 p27   (contact = 0 for chain cells)
dp15/dt = k15·SMAD4·BMP − d15 p15
```

**Differentiation arm.** β-catenin/TCF represses KLF4, and KLF4 induces p21 independently of p53:
`dKLF4/dt = k_K (1 − Hill(β; K_Kβ, 4)) − d_K KLF4`. Without this arm, wild-type cells with low Wnt
still crossed the restriction point (after mitosis the Rb pool is smaller, so the switch
threshold drops to S ≈ 0.2), and only BMP stopped proliferation at the crypt top. With it, Wnt
withdrawal alone arrests a normal cell, APC loss removes the brake, and BMP/SMAD4 acts as a
second brake in mid-crypt.

**Calibration (single-cell G1 lengths at the real field values).** r_dc = 6, w_β = 1,
w_E = 0.1, L_wnt = 200 µm, K_Kβ = 0.18: G1 ≈ 8 h at the base (cycle ≈ 21 h), rising to about
25–80 h at 120–150 µm, and no commitment above that. KRAS* on its own adds little to S
(+0.05). In Phase 2, KRAS* will also act through survival (anoikis resistance) and direct
cyclin D induction.

**Integration.** All cells are integrated together as one vectorised system. Each right-hand
side is split into production P and per-capita loss L. A step is exponential Euler,
`y ← y·e^(−Δt L) + (P/L)(1 − e^(−Δt L))`, applied as a predictor and then a corrector using P
and L averaged between the two states. This is second order, stays positive, and is stable for
the stiff Rb–E2F binding term (k_RE·R ≈ 500 h⁻¹). Commitment time becomes very sensitive
to error near the switch threshold, so accuracy is checked where it is hardest: at every wall
position from the base to 200 µm, using the real field values, starting from both quiescent
and post-mitotic states. Against a Radau reference (rtol 1e-8), the default Δt = 0.0025 h is
within 1.9 % everywhere cells commit (worst case: 130 µm, the edge of the proliferative zone).
Δt = 0.005 h reaches 6 % there. The test in `tests/test_model.py` enforces < 5 %. The
first-order Patankar–Euler scheme used earlier (Δt = 0.01 h) was off by up to 46 % and was
replaced.

## 5. Cell agent rules (agent step Δt = 0.1 h)

| Phase | Rule |
|---|---|
| G1/G0 | Integrate the ODEs. Commit to S when E2F > 0.5 (restriction point). Cells that stay in G1 are quiescent or differentiated. |
| S (8 h) | DNA damage events arrive at rate `r_dmg`. Damage is repaired at rate `k_rep`. |
| G2 (4 h) | Held while damage > 0.5 (G2/M checkpoint). |
| M (1 h) | Divide (chain or off-layer placement, §8). On exit from M, Rb is dephosphorylated and E2F/CycE are reset in both cells. Both cells then draw new mutations. |

Phase durations have ±15 % log-normal noise per cell. Death hazards per hour:

- apoptosis: `h₀ + h53 · Hill(p53; K_apop, 4)`
- necrosis: O2 < 0.5 mmHg or glucose < 0.1 mM
- anoikis (cells off the layer only): `0.5 h⁻¹ · (1 − 0.95·KRAS*)`

Hypoxia also induces p53: `+ k53_hyp · max(0, 1 − O2/5 mmHg)` in dp53/dt. Hypoxic cells
therefore arrest or die unless TP53 is lost.

## 6. Genotype

| Gene | Class | Effect when hit | Hits needed |
|---|---|---|---|
| APC | TSG (gatekeeper) | β-catenin no longer depends on Wnt (KLF4 brake lost); misoriented divisions (§8) | 2 |
| KRAS | oncogene | ERK active without EGF; cells survive detachment (anoikis resistance) | 1 (dominant) |
| TP53 | TSG | no p53 → no p21 arrest and no damage/hypoxia-induced apoptosis; with SMAD4 loss, invasion | 2 |
| SMAD4 | TSG | no BMP/TGF-β-induced p15; with TP53 loss, invasion | 2 |
| MLH1 | caretaker (MMR) | mutation rate × 100 | 2 |
| B2M | TSG (immune) | no MHC-I: invisible to CD8 T cells, exposed to NK cells | 2 |
| CD274 | oncogene (immune) | PD-L1 gain: blocks 80 % of T-cell killing, exhausts T cells | 1 (dominant) |
| RB1 | TSG (cell cycle) | E2F free, no restriction point (not a colon driver: mutation rate 0 by default) | 2 |

**"Tumour" is a phenotype, measured, not assigned.** The milestones in §8 are read off what
the cells do: survive and grow off the layer, and cross into the stroma.

## 7. Mutation model (Phase 2)

At every division both daughter cells draw new hits (`genotype.mutate`):

| Event | Probability per division |
|---|---|
| point hit on each intact TSG allele | μ_eff = μ · (100 if MLH1⁻/⁻) · (1 + 10·damage) |
| loss of the last intact TSG allele (LOH) | μ_eff + 10·μ (LOH is not raised by MMR loss) |
| KRAS activating hit (one allele, dominant) | 0.05 · μ_eff |

MLH1 has a gene-rate multiplier of 0.2. With equal rates, every simulated carcinoma went
through MMR loss, whereas MSI accounts for about 15 % of colorectal cancers. The default μ = 1e-3 is about 10³–10⁴ × the biological rate, so that tumour evolution fits into
simulated months on 8 crypts. Because of this, absolute times are compressed; compare
scenarios and orders of events rather than calendar time. `gene_rates` scales each gene,
and RB1 is set to 0.

**Scenarios** (`mutation.scenario`): `sporadic` (all cells wild type), `fap` (every cell
carries one germline APC hit), `lynch` (one germline MLH1 hit). Every hit is logged with its
time, cell, clone and crypt (`mutations.csv`).

## 8. Escape from the monolayer (Phase 2)

- **Misoriented division.** A dividing chain cell places its daughter *off* the layer with
  probability 1 % (wild type) or 20 % (APC⁻/⁻). The daughter goes to the nearest empty lumen
  site, pushing other off-layer cells along the shortest 8-connected path, at most 3 sites
  away. The chain is not pushed.
- **Anoikis.** Cells off the layer die at 0.5 h⁻¹ unless KRAS is active (99 % protection,
  half-life about 6 days). With 95 % protection, residual anoikis (0.025 h⁻¹) cancelled
  growth (cycle about 22 h) and APC + KRAS never formed an adenoma.
  So APC loss alone gives a dysplastic crypt whose extruded cells die. APC + KRAS cells
  survive and build a polyp in the lumen.
- **Growth off the layer.** Off-layer cells divide into the nearest empty allowed site
  (same push rule). With no room, mitosis fails ("blocked"). Their contact signal drives p27
  through a steep Hill function (half-maximal at 80 %, n = 6). The signal is the occupied
  fraction of the neighbouring sites the cell could grow into: lumen, plus stroma for
  invasive cells. A cell with no such site counts as fully confined. An earlier version
  counted all 8 neighbours. Because the crypt lumen is only 3 sites wide, the epithelial
  walls alone made any cell inside it look 75 % crowded. Contact inhibition therefore engages near confluence: cells on a cluster's
  rim divide and buried cells arrest. A linear response arrested every cell touching the
  crypt wall (3/8 neighbours already gave p27 ≈ 0.75). Chain cells feel no contact signal.
- **Invasion.** Only cells with **both SMAD4 and TP53 lost** may enter stroma sites, both
  when dividing out of the chain on the basal side and when growing. Capillaries are never
  occupied.
- **Oxygen limit.** The gut lumen is an O2 sink (O2 < 0.5 mmHg about 80 µm above the
  surface), so a polyp is fed only from the mucosa below it. Its far side becomes hypoxic,
  which induces p53, and then necrotic. That favours TP53 loss until vessels grow in
  (Phase 4).

**Milestones** (first time reached): APC-null cell, APC-null crypt (every chain cell of
one crypt APC⁻/⁻), APC+KRAS cell, adenoma (≥ 30 cells off the layer in the lumen),
carcinoma (≥ 10 cells in the stroma). Adenoma and carcinoma count only when the threshold
holds for 48 h, and are dated to the start of that period. Without this rule, a crypt of
APC+TP53+SMAD4 cells, which keeps sending invaders into the stroma that die by anoikis
within hours (no KRAS), crossed the carcinoma threshold by chance.

## 9. Phase 1 validation targets (wild type)

1. Cells per crypt stay flat over weeks: births = sheds + deaths.
2. Proliferation is confined to the lower crypt. The labelling index (fraction of cells in
   S/G2/M) is highest in the lower to middle crypt and about 0 near the surface.
3. Neutral drift: the number of distinct clones per crypt falls toward 1 (monoclonal
   conversion) over weeks.
4. O2 is highest around the capillaries and falls toward the anaerobic lumen. There is no
   necrosis in normal tissue.

## 10. Angiogenesis (Phase 4)

`tumorsim/vasculature.py`. The original capillaries are fixed tissue sites. New vessels are
an overlay: a site can hold a new segment and a cell, as capillaries run between cells.
The vasculature is updated before each O2/glucose solve (every 0.5 h).

- **VEGF.** Cells below 5 mmHg O2 (HIF active) secrete VEGF in proportion to
  `max(0, 1 − O2/5)`. VEGF diffuses with decay length 150 µm and is scaled so that a large,
  fully hypoxic region gives about 1. Normal epithelium never falls below about 7 mmHg, so
  healthy tissue makes no VEGF (tested).
- **Sprouting.** A perfused vessel site with VEGF ≥ 0.02 sprouts a tip at 0.02 h⁻¹ (at most
  40 tips). A new tip is not allowed within 4 sites of another (Dll4–Notch lateral
  inhibition). 0.02 corresponds to roughly 50 fully hypoxic cells nearby.
- **Tip migration.** Tips move at 15 µm/h to one of the 8 neighbouring sites, chosen with
  weight `exp(40·ΔVEGF + 1.0·cos θ)` (chemotaxis up the gradient plus persistence). They
  move only through stroma or sites holding cells; sprouts need tissue to grow along, so
  never into empty lumen. Vessel sites within 2 sites of a tip's origin (the segment it
  branched from) are ignored, so tips can branch from new vessels as well as from the
  original capillaries. A tip stops when it reaches another vessel (anastomosis), when
  VEGF falls below 0.008, when it has nowhere to go, or after 120 h.
- **Perfusion.** Each segment a tip lays carries blood 12 h later (lumen formation). From
  then on it exchanges O2 and glucose like an original capillary.
- **Not yet modelled:** vessel regression, pericyte maturation, leaky or chaotic flow.
- **Milestone:** "angiogenesis", the first perfused new segment.

## 11. Immune surveillance (Phase 3)

`tumorsim/immune.py`.

**Mutation burden and neoantigens.** Each cell carries a mutation burden (TMB). At every
division a newborn cell gains Poisson(0.05 · MMR · (1 + 10·damage)) passenger mutations,
plus any driver hits; MMR = 100 once MLH1 is lost. Daughters inherit the burden.
Immunogenicity = TMB / (TMB + 50), the chance of presenting a neoantigen that T cells
recognise. MSS tumours stay near zero; MSI tumours climb within days.

**Chemokine (CXCL9/10-like).** Dysplastic cells (any driver loss) secrete chemokine at
strength 0.2 + immunogenicity. It diffuses with decay length 100 µm and is re-solved every
0.5 h. Normal tissue secretes none, so no immune cells enter healthy tissue (tested).

**Immune cells.** Agents on their own grid layer, at most one per site.
- *Recruitment:* from perfused vessels (original or new) where chemokine ≥ 0.005, at
  1 h⁻¹ × chemokine per site; 75 % CD8 T cells, 25 % NK cells; at most 400 cells.
- *Movement:* 300 µm/h (about 5 µm/min) up the chemokine gradient, through stroma, vessels
  and sites holding cells, never into empty lumen.
- *Lifespan:* 72 h (exponential).

**Killing** (each step, against the most killable cell on the immune cell's site or among
its 8 neighbours):
- CD8 T: `2 h⁻¹ · immunogenicity · MHC-I · (1 − 0.8·PD-L1) · (1 − exhaustion)`. Each kill
  adds 0.15 exhaustion, and contact with PD-L1+ cells adds 0.1 h⁻¹. At exhaustion ≥ 1 the T
  cell stops killing.
- NK: `1 h⁻¹ · stressed · (1 − MHC-I)`, where stressed means any driver loss (B2M loss itself
  counts). This is "missing self".

**Evasion and its trade-off.** B2M loss hides a cell from T cells but exposes it to NK
cells. PD-L1 gain blunts T cells without the NK cost. Which route is selected is left to
the simulation.

**Milestone:** "immune escape", ≥ 30 dysplastic cells with B2M loss or PD-L1 gain.

**Not yet modelled:** antigen presentation by dendritic cells and priming in lymph nodes,
IFN-γ-induced PD-L1 (adaptive resistance), regulatory T cells, macrophages, and immune
memory.

## 12. 3D domain (Phase 5)

`geometry.dim: 3` (see `configs/3d.yaml`) replaces the 2D section with a square patch of
`grid_crypts` × `grid_crypts` = 3 × 3 crypts on the same 10 µm grid. Axis 0 is vertical
(zero-flux top and bottom); both horizontal axes are periodic. Shape 81 × 36 × 36.

**Crypts.** Each crypt is centred in a `crypt_pitch` = 12-site block. Its lumen is the
column of sites within `lumen_radius` = 1.5 of the axis, open at the surface (row 30); the
wall is the one-site ring outside it; a 3 × 3 cap closes the base (row 70). Below the
bases lies `submucosa_rows` of stroma.

**Epithelial sheet.** Each crypt owns a sheet of 624 slots: the base cap (height 0), the
wall rings (height 1 + levels above the base) and the surface of its block (wall top +
Chebyshev rings outward). Sheet neighbours are 26-adjacent slots of the same sheet.
Extrusion slots are those bordering another crypt's sheet, i.e. the block boundary ridge;
they are never in the niche.

**Division on the sheet.** The daughter takes a neighbouring slot of greater height, or
one of equal height with probability `lateral_division` = 0.25 (or if no higher slot
exists). Occupants are pushed along a random path of strictly rising height; equal-height
steps are allowed only from non-extrusion slots. The walk ends at an empty slot, or at a
dead end or the ridge, where the cell there is shed. Off-layer cells, escape, anoikis,
crowding and invasion use the same rules as 2D with 26-neighbour adjacency.

**Vessels and fields.** Capillaries run vertically every `vessel_spacing_3d` = 4 sites
along block edges and corners, over a plexus below the bases (calibrated so the minimum
epithelial O₂ matches 2D, 6.9 mmHg). Quasi-steady fields are solved by Jacobi-
preconditioned conjugate gradients on the 7-point stencil, matrix-free in numba
(`tumorsim/_fields3d.py`), warm-started from the previous field or from zero. Its dot
products are parallel reductions, so field values can differ by about 10⁻¹⁵ between thread
counts: 3D runs are reproducible to round-off, not bitwise (2D runs are bit-exact).

**Domain-scaled caps.** `immune.max_cells` and `angiogenesis.max_tips` were set on the 2D
section (`geometry.cap_reference_sites` = 7,776 sites). Other domains multiply them by
sites / 7,776: 13.5 in 3D, giving 5,400 immune cells and 540 tips. Setting the reference
to 0 keeps them fixed.

**Milestones.** As in 2D. "APC-null crypt" requires a crypt's whole epithelium (surface
included) to be APC-null in both geometries. A second endpoint, "APC-null crypt base and
walls", ignores the surface, again in both geometries; it is kept in `recorder.endpoints`
(written to milestones.json) rather than in the milestone record, so the 2D regression
fingerprint is unchanged. The two differ most in 3D, where surface corners (four ridges
meeting) are fed by one neighbour and can hold an old cell for weeks.

**Validation (wild type, 35 days).** 621 cells per crypt (613–626), 120 births per crypt per
day against 114 shed + 4.5 apoptosis + 1.2 anoikis, 5.2-day turnover, labelling index 0.55
at the base falling below 0.05 by 180 µm, epithelial O₂ 17.4 mmHg mean and 6.9 minimum.
Niche fixation after a median of 26 days; 7 of 9 crypts monoclonal by day 150.
