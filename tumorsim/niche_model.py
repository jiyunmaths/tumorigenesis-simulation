"""Per-crypt stem-cell niche model for long time scales (years to decades).

The agent-based model resolves every cell but runs at about 5 s per simulated day on the
human 2D section, so decades of normal colon are out of reach. This module keeps only what
matters over those time scales: for each crypt, the genotypes of its N functional stem
cells. It is the long-time half of the hybrid scheme (docs/human_calibration.md); a crypt
that reaches a chosen state (e.g. an APC-null niche) can be handed to the agent-based
model, which takes over the spatial phase (`seed_abm`).

Dynamics, per crypt, simulated exactly (Gillespie), all rates per year:

* **Replacement.** Stem cell j divides and its daughter replaces a neighbour at rate
  λ·w_j, where w is the genotype's fitness; neutral cells are replaced at rate λ. At a
  boundary between a mutant (w_m) and a wild-type cell the mutant wins with probability
  w_m / (w_m + 1), which is Vermeulen et al.'s P_R. Neighbours are on a ring (the model
  in which Nicholson et al. inferred λ) or a line (the niche of the 2D agent model).
* **Mutation.** Each stem-cell division mutates each allele with the per-division
  probabilities of `MutationParams` (two-hit tumour suppressors, LOH for the second hit,
  activating KRAS, MMR loss as a mutator); stem cells divide `divisions_per_year` times.
* **Crypt fission** at `fission_per_year` per crypt, multiplied for APC-null and for
  KRAS-mutant niches (in proportion to the share of such stem cells). A fission copies
  the crypt, with its lineage label, over a randomly chosen one, so the number of crypts
  stays fixed (crypt fusion and loss balance fission in the adult colon). Fission is how
  an APC-null crypt grows into a multi-crypt lesion: the lesion is the set of APC-null
  crypts sharing a lineage label.

Genotypes are allele bitmasks: bit 2g + a is allele a of gene g, in `genotype.GENES`
order, set when that allele is altered.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numba import njit

from . import genotype
from .config import MutationParams

GENES = genotype.GENES
G = {g: i for i, g in enumerate(GENES)}


# Genes lost by chromosomal instability inside adenomas: 18q (SMAD4), lost in 11–13 % of
# early and 47 % of advanced adenomas, but not 17p (TP53), lost "usually only in
# carcinomas" (Vogelstein et al. 1988); TP53 keeps the normal two-hit rule.
CIN_GENES = ("SMAD4",)


def bit(gene: str, allele: int) -> int:
    return 1 << (2 * G[gene] + allele)


# Per-gene inactivation rates estimated from the genome-wide rate in normal human colon,
# ≈ 43.6 substitutions per crypt per year (Lee-Six et al. 2019) = 7.0e-9 per base pair per
# year, times each gene's coding length and the share of changes that inactivate it:
#   APC   8.5 kb, truncating ≈ 6 % of SNVs plus frameshifts    → ≈ 5e-6 per allele per year
#   TP53  1.2 kb, many inactivating missense (≈ 30 %)           → ≈ 2.5e-6
#   SMAD4 1.7 kb, ≈ 15 %                                        → ≈ 1.7e-6
#   MLH1  2.3 kb, ≈ 15 %                                        → ≈ 2.4e-6
#   B2M   0.36 kb, ≈ 30 %                                       → ≈ 7.5e-7
#   KRAS  ≈ 10 specific activating substitutions (G12, G13, Q61) → ≈ 2.3e-8
# Order-of-magnitude estimates. Per division, at 108 stem-cell divisions per year, APC is
# ≈ 4.6e-8 per allele; the other genes are scaled relative to it. The second hit adds LOH
# at the model's 10× point-mutation rate, not raised by MMR loss.
HUMAN_RATES_PER_YEAR = {"APC": 5e-6, "TP53": 2.5e-6, "SMAD4": 1.7e-6, "MLH1": 2.4e-6,
                        "B2M": 7.5e-7, "KRAS": 2.3e-8, "CD274": 2.3e-8, "RB1": 0.0}


def human_mutation(divisions_per_year: float = 108.0) -> MutationParams:
    mu = HUMAN_RATES_PER_YEAR["APC"] / divisions_per_year
    rel = {g: r / HUMAN_RATES_PER_YEAR["APC"] for g, r in HUMAN_RATES_PER_YEAR.items()}
    onco = rel["KRAS"]                            # activating hits: oncogene_factor × mu
    rates = {g: (1.0 if g in genotype.ONCOGENES else rel[g]) for g in GENES}
    return MutationParams(mu=mu, oncogene_factor=onco, gene_rates=rates)


@dataclass
class NicheModelParams:
    n_stem: int = 7                       # Nicholson et al. 2018: 7 (5–10)
    replacement_per_year: float = 1.3     # λ per stem cell (Nicholson 2018: 0.65–2.7)
    # wild-type stem-cell divisions per year: 0.30 per day in the calibrated agent model
    # (scripts/niche_competition.py rates --config configs/human_2d.yaml)
    divisions_per_year: float = 108.0
    topology: str = "ring"                # "ring" or "line"
    fission_per_year: float = 0.007       # Nicholson 2018: 0.7 % of crypts per year
    kras_fission_factor: float = 10.0     # Nicholson 2018: KRAS needs ~10x lateral expansion
    # Fission of APC-null crypts relative to normal. Baker et al. 2014 found adenoma
    # crypts dividing "at least an order of magnitude" faster (their normal-crypt rate was
    # later corrected to 0.009 per year; the adenoma value was not re-estimated).
    # Variable and saturating lesion growth: each lesion draws its own factor, log-normal
    # with median apc_fission_factor and spread apc_fission_sigma, and fission slows as the
    # lesion grows, by 1 / (1 + crypts / lesion_saturation_crypts). The three were fitted,
    # with arrest, the histology hazard below and an initiation multiplier (1 here), to the
    # clinical advanced-adenoma prevalence (2, 4.5, 7.8, 9.5 % in the 40s–70s), any-adenoma
    # prevalence (12 and 18 % in the 40s and 50s) and advanced histology by largest
    # adenoma, keeping only settings whose 6–9 mm adenomas grow at a rate consistent with
    # repeat CT colonography (a band, 28–54 %, not a target). The data do NOT pin these
    # values down: an ensemble of 65 settings, factor 3–30 and initiation ×0.125–8, fits as
    # well (configs/lesion_fits.json, whose default fit E01 these are;
    # docs/human_calibration.md, scripts/run_hybrid.py fitgrowth). One fixed
    # factor (20) gave 0 % adenomas at 50 and 93 % at 80.
    apc_fission_factor: float = 3.0
    apc_fission_sigma: float = 1.4
    lesion_saturation_crypts: float = 3_000.0
    # Lesion arrest: at this rate per year a growing lesion stops its APC-driven extra
    # fission for good and drifts at the normal crypt rate (mean growth period 10 years).
    # Favoured, not established: with histology fitted, the best fit without arrest is at
    # Δloss 5.9 (outside the heuristic cutoff of 4, inside 8); of the grid values tested,
    # 0.025–0.2 per year are accepted and 0.4 is not (grid values, not biological bounds).
    # 0: lesions never arrest.
    lesion_arrest_per_year: float = 0.1
    # Advanced histology (high-grade dysplasia or villous change), phenomenological: a
    # lesion of n crypts gains it for good at histology_rate_per_year · (n /
    # HISTOLOGY_REF_CRYPTS)^histology_size_exponent per year. Fitted with growth to the
    # clinical advanced-adenoma prevalence and to advanced histology by largest adenoma
    # (Lieberman et al. 2008); it has no effect on growth or on the drivers.
    histology_rate_per_year: float = 0.004
    histology_size_exponent: float = 1.0
    # Inside adenomas (LesionPopulation only), calibrated to adenoma genetics, not to cancer
    # incidence: adenoma crypts are enlarged and proliferative throughout, so they hold far
    # more mutating cells than a normal crypt's 7 stem cells (adenoma_mutation_factor
    # multiplies their mutation supply), and chromosomal instability adds LOH of any intact
    # SMAD4 allele (18q; CIN_GENES) at adenoma_loh_factor × the normal LOH rate; not TP53,
    # whose loss is late, nor MLH1 (MMR loss is a separate pathway). 1 and 0 leave lesion
    # crypts mutating like normal ones.
    adenoma_mutation_factor: float = 1.0
    adenoma_loh_factor: float = 0.0
    # KRAS inside lesions (LesionPopulation only). A KRAS-mutant lesion crypt divides
    # lesion_kras_factor times faster than the lesion rule gives (None: kras_fission_factor,
    # Nicholson's normal-mucosa value, assumed to carry over), and a fraction
    # kras_first_fraction of lesions start in a KRAS-mutant crypt (APC loss inside a KRAS
    # patch; 0: none). Two candidate mechanisms for KRAS in adenomas.
    kras_first_fraction: float = 0.0
    lesion_kras_factor: float | None = None
    # Per-allele mutation probabilities per stem-cell division, from the genome-wide rate
    # (see HUMAN_RATES_PER_YEAR). Nicholson et al.'s marker-gene rate, 4.44e-6 per
    # division, predicts 15 % of crypts with a fixed driver by age 50 (observed ≈ 1 %).
    mutation: MutationParams = field(default_factory=human_mutation)
    # Fitness w = P_R / (1 − P_R), from niche competition in the calibrated agent model
    # (human_2d_final, normalised to its wild-type control): APC⁻/⁻ 0.74, KRAS* 0.75,
    # TP53⁻/⁻ 0.61 (pooled; the agent model's residual edge), wild type 0.54.
    w_apc_null: float = 2.43
    w_kras: float = 2.56
    w_tp53_null: float = 1.33
    # Mutant stem cells divide faster, so they also mutate more often: division rate
    # relative to wild type in the agent model (APC⁻/⁻ 1.13, KRAS* 1.09, TP53⁻/⁻ 0.39
    # against 0.30 divisions per niche cell per day)
    div_apc_null: float = 3.8
    div_kras: float = 3.7
    div_tp53_null: float = 1.3


def _gene_tables(p: NicheModelParams):
    """Per-gene arrays the compiled kernel reads."""
    mp = p.mutation
    n = len(GENES)
    rate = np.array([mp.gene_rates.get(g, 1.0) for g in GENES], float)
    onco = np.array([g in genotype.ONCOGENES for g in GENES], np.int64)
    return rate, onco, n


@njit(cache=True)
def _fitness(code, apc0, apc1, kras0, kras1, tp0, tp1, w_apc, w_kras, w_tp53):
    """Largest factor among the cell's drivers (no epistasis beyond the strongest). Used
    for both replacement fitness and division rate, with different factors."""
    w = 1.0
    if (code & apc0) and (code & apc1):
        w = max(w, w_apc)
    if (code & kras0) or (code & kras1):
        w = max(w, w_kras)
    if (code & tp0) and (code & tp1):
        w = max(w, w_tp53)
    return w


@njit(cache=True)
def _mutation_rate(code, n_genes, gene_rate, onco, mu, loh, cin, onco_f, mmr_f, mlh1_bits):
    """Total per-division probability of a new hit, summed over alleles, and nothing else.
    Tumour suppressors: first allele μ·rate; once the first is hit, the second by a point
    mutation (μ·rate) or by LOH (μ·rate·loh). Oncogenes: one activating hit, μ·rate·onco_f.
    MLH1 loss multiplies point mutations, not LOH, a chromosomal event; the same rule as
    genotype.mutate in the agent model (without its DNA-damage term). With chromosomal
    instability `cin` (inside adenomas only; 0 elsewhere), any intact allele can also be
    lost by LOH at μ·rate·cin[g]·loh, the first as well as the second; cin is per gene
    (arm-level losses inside adenomas: CIN_GENES)."""
    m = mmr_f if (code & mlh1_bits) == mlh1_bits else 1.0
    total = 0.0
    for g in range(n_genes):
        a0 = (code >> (2 * g)) & 1
        a1 = (code >> (2 * g + 1)) & 1
        r = mu * gene_rate[g] * m
        if onco[g]:
            if not (a0 or a1):
                total += r * onco_f
        else:
            if not a0 and not a1:
                total += 2 * (r + mu * gene_rate[g] * cin[g] * loh)
            elif a0 != a1:
                total += r + mu * gene_rate[g] * (1 + cin[g]) * loh
    return total


@njit(cache=True)
def _mutate(code, n_genes, gene_rate, onco, mu, loh, cin, onco_f, mmr_f, mlh1_bits):
    """Apply one hit, chosen in proportion to the per-allele rates."""
    m = mmr_f if (code & mlh1_bits) == mlh1_bits else 1.0
    total = _mutation_rate(code, n_genes, gene_rate, onco, mu, loh, cin, onco_f, mmr_f, mlh1_bits)
    u = np.random.random() * total
    for g in range(n_genes):
        a0 = (code >> (2 * g)) & 1
        a1 = (code >> (2 * g + 1)) & 1
        r = mu * gene_rate[g] * m
        if onco[g]:
            if not (a0 or a1):
                u -= r * onco_f
                if u <= 0:
                    return code | (1 << (2 * g))
        else:
            if not a0 and not a1:
                u -= 2 * (r + mu * gene_rate[g] * cin[g] * loh)
                if u <= 0:
                    return code | (1 << (2 * g + (0 if np.random.random() < 0.5 else 1)))
            elif a0 != a1:
                u -= r + mu * gene_rate[g] * (1 + cin[g]) * loh
                if u <= 0:
                    return code | (1 << (2 * g + (1 if a0 else 0)))
    return code


@njit(cache=True)
def _evolve(geno, clone, years, lam, div, ring, mut_on, n_genes, gene_rate, onco, mu, loh, cin,
            onco_f, mmr_f, mlh1_bits, apc0, apc1, kras0, kras1, tp0, tp1,
            w_apc, w_kras, w_tp53, d_apc, d_kras, d_tp53):
    """Advance every crypt by `years`, in place (exact stochastic simulation per crypt).
    `clone` (founder labels, copied with genotypes) may have no rows, to skip tracking."""
    n_crypts, n = geno.shape
    track = clone.shape[0] == n_crypts
    w = np.empty(n)
    mrate = np.empty(n)
    for c in range(n_crypts):
        t = 0.0
        while True:
            total = 0.0
            for j in range(n):
                w[j] = lam * _fitness(geno[c, j], apc0, apc1, kras0, kras1, tp0, tp1,
                                      w_apc, w_kras, w_tp53)
                mrate[j] = (div * _fitness(geno[c, j], apc0, apc1, kras0, kras1, tp0, tp1,
                                           d_apc, d_kras, d_tp53)
                            * _mutation_rate(geno[c, j], n_genes, gene_rate, onco, mu, loh, cin,
                                             onco_f, mmr_f, mlh1_bits)) if mut_on else 0.0
                total += w[j] + mrate[j]
            t += -np.log(np.random.random()) / total
            if t > years:
                break
            u = np.random.random() * total
            for j in range(n):
                if u < w[j]:                          # j's daughter replaces a neighbour
                    if ring:
                        k = (j + (1 if np.random.random() < 0.5 else -1)) % n
                    elif j == 0:
                        k = 1
                    elif j == n - 1:
                        k = n - 2
                    else:
                        k = j + (1 if np.random.random() < 0.5 else -1)
                    geno[c, k] = geno[c, j]
                    if track:
                        clone[c, k] = clone[c, j]
                    break
                u -= w[j]
                if u < mrate[j]:                      # a new hit in j's lineage
                    geno[c, j] = _mutate(geno[c, j], n_genes, gene_rate, onco, mu, loh, cin,
                                         onco_f, mmr_f, mlh1_bits)
                    break
                u -= mrate[j]


@njit(cache=True)
def _seed(s):
    np.random.seed(s)


# Reference size for the histology hazard: a 6 mm adenoma at 1.5 × 10⁴ crypts per cm²
# (scripts/run_hybrid.py crypts()).
HISTOLOGY_REF_CRYPTS = 4_241
# Version of the lesion fission rule, recorded with cached crypt-level runs so that runs
# from an older rule are not reused. 2: KRAS fission size-regulated in arrested lesions.
LESION_RULE = 2


def lesion_boost(factor, apc_fraction, size, arrested, saturation):
    """Fission rate of a lesion crypt relative to normal, the one rule used by all three
    models: a growing lesion's crypts divide (1 + (a − 1)·APC-null share) / (1 + n/K)
    times faster; an arrested lesion's crypts divide at exactly the normal rate (neutral
    drift: births balance losses), with no saturation term."""
    growing = (1 + (factor - 1) * apc_fraction) / (1 + size / saturation)
    return np.where(arrested, 1.0, growing)


def arrested_kras_boost(kras_mult, size, saturation):
    """Fission rate relative to normal of a crypt in an arrested lesion, given its KRAS
    multiplier 1 + (k − 1)·KRAS share. Arrest stops APC's extra fission, not KRAS's, but
    KRAS's stays size-regulated like APC's: max(1, multiplier / (1 + n/K)). Without KRAS
    this is neutral drift (1); a KRAS-mutant arrested lesion grows to about n = K(k − 1)
    and stops, where an unregulated multiplier would grow it without bound."""
    return np.maximum(1.0, kras_mult / (1 + size / saturation))


@njit(cache=True)
def _lesion_fission_rates(geno, lesion, size, factor, arrested, fission, kras_factor,
                          saturation, kras_bits, apc_null):
    """Fission rate per lesion crypt, as LesionPopulation._fission had it in NumPy: normal
    fission × lesion_boost (same operations in the same order, so identical values) × the
    KRAS factor in a growing lesion, normal fission × arrested_kras_boost in an arrested
    one, from the APC-null and KRAS-mutant shares of the crypt's stem cells, in one pass
    without crypt-sized temporaries."""
    n_crypts, n = geno.shape
    rate = np.empty(n_crypts)
    for c in range(n_crypts):
        kras = 0
        apc = 0
        for j in range(n):
            if geno[c, j] & kras_bits:
                kras += 1
            if (geno[c, j] & apc_null) == apc_null:
                apc += 1
        les = lesion[c]
        kras_mult = 1 + (kras_factor - 1) * (kras / n)
        if arrested[les]:
            rate[c] = fission * max(1.0, kras_mult / (1 + size[les] / saturation))
        else:
            boost = (1 + (factor[les] - 1) * (apc / n)) / (1 + size[les] / saturation)
            rate[c] = fission * boost * kras_mult
    return rate


class NichePopulation:
    """A fixed number of crypts, each a niche of `n_stem` stem cells."""

    def __init__(self, n_crypts: int, p: NicheModelParams | None = None, seed: int = 0,
                 germline: int = 0):
        self.p = p or NicheModelParams()
        if self.p.topology not in ("ring", "line"):
            raise ValueError("topology must be 'ring' or 'line'")
        self.rng = np.random.default_rng(seed)
        _seed(seed)
        n = self.p.n_stem
        self.geno = np.full((n_crypts, n), germline, dtype=np.int64)
        self.clone = np.arange(n_crypts * n, dtype=np.int64).reshape(n_crypts, n)
        self.lineage = np.arange(n_crypts, dtype=np.int64)    # copied on crypt fission
        # each lineage's APC fission factor, used if it becomes an APC-null lesion
        self.factor = self.p.apc_fission_factor * np.exp(
            self.p.apc_fission_sigma * self.rng.standard_normal(n_crypts))
        self.arrested = np.zeros(n_crypts, bool)              # per lineage
        self.t = 0.0
        self.fissions = 0

    def run(self, years: float, step: float = 0.25, mutation: bool = True) -> None:
        """Advance by `years`: niche dynamics per crypt in exact time, fission in steps."""
        p, mp = self.p, self.p.mutation
        rate, onco, n_genes = _gene_tables(p)
        mlh1 = bit("MLH1", 0) | bit("MLH1", 1)
        args = (p.replacement_per_year, p.divisions_per_year, p.topology == "ring", mutation,
                n_genes, rate, onco, mp.mu, mp.loh_factor, np.zeros(n_genes), mp.oncogene_factor,
                mp.mmr_factor,
                mlh1, bit("APC", 0), bit("APC", 1), bit("KRAS", 0), bit("KRAS", 1),
                bit("TP53", 0), bit("TP53", 1), p.w_apc_null, p.w_kras, p.w_tp53_null,
                p.div_apc_null, p.div_kras, p.div_tp53_null)
        remaining = years
        while remaining > 1e-12:
            dt = min(step, remaining)
            _evolve(self.geno, self.clone, dt, *args)
            self._fission(dt)
            self.t += dt
            remaining -= dt

    def _fission(self, dt: float) -> None:
        p = self.p
        if p.fission_per_year <= 0:
            return
        kras = ((self.geno & (bit("KRAS", 0) | bit("KRAS", 1))) != 0).mean(axis=1)
        apc_null_bits = bit("APC", 0) | bit("APC", 1)
        apc = ((self.geno & apc_null_bits) == apc_null_bits).mean(axis=1)
        boost = np.ones(len(apc))
        lesion = np.flatnonzero(apc > 0)
        if len(lesion):                               # only APC-carrying crypts are boosted
            lin = self.lineage[lesion]
            active = np.unique(lin)                   # lesions that exist can arrest
            self.arrested[active] |= self.rng.random(len(active)) < -np.expm1(
                -p.lesion_arrest_per_year * dt)
            size = np.bincount(lin, weights=apc[lesion] == 1, minlength=len(self.lineage))[lin]
            boost[lesion] = lesion_boost(self.factor[lin], apc[lesion], size, self.arrested[lin],
                                         p.lesion_saturation_crypts)
        kras_mult = 1 + (p.kras_fission_factor - 1) * kras
        rate = p.fission_per_year * boost * kras_mult
        if len(lesion):                               # KRAS stays size-regulated after arrest
            held = lesion[self.arrested[lin]]
            rate[held] = p.fission_per_year * arrested_kras_boost(
                kras_mult[held], size[self.arrested[lin]], p.lesion_saturation_crypts)
        divide = np.flatnonzero(self.rng.random(len(rate)) < -np.expm1(-rate * dt))
        if len(divide):
            lost = self.rng.integers(0, len(rate), len(divide))
            self.geno[lost] = self.geno[divide]
            self.clone[lost] = self.clone[divide]
            self.lineage[lost] = self.lineage[divide]
            self.fissions += len(divide)

    # ---------------------------------------------------------------- read-outs
    def monoclonal(self) -> np.ndarray:
        """Crypts whose stem cells all descend from one founder cell."""
        return (self.clone == self.clone[:, :1]).all(axis=1)

    def fixed(self, mask: int, need_all: bool = True) -> np.ndarray:
        """Crypts in which every stem cell carries `mask` (all bits, or any if not need_all)."""
        hit = (self.geno & mask) == mask if need_all else (self.geno & mask) != 0
        return hit.all(axis=1)

    def lesions(self) -> dict[int, np.ndarray]:
        """APC-null lesions: lineage label -> indices of its APC-null crypts."""
        crypts = np.flatnonzero(self.fixed(bit("APC", 0) | bit("APC", 1)))
        out: dict[int, list] = {}
        for c in crypts:
            out.setdefault(int(self.lineage[c]), []).append(int(c))
        return {k: np.array(v) for k, v in out.items()}

    def driver_crypts(self) -> np.ndarray:
        """Crypts with a fixed hit in any oncogenic driver (APC, KRAS, TP53, SMAD4), one
        allele being enough: what whole-genome sequencing of one crypt would call clonal."""
        fixed = np.zeros(len(self.geno), bool)
        for g in genotype.ONCOGENIC_DRIVERS:
            for a in (0, 1):
                fixed |= self.fixed(bit(g, a))
        return fixed


def seed_abm(sim, k: int, codes) -> None:
    """Give the niche cells of crypt k in an agent-based simulation the allele bitmasks
    `codes`, in niche order (the 2D niche runs up one wall, across the base and up the
    other). The niche must have as many cells as `codes`."""
    crypt = sim.tissue.crypts[k]
    slots = crypt.base_slots
    if len(slots) != len(codes):
        raise ValueError(f"niche has {len(slots)} cells, got {len(codes)} genotypes")
    for s, code in zip(slots, codes):
        i = sim.chains[k][s]
        before = int(sim.pop.alleles[i].sum())
        for g in range(len(GENES)):
            for a in (0, 1):
                sim.pop.alleles[i, g, a] = bool((int(code) >> (2 * g + a)) & 1)
        sim.pop.tmb[i] += max(int(sim.pop.alleles[i].sum()) - before, 0)
        sim._note_lineage(i)


class LesionPopulation:
    """APC-null lesions followed on their own, crypt by crypt, as they grow by fission.

    In a colon of 10^7 crypts each lesion grows into normal tissue: its crypts divide at
    the APC-boosted fission rate (each fission adds a crypt to the lesion) and are lost
    when a neighbouring normal crypt's fission overwrites them (rate `fission_per_year`).
    Simulating lesions directly, rather than whole colons, makes rare progression (a
    second driver in some crypt) affordable to measure.

    Large lesions hold 10^5–10^6 crypts, so memory goes per crypt: genotypes are 16-bit
    (GENO_DTYPE), lesion labels 32-bit, and founder labels are not tracked.
    """

    GENO_DTYPE = np.uint16                    # 2 bits per gene

    def __init__(self, start_ages, p: NicheModelParams | None = None, seed: int = 0):
        assert 2 * len(GENES) <= 8 * np.dtype(self.GENO_DTYPE).itemsize
        self.p = p or NicheModelParams()
        self.rng = np.random.default_rng(seed)
        _seed(seed)
        self.start = np.asarray(start_ages, float)
        self.factor = self.p.apc_fission_factor * np.exp(
            self.p.apc_fission_sigma * self.rng.standard_normal(len(self.start)))
        self.arrested = np.zeros(len(self.start), bool)
        # drawn only when used, so runs without KRAS-first lesions keep their random stream
        self.kras_first = (self.rng.random(len(self.start)) < self.p.kras_first_fraction
                           if self.p.kras_first_fraction > 0 else np.zeros(len(self.start), bool))
        n = self.p.n_stem
        self.geno = np.empty((0, n), self.GENO_DTYPE)
        self._no_clone = np.empty((0, n), np.int64)
        self.lesion = np.empty(0, np.int32)
        self.t = 0.0
        self.first = {}                       # (lesion, event) -> age first seen
        self.exposure = np.zeros(len(self.start))  # histology exposure, as in lesion_sizes

    def run(self, until: float, step: float = 0.25) -> None:
        p, mp = self.p, self.p.mutation
        rate, onco, n_genes = _gene_tables(p)
        mlh1 = bit("MLH1", 0) | bit("MLH1", 1)
        # inside adenomas: more mutating cells per crypt and chromosomal instability
        args = (p.replacement_per_year, p.divisions_per_year * p.adenoma_mutation_factor,
                p.topology == "ring", True, n_genes, rate, onco, mp.mu, mp.loh_factor,
                np.array([p.adenoma_loh_factor if g in CIN_GENES else 0.0 for g in GENES]),
                mp.oncogene_factor, mp.mmr_factor,
                mlh1, bit("APC", 0), bit("APC", 1), bit("KRAS", 0), bit("KRAS", 1),
                bit("TP53", 0), bit("TP53", 1), p.w_apc_null, p.w_kras, p.w_tp53_null,
                p.div_apc_null, p.div_kras, p.div_tp53_null)
        apc_null = bit("APC", 0) | bit("APC", 1)
        while self.t < until - 1e-9:
            dt = min(step, until - self.t)
            new = np.flatnonzero((self.start >= self.t) & (self.start < self.t + dt))
            if len(new):                                  # lesions starting now
                founder = np.where(self.kras_first[new], apc_null | bit("KRAS", 0), apc_null)
                self.geno = np.vstack([self.geno, np.repeat(founder.astype(self.GENO_DTYPE)[:, None],
                                                            p.n_stem, axis=1)])
                self.lesion = np.concatenate([self.lesion, new.astype(self.lesion.dtype)])
            if len(self.geno):
                _evolve(self.geno, self._no_clone, dt, *args)
                self._fission(dt)
                n = self.sizes()
                held = n > 0
                self.exposure[held] += dt * (n[held] / HISTOLOGY_REF_CRYPTS) ** p.histology_size_exponent
            self.t += dt
            self._note_events()

    def _fission(self, dt: float) -> None:
        p = self.p
        started = self.start < self.t + dt
        self.arrested |= started & (self.rng.random(len(self.start))
                                    < -np.expm1(-p.lesion_arrest_per_year * dt))
        rate = _lesion_fission_rates(self.geno, self.lesion,
                                     np.bincount(self.lesion, minlength=len(self.start)),
                                     self.factor, self.arrested, p.fission_per_year,
                                     p.kras_fission_factor if p.lesion_kras_factor is None
                                     else p.lesion_kras_factor,
                                     p.lesion_saturation_crypts,
                                     bit("KRAS", 0) | bit("KRAS", 1), bit("APC", 0) | bit("APC", 1))
        # copies per crypt over the step: Poisson with mean e^(rate·dt) − 1, which matches
        # continuous growth on average (one Bernoulli fission per step undercounts it)
        rate *= dt
        copies = self.rng.poisson(np.expm1(rate, out=rate))
        del rate
        kept = np.flatnonzero(self.rng.random(len(copies)) >= -np.expm1(-p.fission_per_year * dt))
        rows = np.concatenate([kept, np.repeat(np.arange(len(copies)), copies)])
        del kept, copies
        self.geno = self.geno[rows]
        self.lesion = self.lesion[rows]

    def _note_events(self) -> None:
        """Record the first age at which each lesion holds a crypt with a fixed second hit."""
        tp53, smad4 = bit("TP53", 0) | bit("TP53", 1), bit("SMAD4", 0) | bit("SMAD4", 1)
        for name, mask in (("KRAS", bit("KRAS", 0)), ("TP53-/-", tp53), ("SMAD4-/-", smad4),
                           ("invasive", tp53 | smad4)):     # genotype.invasive: both lost
            hit = ((self.geno & mask) == mask).all(axis=1)
            for les in np.unique(self.lesion[hit]):
                self.first.setdefault((int(les), name), self.t)

    def sizes(self) -> np.ndarray:
        """Crypts per lesion (0 for lesions lost or not yet started)."""
        return np.bincount(self.lesion, minlength=len(self.start))

    def histology_probability(self) -> np.ndarray:
        """Probability that each lesion has gained advanced histology by now."""
        return -np.expm1(-self.p.histology_rate_per_year * self.exposure)


def lesion_sizes(start_ages, ages, p: NicheModelParams | None = None, seed: int = 0,
                 dt: float = 0.05, exposure_exponents=None):
    """Lesion sizes (crypts) at each of `ages`, from the size process alone: a birth–death
    process per lesion with births (fissions) at f·a_i/(1 + n/K) per crypt and losses at f
    per crypt, as in LesionPopulation but without the stem cells inside the crypts. Fast
    enough to fit the growth parameters; returns an (len(ages), lesions) array.

    With `exposure_exponents` (β values) it also returns each lesion's histology exposure
    ∫ (n / HISTOLOGY_REF_CRYPTS)^β dt up to each age, shape (len(ages), len(β), lesions):
    the lesion has advanced histology with probability 1 − exp(−rate · exposure)."""
    p = p or NicheModelParams()
    rng = np.random.default_rng(seed)
    start = np.asarray(start_ages, float)
    a = p.apc_fission_factor * np.exp(p.apc_fission_sigma * rng.standard_normal(len(start)))
    f, K = p.fission_per_year, p.lesion_saturation_crypts
    n = np.zeros(len(start), np.int64)
    arrested = np.zeros(len(start), bool)
    betas = None if exposure_exponents is None else np.asarray(exposure_exponents, float)[:, None]
    E = None if betas is None else np.zeros((len(betas), len(start)))
    out, exp_out, t = [], [], 0.0
    for age in ages:
        while t < age - 1e-9:
            h = min(dt, age - t)
            n[(start >= t) & (start < t + h)] = 1
            live = n > 0
            arrested |= live & (rng.random(len(n)) < -np.expm1(-p.lesion_arrest_per_year * h))
            birth = f * lesion_boost(a[live], 1.0, n[live], arrested[live], K)
            n[live] += rng.poisson(np.minimum(n[live] * birth * h, 1e7))
            n[live] = np.minimum(n[live], 10_000_000)       # a lesion cannot outgrow the colon
            n[live] -= rng.binomial(n[live], -np.expm1(-f * h))
            if E is not None:
                held = n > 0
                E[:, held] += h * (n[held] / HISTOLOGY_REF_CRYPTS) ** betas
            t += h
        out.append(n.copy())
        if E is not None:
            exp_out.append(E.copy())
    return np.array(out) if E is None else (np.array(out), np.array(exp_out))
