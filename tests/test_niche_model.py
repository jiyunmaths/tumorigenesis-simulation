"""The per-crypt niche model for long time scales (tumorsim/niche_model.py)."""
import numpy as np
import pytest

from tumorsim import genotype
from tumorsim.config import Config
from tumorsim.niche_model import (NicheModelParams, NichePopulation, _mutation_rate, bit,
                                  human_mutation, seed_abm)
from tumorsim.simulation import Simulation

APC_NULL = bit("APC", 0) | bit("APC", 1)


def test_neutral_ring_reproduces_the_conversion_times_lambda_was_inferred_from():
    """N = 7, λ = 1.3 per stem cell per year on a ring (Nicholson et al. 2018 report a
    median of 6.3 years); without mutation or fission."""
    pop = NichePopulation(4000, NicheModelParams(fission_per_year=0.0), seed=1)
    converted = np.full(4000, np.nan)
    for year in np.arange(0.5, 30.01, 0.5):
        pop.run(0.5, mutation=False)
        converted[np.isnan(converted) & pop.monoclonal()] = year
    assert 4.5 < np.nanmedian(converted) < 6.5
    assert np.isnan(converted).mean() < 0.01


@pytest.mark.parametrize("w", [1.0, 2.43])
def test_biased_ring_matches_the_fixation_probability_of_the_moran_ring(w):
    """One mutant among 7: fixation probability (1 − 1/w) / (1 − 1/w^7), 1/7 if neutral."""
    n, crypts = 7, 3000
    p = NicheModelParams(fission_per_year=0.0, w_apc_null=w)
    pop = NichePopulation(crypts, p, seed=2)
    pop.geno[:, 0] = APC_NULL
    pop.run(60.0, mutation=False)
    fixed = pop.fixed(APC_NULL).mean()
    lost = ((pop.geno & APC_NULL) == 0).all(axis=1).mean()
    assert fixed + lost > 0.99                                  # all resolved
    expected = 1 / n if w == 1.0 else (1 - 1 / w) / (1 - w ** -n)
    assert fixed == pytest.approx(expected, abs=3 * np.sqrt(expected * (1 - expected) / crypts))


def test_fission_keeps_crypt_number_and_expands_kras_crypts():
    p = NicheModelParams(fission_per_year=0.05, kras_fission_factor=10.0)
    pop = NichePopulation(5000, p, seed=3)
    pop.geno[:500] = bit("KRAS", 0)                            # 10 % KRAS-fixed crypts
    pop.run(10.0, mutation=False)
    assert pop.geno.shape == (5000, 7)
    assert pop.fixed(bit("KRAS", 0)).mean() > 0.2              # 10x fission spreads them


def test_mutation_rates_follow_the_two_hit_rules():
    mp = human_mutation()
    rate = np.array([mp.gene_rates[g] for g in genotype.GENES])
    onco = np.array([g in genotype.ONCOGENES for g in genotype.GENES], np.int64)
    args = (len(genotype.GENES), rate, onco, mp.mu, mp.loh_factor, np.zeros(len(genotype.GENES)),
            mp.oncogene_factor,
            mp.mmr_factor, bit("MLH1", 0) | bit("MLH1", 1))
    wt = _mutation_rate(0, *args)
    expected = sum(2 * mp.mu * r for g, r in zip(genotype.GENES, rate) if g not in genotype.ONCOGENES)
    expected += sum(mp.mu * r * mp.oncogene_factor for g, r in zip(genotype.GENES, rate)
                    if g in genotype.ONCOGENES)
    assert wt == pytest.approx(expected)
    one_hit = _mutation_rate(bit("APC", 0), *args)              # APC second hit: point or LOH
    assert one_hit - wt == pytest.approx(mp.mu * (1 + mp.loh_factor - 2))
    mmr = _mutation_rate(bit("MLH1", 0) | bit("MLH1", 1), *args)
    assert mmr > 50 * wt                                        # MMR loss is a mutator


def test_human_rates_put_driver_crypts_below_the_observed_one_percent():
    """Lee-Six et al. 2019: ≈ 1 % of normal crypts carry a probable driver in middle age,
    across all driver genes; our four genes must stay below that."""
    pop = NichePopulation(100_000, NicheModelParams(), seed=4)
    pop.run(50.0)
    assert 0.0001 < pop.driver_crypts().mean() < 0.01


def test_seed_abm_hands_a_niche_to_the_agent_model():
    cfg = Config.from_yaml("configs/human_2d.yaml")
    cfg.geometry.n_crypts = 2
    sim = Simulation(cfg, seed=0)
    codes = [APC_NULL] * 4 + [0] * 3
    seed_abm(sim, 1, codes)
    cells = sim.chains[1][sim.tissue.crypts[1].base_slots]
    apc = genotype.tsg_function(sim.pop.alleles[cells], "APC")
    assert apc.tolist() == [0, 0, 0, 0, 1, 1, 1]
    assert (sim.pop.tmb[cells[:4]] >= 2).all()
    with pytest.raises(ValueError):
        seed_abm(sim, 0, codes[:5])


def test_apc_null_crypts_grow_into_lesions_by_fission():
    p = NicheModelParams(fission_per_year=0.01, apc_fission_factor=50.0, apc_fission_sigma=0.0,
                         lesion_saturation_crypts=float("inf"),
                         lesion_arrest_per_year=0.0)
    pop = NichePopulation(20_000, p, seed=5)
    pop.geno[:10] = APC_NULL                                    # 10 one-crypt lesions
    pop.run(10.0, mutation=False)
    sizes = sorted(len(v) for v in pop.lesions().values())
    # each grows at 0.5 per year: e^5 ≈ 150 crypts after 10 years, on average
    assert len(sizes) >= 8 and 40 < np.mean(sizes) < 400
    assert pop.fixed(APC_NULL).sum() == sum(sizes)


def test_lesions_grow_from_one_crypt_and_can_be_lost():
    from tumorsim.niche_model import LesionPopulation
    p = NicheModelParams(fission_per_year=0.01, apc_fission_factor=50.0, apc_fission_sigma=0.0,
                         lesion_saturation_crypts=float("inf"),
                         lesion_arrest_per_year=0.0)
    les = LesionPopulation(np.zeros(200), p, seed=6)
    les.run(10.0)
    sizes = les.sizes()
    assert sizes.max() > 50 and np.median(sizes) > 20          # e^(0.5·10) ≈ 150 on average
    assert ((les.geno & APC_NULL) == APC_NULL).all()            # every lesion crypt APC-null
    assert len(sizes) == 200 and sizes.sum() == len(les.geno)


def test_kras_first_lesions_start_kras_mutant_and_the_defaults_leave_runs_unchanged():
    from tumorsim.niche_model import LesionPopulation
    kras = bit("KRAS", 0)
    base = NicheModelParams(apc_fission_factor=20.0, lesion_arrest_per_year=0.0)
    first = LesionPopulation(np.zeros(400), NicheModelParams(**{**base.__dict__, "kras_first_fraction": 0.5}), seed=2)
    first.run(0.25)
    founders = first.geno[np.isin(first.lesion, np.flatnonzero(first.kras_first))]
    assert 150 < first.kras_first.sum() < 250 and ((founders & kras) != 0).all()
    assert ((first.geno[~np.isin(first.lesion, np.flatnonzero(first.kras_first))] & kras) == 0).mean() > 0.99
    # q = 0 draws nothing and k_L = None is the normal-mucosa factor: both leave runs as before
    runs = []
    for p in (base, NicheModelParams(**{**base.__dict__, "lesion_kras_factor": base.kras_fission_factor})):
        runs.append(LesionPopulation(np.zeros(100), p, seed=4))   # seeds numba's global stream
        runs[-1].run(5.0)
    assert np.array_equal(runs[0].geno, runs[1].geno) and runs[0].sizes().sum() > 100


def test_compiled_lesion_fission_rates_equal_the_numpy_rule():
    """The compiled per-crypt rates must equal lesion_boost × the KRAS factor (growing) and
    arrested_kras_boost (arrested) bit for bit, so that results do not depend on which
    implementation ran."""
    from tumorsim.niche_model import (LesionPopulation, _lesion_fission_rates, arrested_kras_boost,
                                      lesion_boost)
    rng = np.random.default_rng(0)
    kras_bits = bit("KRAS", 0) | bit("KRAS", 1)
    geno = rng.choice([0, APC_NULL, bit("APC", 0), bit("KRAS", 0), APC_NULL | bit("KRAS", 0)],
                      (5000, 7)).astype(LesionPopulation.GENO_DTYPE)
    lesion = rng.integers(0, 50, 5000).astype(np.int32)
    factor, arrested = 3 * np.exp(rng.standard_normal(50)), rng.random(50) < 0.3
    size = np.bincount(lesion, minlength=50)
    kras = ((geno & kras_bits) != 0).mean(axis=1)
    apc = ((geno & APC_NULL) == APC_NULL).mean(axis=1)
    kras_mult = 1 + (10.0 - 1) * kras
    expected = np.where(arrested[lesion], 0.007 * arrested_kras_boost(kras_mult, size[lesion], 3000.0),
                        0.007 * lesion_boost(factor[lesion], apc, size[lesion], arrested[lesion], 3000.0)
                        * kras_mult)
    got = _lesion_fission_rates(geno, lesion, size, factor, arrested, 0.007, 10.0, 3000.0,
                                kras_bits, APC_NULL)
    assert np.array_equal(got, expected)



def test_saturating_growth_makes_lesions_plateau():
    from tumorsim.niche_model import lesion_sizes
    p = NicheModelParams(fission_per_year=0.02, apc_fission_factor=50.0, apc_fission_sigma=0.0,
                         lesion_saturation_crypts=100.0, lesion_arrest_per_year=0.0)
    early, late = lesion_sizes(np.zeros(400), (30, 60), p, seed=7)
    # births f·a/(1 + n/K) balance losses f at n = K(a − 1) ≈ 4,900, approached slowly;
    # without saturation the net rate f(a − 1) ≈ 1 per year would grow them e^30-fold
    assert np.median(late[late > 0]) < 4900
    assert np.median(late[late > 0]) < 2 * np.median(early[early > 0])


def test_fast_size_model_agrees_with_the_lesion_simulation():
    from tumorsim.niche_model import LesionPopulation, lesion_sizes
    p = NicheModelParams(fission_per_year=0.02, apc_fission_factor=20.0, apc_fission_sigma=0.5,
                         lesion_saturation_crypts=500.0, lesion_arrest_per_year=0.0)
    les = LesionPopulation(np.zeros(1000), p, seed=8)
    les.run(15.0)
    full = les.sizes()
    fast = lesion_sizes(np.zeros(1000), (15.0,), p, seed=9)[0]
    # sizes are heavy-tailed (log-normal growth rates), so compare medians, not means
    assert np.median(fast[fast > 0]) == pytest.approx(np.median(full[full > 0]), rel=0.2)
    assert np.mean(fast == 0) == pytest.approx(np.mean(full == 0), abs=0.05)


def test_arrested_lesions_stop_growing():
    from tumorsim.niche_model import lesion_sizes
    grow = NicheModelParams(fission_per_year=0.02, apc_fission_factor=30.0, apc_fission_sigma=0.0,
                            lesion_saturation_crypts=float("inf"),
                         lesion_arrest_per_year=0.0)
    stop = NicheModelParams(**{**grow.__dict__, "lesion_arrest_per_year": 1.0})
    free = lesion_sizes(np.zeros(500), (20.0,), grow, seed=10)[0]
    arrested = lesion_sizes(np.zeros(500), (20.0,), stop, seed=10)[0]
    # growing: e^(0.58·20) ≈ 10^5 crypts; arrested after ~1 year: ≈ e^0.58 ≈ 2 and drifting
    assert np.median(free) > 1e4 and np.median(arrested[arrested > 0]) < 20


def test_arrest_is_neutral_drift_in_every_model():
    """An arrested lesion's crypts divide at the normal rate, without saturation, in the
    fast, lesion and colon models alike (they once disagreed: births f vs f/(1 + n/K))."""
    from tumorsim.niche_model import lesion_boost
    b = lesion_boost(np.array([30.0, 30.0]), 1.0, np.array([30_000, 30_000]),
                     np.array([False, True]), 30_000.0)
    assert b[0] == pytest.approx(15.0) and b[1] == 1.0


def test_kras_in_an_arrested_lesion_is_size_regulated():
    """Arrest stops APC's extra fission; a KRAS-mutant crypt keeps an advantage that falls
    with lesion size, so it expands a small arrested lesion but cannot grow a large one
    (net rate f·(k − 1) at any size before; here zero from n = K(k − 1))."""
    from tumorsim.niche_model import arrested_kras_boost
    k, K = 20.0, 3000.0
    b = arrested_kras_boost(np.array([1.0, k, k, k]), np.array([3e6, 10, K * (k - 1), 3e6]), K)
    assert b[0] == 1.0 and b[1] > 19 and b[2] == pytest.approx(1.0) and b[3] == 1.0


def test_fast_and_lesion_models_agree_with_arrest():
    from tumorsim.niche_model import LesionPopulation, lesion_sizes
    p = NicheModelParams(fission_per_year=0.02, apc_fission_factor=20.0, apc_fission_sigma=0.3,
                         lesion_saturation_crypts=3000.0, lesion_arrest_per_year=0.1)
    les = LesionPopulation(np.zeros(1000), p, seed=11)
    les.run(25.0)
    full = les.sizes()
    fast = lesion_sizes(np.zeros(1000), (25.0,), p, seed=12)[0]
    # sizes span 1 to 10^4 crypts: compare the upper quantiles of log size
    q = lambda x: np.quantile(np.log1p(x), [0.5, 0.75, 0.9])          # noqa: E731
    np.testing.assert_allclose(q(fast), q(full), atol=0.4)
    assert np.mean(fast >= 100) == pytest.approx(np.mean(full >= 100), abs=0.05)
    assert les.arrested.mean() > 0.85                         # most lesions arrested by 25 y


@pytest.mark.parametrize("mlh1_null", [False, True])
def test_second_hit_rule_matches_the_agent_model(mlh1_null):
    """The niche model's second-hit rate equals the agent model's per-division probability
    (genotype.mutate, no DNA damage): point mutation raised by MMR loss plus unscaled LOH,
    so (mmr + loh)·μ with MLH1 lost, not mmr·loh·μ."""
    from tumorsim.config import MutationParams
    mp = MutationParams(mu=1e-4, loh_factor=10.0, mmr_factor=100.0, damage_factor=0.0,
                        gene_rates={g: (1.0 if g == "APC" else 0.0) for g in genotype.GENES})
    rate = np.array([mp.gene_rates[g] for g in genotype.GENES])
    onco = np.array([g in genotype.ONCOGENES for g in genotype.GENES], np.int64)
    mlh1 = bit("MLH1", 0) | bit("MLH1", 1)
    code = bit("APC", 0) | (mlh1 if mlh1_null else 0)
    niche = _mutation_rate(code, len(genotype.GENES), rate, onco, mp.mu, mp.loh_factor,
                           np.zeros(len(genotype.GENES)), mp.oncogene_factor, mp.mmr_factor, mlh1)
    n, hits = 200_000, 0
    rng = np.random.default_rng(5)
    cell = genotype.wild_type(1)[0]
    cell[genotype.GENE_INDEX["APC"], 0] = True
    if mlh1_null:
        cell[genotype.GENE_INDEX["MLH1"]] = True
    for _ in range(n):
        hits += bool(genotype.mutate(cell.copy(), 0.0, mp, rng))
    expected = mp.mu * ((mp.mmr_factor if mlh1_null else 1.0) + mp.loh_factor)
    assert niche == pytest.approx(expected)
    assert hits / n == pytest.approx(expected, rel=4 / np.sqrt(expected * n))


def test_histology_exposure_integrates_size_over_time_in_both_models():
    """Without fission a lesion stays one crypt, so its exposure is (age − start)·(1/ref)^β
    in the fast model and in the crypt-level lesion simulation."""
    from tumorsim.niche_model import HISTOLOGY_REF_CRYPTS, LesionPopulation, lesion_sizes
    p = NicheModelParams(fission_per_year=0.0, histology_size_exponent=1.0, histology_rate_per_year=0.5)
    start = [10.0, 30.0]
    expected = (50 - np.array(start)) / HISTOLOGY_REF_CRYPTS
    _, E = lesion_sizes(start, (50,), p, exposure_exponents=[0.0, 1.0])
    assert E[0, 0] == pytest.approx(50 - np.array(start), abs=0.06)      # one 0.05-year step
    assert E[0, 1] == pytest.approx(expected, rel=0.01)
    les = LesionPopulation(start, p)
    les.run(50)
    assert les.exposure == pytest.approx(expected)
    assert les.histology_probability() == pytest.approx(-np.expm1(-0.5 * expected))


def test_chromosomal_instability_adds_loh_to_both_alleles():
    """With cin, an intact tumour-suppressor allele is also lost by LOH at μ·cin·loh: both
    alleles of a wild-type gene, and the last one on top of its usual μ·(1 + loh)."""
    mp = human_mutation()
    rate = np.array([1.0 if g == "SMAD4" else 0.0 for g in genotype.GENES])
    onco = np.array([g in genotype.ONCOGENES for g in genotype.GENES], np.int64)
    mlh1 = bit("MLH1", 0) | bit("MLH1", 1)
    f = lambda code, cin: _mutation_rate(code, len(genotype.GENES), rate, onco, mp.mu,  # noqa: E731
                                         mp.loh_factor, np.full(len(genotype.GENES), cin),
                                         mp.oncogene_factor, mp.mmr_factor, mlh1)
    assert f(0, 0.0) == pytest.approx(2 * mp.mu)
    assert f(0, 3.0) == pytest.approx(2 * mp.mu * (1 + 3.0 * mp.loh_factor))
    one = bit("SMAD4", 0)
    assert f(one, 0.0) == pytest.approx(mp.mu * (1 + mp.loh_factor))
    assert f(one, 3.0) == pytest.approx(mp.mu * (1 + 4.0 * mp.loh_factor))


def test_chromosomal_instability_spares_mlh1():
    """CIN inside lesions acts on SMAD4 (18q) only: an MLH1 heterozygote in a lesion with a
    large CIN factor still loses its last MLH1 allele at the normal rate."""
    from tumorsim.niche_model import CIN_GENES, LesionPopulation
    assert set(CIN_GENES) == {"SMAD4"}
    p = NicheModelParams(fission_per_year=0.0, adenoma_loh_factor=100.0)
    les = LesionPopulation([0.0], p, seed=1)
    les.run(0.25)
    mp = p.mutation
    rate, onco, n_genes = __import__("tumorsim.niche_model", fromlist=["_gene_tables"])._gene_tables(p)
    cin = np.array([p.adenoma_loh_factor if g in CIN_GENES else 0.0 for g in genotype.GENES])
    mlh1 = bit("MLH1", 0) | bit("MLH1", 1)
    base = _mutation_rate(APC_NULL, n_genes, rate, onco, mp.mu, mp.loh_factor, np.zeros(n_genes),
                          mp.oncogene_factor, mp.mmr_factor, mlh1)
    with_mlh1_hit = _mutation_rate(APC_NULL | bit("MLH1", 0), n_genes, rate, onco, mp.mu, mp.loh_factor,
                                   cin, mp.oncogene_factor, mp.mmr_factor, mlh1)
    no_mlh1_hit = _mutation_rate(APC_NULL, n_genes, rate, onco, mp.mu, mp.loh_factor, cin,
                                 mp.oncogene_factor, mp.mmr_factor, mlh1)
    mlh1_rate = mp.gene_rates["MLH1"] * mp.mu
    assert with_mlh1_hit - no_mlh1_hit == pytest.approx(mlh1_rate * (1 + mp.loh_factor) - 2 * mlh1_rate)
    assert base < no_mlh1_hit                              # CIN does raise SMAD4 losses
