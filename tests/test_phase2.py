import numpy as np
import pytest

from tumorsim import genotype
from tumorsim import intracellular as ic
from tumorsim.config import Config, MutationParams
from tumorsim.geometry import LUMEN, STROMA
from tumorsim.simulation import Simulation

G = genotype.GENE_INDEX


def _sim(mu=0.0, **escape):
    cfg = Config()
    cfg.mutation.mu = mu
    for k, v in escape.items():
        setattr(cfg.escape, k, v)
    return Simulation(cfg, seed=0)


def _add_free(sim, r, c, alleles=None):
    alleles = genotype.wild_type(1)[0] if alleles is None else alleles
    i = sim.pop.add((r, c), 0, -1, ic.quiescent_state(1)[0], alleles, sim.t)
    sim.grid[r, c] = i
    return i


def _consistent(sim):
    for i in sim.pop.live():
        assert sim.grid[sim.pop.row[i], sim.pop.col[i]] == i
        if sim.pop.slot[i] >= 0:
            assert sim.chains[sim.pop.crypt[i]][sim.pop.slot[i]] == i
    assert (sim.grid >= 0).sum() == len(sim.pop.live())


# ---------------------------------------------------------------- mutation
@pytest.mark.parametrize("scenario,gene", [("fap", "APC"), ("lynch", "MLH1")])
def test_germline_scenarios_carry_one_inherited_hit(scenario, gene):
    a = genotype.germline(4, scenario)
    assert a[:, G[gene], 0].all() and not a[:, G[gene], 1].any()
    assert a.sum() == 4
    assert (genotype.genotype_key(a) == 0).all()     # one hit is not a loss of function


def test_unknown_scenario_is_rejected():
    with pytest.raises(ValueError):
        genotype.germline(1, "unknown")


def test_certain_mutation_hits_every_intact_allele_and_activates_kras():
    p = MutationParams(mu=1.0, oncogene_factor=1.0)
    p.gene_rates = {g: (0.0 if g == "RB1" else 1.0) for g in p.gene_rates}   # certain hits
    a = genotype.wild_type(1)[0]
    genotype.mutate(a, 0.0, p, np.random.default_rng(0))
    for gene, rate in p.gene_rates.items():
        expected = (1 if gene in genotype.ONCOGENES else 2) if rate > 0 else 0
        assert a[G[gene]].sum() == expected


def test_second_hit_by_loh_and_mmr_mutator():
    rng = np.random.default_rng(1)
    n = 20000

    def rate(gene_start, gene, **kw):
        p = MutationParams(**kw)
        hits = 0
        for _ in range(n):
            a = genotype.germline(1, gene_start)[0]
            hits += any(g == gene for g, _ in genotype.mutate(a, 0.0, p, rng))
        return hits / n

    # FAP cell: second APC hit at (μ + loh·μ) = 0.011
    assert rate("fap", "APC", mu=1e-3) == pytest.approx(0.011, rel=0.15)
    # MLH1-null cell: TP53 first hits at 2·μ·mmr = 0.02 instead of 0.0002
    p = MutationParams(mu=1e-4)
    hits = 0
    for _ in range(n):
        a = genotype.wild_type(1)[0]
        a[G["MLH1"]] = True
        hits += any(g == "TP53" for g, _ in genotype.mutate(a, 0.0, p, rng))
    assert hits / n == pytest.approx(0.02, rel=0.15)


def test_mutations_are_logged_at_division():
    sim = _sim(mu=1.0)
    sim._divide_on_chain(sim.chains[0][46])
    assert {e["gene"] for e in sim.mutation_log} >= {"APC", "TP53", "SMAD4"}


# ---------------------------------------------------------------- escape
def test_apc_null_chain_cell_divides_out_of_the_layer():
    sim = _sim(p_off_plane_apc=1.0)
    occ = sim.chains[0]
    i = occ[20]                                    # left wall, next to the crypt lumen
    sim.pop.alleles[i, G["APC"]] = True
    before = occ.copy()
    sim._divide(i)
    assert np.array_equal(occ, before)             # the chain is not pushed
    child = sim.pop.n - 1
    assert sim.pop.slot[child] == -1
    assert sim.tissue.types[sim.pop.row[child], sim.pop.col[child]] == LUMEN
    assert max(abs(sim.pop.row[child] - sim.pop.row[i]),
               abs(sim.pop.col[child] - sim.pop.col[i])) == 1
    _consistent(sim)


def test_anoikis_kills_detached_cells_unless_kras_active():
    sim = _sim()
    r0 = sim.tissue.surface_row - 1                 # oxygenated band just above the surface
    kras = genotype.wild_type(1)[0]
    kras[G["KRAS"], 0] = True
    wt_ids = [_add_free(sim, r0, c) for c in range(0, sim.tissue.nx, 4)]
    kras_ids = [_add_free(sim, r0, c, kras.copy()) for c in range(2, sim.tissue.nx, 4)]
    sim.run(6.0)
    assert sim.pop.alive[wt_ids].mean() < 0.2      # half-life ≈ 1.4 h
    assert sim.pop.alive[kras_ids].mean() > 0.8


def test_only_smad4_tp53_double_loss_can_enter_stroma():
    sim = _sim()
    r = sim.tissue.base_row + 6                     # deep lamina propria, far from lumen
    c = 2
    assert sim.tissue.types[r, c] == STROMA
    i = _add_free(sim, r, c)
    assert sim._find_space((r, c), sim._can_invade(i)) is None
    sim.pop.alleles[i, G["SMAD4"]] = True
    assert sim._find_space((r, c), sim._can_invade(i)) is None   # SMAD4 alone is not enough
    sim.pop.alleles[i, G["TP53"]] = True
    path = sim._find_space((r, c), sim._can_invade(i))
    assert path is not None and sim.tissue.types[path[-1]] == STROMA


def test_free_division_pushes_neighbours_and_blocks_when_crowded():
    sim = _sim(push_radius=2)
    r0, c0 = 10, 20
    centre = _add_free(sim, r0, c0)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr or dc:
                _add_free(sim, r0 + dr, c0 + dc)
    assert sim.inputs(np.array([centre])).contact[0] == 1.0
    n_before = len(sim.pop.live())
    assert sim._divide_free(centre)                 # ring of radius 1 is pushed outward
    assert len(sim.pop.live()) == n_before + 1
    _consistent(sim)

    sim1 = _sim(push_radius=1)
    centre = _add_free(sim1, r0, c0)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr or dc:
                _add_free(sim1, r0 + dr, c0 + dc)
    sim1.pop.phase[centre] = 3
    sim1._divide(centre)
    assert sim1.counts["blocked"].sum() == 1
    _consistent(sim1)


def test_chain_cells_feel_no_contact_signal():
    sim = _sim()
    idx = sim.pop.live()
    assert not sim.inputs(idx).contact.any()


def test_tumour_milestone_needs_sustained_threshold():
    sim = _sim(adenoma_cells=3, milestone_persistence_h=5.0)
    r0 = sim.tissue.surface_row - 1
    kras = genotype.wild_type(1)[0]
    kras[G["KRAS"], 0] = True
    cells = [_add_free(sim, r0, c, kras.copy()) for c in (0, 4, 8)]
    sim.cfg.cell_cycle.apoptosis_base = 0.0
    sim.run(2.0)
    assert "adenoma" not in sim.milestones           # above threshold, but not for long enough
    for i in cells[:1]:
        sim._remove(i, "anoikis")                    # dips below: the streak resets
    sim.run(2.0)
    _add_free(sim, r0, 12, kras.copy())
    t_onset = sim.t
    sim.run(6.0)
    assert sim.milestones["adenoma"] == pytest.approx(t_onset + 1.0, abs=1.01)


# ---------------------------------------------------------------- review regressions
def test_competing_risks_use_total_hazard_and_split_causes():
    from tumorsim.simulation import sample_competing_risks
    n, dt = 400_000, 0.1
    rates = np.vstack([np.full(n, 0.5), np.full(n, 0.5), np.full(n, 1.0)])
    dies, cause = sample_competing_risks(rates, dt, np.random.default_rng(0))
    assert dies.mean() == pytest.approx(1 - np.exp(-2.0 * dt), rel=0.01)    # 0.181, not 0.188
    frac = np.bincount(cause, minlength=3) / dies.sum()
    np.testing.assert_allclose(frac, [0.25, 0.25, 0.5], atol=0.01)


@pytest.mark.parametrize("name", ["k_erk", "d27"])
@pytest.mark.parametrize("use_numba", [False, True])
def test_zero_loss_rate_stays_finite(name, use_numba):
    if use_numba and ic._kernel is None:
        pytest.skip("numba not installed")
    p = Config().intracellular
    setattr(p, name, 0.0)
    n = 3
    full = lambda v: np.full(n, float(v))
    inp = ic.Inputs(full(1), full(1), full(0), full(20), full(5), full(1), full(0))
    x = ic.integrate(ic.quiescent_state(n), inp, ic.Modifiers.wild_type(n), p, 1.0,
                     use_numba=use_numba)
    assert np.isfinite(x).all()
    if name == "d27":                                  # pure production: p27 grows by P·t
        assert x[0, ic.P27] == pytest.approx(p.k27_c * ic.hill(np.array([1.0]), p.K_contact,
                                                                 p.n_contact)[0], rel=1e-6)


def test_initial_genotypes_are_in_the_first_record():
    sim = Simulation(Config(), seed=0, initial_genotypes={3: ["APC", "KRAS"]})
    assert sim.recorder.series["mutant_cells"][0] == 3
    assert sim.milestones["APC+KRAS cell"] == 0.0


def test_empty_crypt_is_not_apc_null():
    sim = _sim()
    for i in list(sim.chains[2]):
        sim._remove(i, "apoptosis")
    sim.step()
    assert "APC-null crypt" not in sim.milestones


def test_sustained_milestone_sees_dips_between_records():
    cfg = Config()
    cfg.mutation.mu = 0.0
    cfg.escape.adenoma_cells = 3
    cfg.escape.milestone_persistence_h = 5.0
    cfg.escape.anoikis_rate = 0.0
    cfg.cell_cycle.apoptosis_base = 0.0
    cfg.simulation.record_interval_h = 1000.0           # samples far apart
    sim = Simulation(cfg, seed=0)
    r0 = sim.tissue.surface_row - 1
    cells = [_add_free(sim, r0, c) for c in (0, 4, 8)]
    sim.run(3.0)
    sim._remove(cells[0], "anoikis")                    # one step below threshold
    sim.step()
    _add_free(sim, r0, 0)
    sim.run(3.0)                                        # 6.1 h since start, 3 h since the dip
    assert "adenoma" not in sim.milestones
    sim.run(2.5)
    assert "adenoma" in sim.milestones
