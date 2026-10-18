import numpy as np
import pytest

from tumorsim import genotype
from tumorsim.config import Config, ImmuneParams
from tumorsim.geometry import STROMA, VESSEL
from tumorsim.immune import NK_CELL, T_CELL, kill_rates
from tumorsim.simulation import Simulation

G = genotype.GENE_INDEX


def _sim(**immune):
    cfg = Config()
    cfg.mutation.mu = 0.0
    for k, v in immune.items():
        setattr(cfg.immune, k, v)
    return Simulation(cfg, seed=0)


def _alleles(*lost, gained=()):
    a = genotype.wild_type(1)
    for g in lost:
        a[0, G[g]] = True
    for g in gained:
        a[0, G[g], 0] = True
    return a


# ---------------------------------------------------------------- neoantigens
def test_mismatch_repair_loss_multiplies_passenger_burden():
    sim = _sim()
    i, j = sim.chains[0][46], sim.chains[0][45]
    sim.pop.alleles[j, G["MLH1"]] = True
    for _ in range(2000):
        sim._mutate(i)
        sim._mutate(j)
    rate = sim.cfg.mutation.passenger_rate
    assert sim.pop.tmb[i] / 2000 == pytest.approx(rate, rel=0.3)
    assert sim.pop.tmb[j] / 2000 == pytest.approx(rate * sim.cfg.mutation.mmr_factor, rel=0.1)


def test_daughters_inherit_mutation_burden():
    sim = _sim()
    mother = sim.chains[0][46]
    sim.pop.tmb[mother] = 40
    sim._divide_on_chain(mother)
    child = sim.pop.n - 1
    assert sim.pop.tmb[child] >= 40 and sim.pop.tmb[mother] >= 40


def test_immunogenicity_rises_with_burden():
    imm = genotype.immunogenicity(np.array([0, 50, 500]), 50.0)
    np.testing.assert_allclose(imm, [0.0, 0.5, 500 / 550])


# ---------------------------------------------------------------- killing rules
def test_t_cells_need_neoantigens_and_mhc():
    p, tmb = ImmuneParams(), np.array([500])
    hot = kill_rates(T_CELL, _alleles("APC"), tmb, 0.0, p)[0]
    cold = kill_rates(T_CELL, _alleles("APC"), np.array([0]), 0.0, p)[0]
    b2m = kill_rates(T_CELL, _alleles("APC", "B2M"), tmb, 0.0, p)[0]
    assert hot > 1.5 and cold == 0.0 and b2m == 0.0


def test_pd_l1_and_exhaustion_blunt_t_cells():
    p, tmb = ImmuneParams(), np.array([500])
    full = kill_rates(T_CELL, _alleles("APC"), tmb, 0.0, p)[0]
    pdl1 = kill_rates(T_CELL, _alleles("APC", gained=("CD274",)), tmb, 0.0, p)[0]
    tired = kill_rates(T_CELL, _alleles("APC"), tmb, 1.0, p)[0]
    assert pdl1 == pytest.approx(full * (1 - p.pdl1_block)) and tired == 0.0


def test_nk_cells_kill_cells_that_lost_mhc():
    p, tmb = ImmuneParams(), np.array([0])
    assert kill_rates(NK_CELL, _alleles("APC", "B2M"), tmb, 0.0, p)[0] == p.kill_rate_nk
    assert kill_rates(NK_CELL, _alleles("B2M"), tmb, 0.0, p)[0] == 0.0   # no stress ligands
    assert kill_rates(NK_CELL, _alleles("APC"), tmb, 0.0, p)[0] == 0.0            # MHC-I present
    assert kill_rates(NK_CELL, _alleles(), tmb, 0.0, p)[0] == 0.0                  # normal cell


def test_t_cell_kills_an_immunogenic_neighbour_and_tires():
    sim = _sim()
    target = sim.chains[0][30]
    sim.pop.alleles[target, G["APC"]] = True
    sim.pop.tmb[target] = 1000
    r, c = sim.pop.row[target], sim.pop.col[target]
    t = sim.immune._add(T_CELL, (int(r), int(c) + 1), 0.0)
    for _ in range(200):
        if not sim.pop.alive[target]:
            break
        sim.immune._kill(t, sim, 0.1)
    assert not sim.pop.alive[target] and sim.counts["killed_by_T"].sum() == 1
    assert sim.immune.exhaustion[t] == pytest.approx(sim.cfg.immune.exhaustion_per_kill)


# ---------------------------------------------------------------- recruitment & movement
def test_normal_tissue_recruits_no_immune_cells():
    sim = _sim()
    sim.run(48.0)
    assert not sim.immune.chemokine.any() and not len(sim.immune.live())


def test_tumour_recruits_from_vessels_and_cells_stay_in_tissue():
    sim = Simulation(_sim().cfg, seed=0,
                     initial_genotypes={3: ["APC", "KRAS", "TP53", "SMAD4", "MLH1"]})
    sim.run(6 * 24.0)
    live = sim.immune.live()
    assert len(live) > 0 and sim.immune.recruited >= len(live)
    rows = np.asarray(sim.immune.row)[live]
    cols = np.asarray(sim.immune.col)[live]
    site = sim.tissue.types[rows, cols]
    in_tissue = np.isin(site, (STROMA, VESSEL)) | (sim.grid[rows, cols] >= 0)
    assert in_tissue.all()                                    # never in empty lumen
    assert (sim.immune.grid[rows, cols] == live).all()        # one per site, consistent


def test_immunity_can_be_switched_off():
    cfg = _sim().cfg
    cfg.immune.enabled = False
    sim = Simulation(cfg, seed=0, initial_genotypes={3: ["APC", "KRAS", "TP53", "SMAD4"]})
    sim.run(5 * 24.0)
    assert not len(sim.immune.live()) and sim.counts["killed_by_T"].sum() == 0


def test_immune_or_mmr_genes_alone_do_not_make_a_cell_dysplastic():
    a = genotype.wild_type(4)
    a[0, G["B2M"]] = True
    a[1, G["MLH1"]] = True
    a[2, G["CD274"], 0] = True
    a[3, G["APC"]] = True
    np.testing.assert_array_equal(genotype.dysplastic(a), [False, False, False, True])


def test_crypt_with_only_b2m_loss_recruits_no_immune_cells():
    sim = Simulation(_sim().cfg, seed=0, initial_genotypes={3: ["B2M", "MLH1"]})
    sim.run(3 * 24.0)
    assert not sim.immune.chemokine.any() and not len(sim.immune.live())
    assert sim.counts["killed_by_NK"].sum() == 0


# ---------------------------------------------------------------- initial burden
def test_seeded_genotype_carries_a_matching_mutation_burden():
    """A seeded somatic genotype must be as visible to T cells as an evolved one;
    with burden 0 the engineered tumour would start invisible."""
    genes = ["APC", "KRAS", "TP53", "SMAD4"]
    sim = Simulation(_sim().cfg, seed=0, initial_genotypes={3: genes})
    stem = sim.chains[3][sim.tissue.crypts[3].base_lo]
    assert sim.pop.tmb[stem] == 7 == int(sim.pop.alleles[stem].sum())   # 2+1+2+2 alleles
    assert sim.initial_tmb == 7
    p = ImmuneParams()
    assert kill_rates(T_CELL, sim.pop.alleles[stem:stem + 1], np.array([7]), 0.0, p)[0] > 0


def test_initial_burden_can_be_set_explicitly():
    sim = Simulation(_sim().cfg, seed=0, initial_genotypes={3: ["APC", "KRAS"]}, initial_tmb=0)
    stem = sim.chains[3][sim.tissue.crypts[3].base_lo]
    assert sim.pop.tmb[stem] == 0 and sim.initial_tmb == 0


@pytest.mark.parametrize("scenario", ["fap", "lynch"])
def test_germline_hits_are_self_and_add_no_burden(scenario):
    cfg = _sim().cfg
    cfg.mutation.scenario = scenario
    sim = Simulation(cfg, seed=0)
    idx = sim.pop.live()
    assert sim.pop.alleles[idx].sum() == len(idx)        # one germline allele per cell
    assert not sim.pop.tmb[idx].any()                    # but no neoantigens


def test_lineage_stamps_record_escape_and_invasion_and_are_inherited():
    sim = Simulation(_sim().cfg, seed=0,
                     initial_genotypes={3: ["APC", "KRAS", "TP53", "SMAD4", "B2M"]})
    stem = sim.chains[3][sim.tissue.crypts[3].base_lo]
    assert sim.pop.escape_time[stem] == 0.0 and sim.pop.invasive_time[stem] == 0.0
    sim.run(24.0)
    live = sim.pop.live()
    stamped = live[np.isfinite(sim.pop.escape_time[live])]
    assert len(stamped) > 3                               # inherited by descendants
    assert np.isinf(sim.pop.escape_time[sim.chains[0][0]])  # other crypts unaffected


# ---------------------------------------------------------------- event accounting
def test_tumour_events_are_counted_separately_from_normal_tissue():
    """Seven unaffected crypts supply most of the tissue's births, so tumour turnover
    must come from its own ledger."""
    sim = Simulation(_sim().cfg, seed=0,
                     initial_genotypes={3: ["APC", "KRAS", "TP53", "SMAD4", "MLH1"]})
    sim.run(4 * 24.0)
    tissue, tumour = sim.counts["births"], sim.counts_tumour["births"]
    assert (tumour <= tissue).all()
    assert tumour.sum() < tissue.sum() / 2            # the tumour is a minority of births
    assert tumour[3] > 0 and not tumour[[0, 1, 2, 4, 5, 6, 7]].any()   # only the seeded crypt
    # every immune kill in this layout is a kill of a transformed cell
    for cause in ("killed_by_T", "killed_by_NK"):
        assert sim.counts_tumour[cause].sum() == sim.counts[cause].sum()


def test_normal_shedding_is_not_counted_as_tumour_turnover():
    sim = _sim()
    sim.run(24.0)
    assert sim.counts["shed"].sum() > 0
    assert sim.counts_tumour["shed"].sum() == 0       # wild-type tissue, no tumour events
