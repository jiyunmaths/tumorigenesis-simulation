import numpy as np

from tumorsim import genotype
from tumorsim import intracellular as ic
from tumorsim.config import Config
from tumorsim.geometry import LUMEN, STROMA, VESSEL
from tumorsim.simulation import Simulation

G = genotype.GENE_INDEX


def _sim(**angio):
    cfg = Config()
    cfg.mutation.mu = 0.0
    for k, v in angio.items():
        setattr(cfg.angiogenesis, k, v)
    return Simulation(cfg, seed=0)


def _add_free(sim, r, c, genes=("KRAS", "TP53")):
    alleles = genotype.wild_type(1)[0]
    for g in genes:
        alleles[G[g]] = True
    i = sim.pop.add(r, c, 0, -1, ic.quiescent_state(1)[0], alleles, sim.t)
    sim.grid[r, c] = i
    return i


def _hypoxic_mass(sim, rows=12, cols=range(25, 70)):
    """A block of off-layer cells in the lumen just above the surface (O2 falls with height)."""
    ys = sim.tissue.surface_row
    for r in range(ys - rows, ys):
        for c in cols:
            if sim.tissue.types[r, c] == LUMEN and sim.grid[r, c] < 0:
                _add_free(sim, r, c)
    sim.micro.update(sim.grid >= 0)


def _advance_vessels(sim, hours, dt=0.5):
    for _ in range(int(hours / dt)):
        sim.t += dt
        sim.vasc.update(sim, dt)
        sim.micro.update(sim.grid >= 0)


def test_normal_tissue_makes_no_vegf_and_no_sprouts():
    sim = _sim()
    sim.run(48.0)
    assert not sim.vasc.vegf.any()
    assert not sim.vasc.new_vessels().any() and not sim.vasc.tips


def test_hypoxic_mass_triggers_sprouts_that_grow_through_tissue_only():
    sim = _sim()
    _hypoxic_mass(sim)
    _advance_vessels(sim, 48.0)
    vasc = sim.vasc
    assert vasc.vegf.max() > sim.cfg.angiogenesis.sprout_threshold
    assert vasc.n_sprouts > 0 and vasc.new_vessels().sum() > 3
    r, c = np.nonzero(vasc.new_vessels())
    on_tissue = (sim.tissue.types[r, c] == STROMA) | (sim.grid[r, c] >= 0)
    assert on_tissue.all()                                   # never in empty lumen
    assert (sim.tissue.types[r, c] != VESSEL).all()


def test_new_tips_respect_lateral_inhibition():
    sim = _sim(sprout_rate=50.0)                            # every eligible site fires
    _hypoxic_mass(sim)
    p = sim.cfg.angiogenesis
    sim.vasc.vegf = sim.micro.vegf(sim.grid >= 0, p.o2_vegf, p.vegf_length_um)
    sim.vasc._sprout(sim.t, 0.5)
    tips = sim.vasc.tips
    assert len(tips) > 1
    nx, spacing = sim.tissue.nx, sim.cfg.angiogenesis.min_tip_spacing
    for a in range(len(tips)):
        for b in range(a + 1, len(tips)):
            dc = abs(tips[a].c - tips[b].c)
            assert max(abs(tips[a].r - tips[b].r), min(dc, nx - dc)) >= spacing


def test_segments_carry_blood_only_after_maturation_and_raise_oxygen():
    sim = _sim(perfusion_delay_h=12.0)
    _hypoxic_mass(sim)
    ys = sim.tissue.surface_row
    mass = np.zeros(sim.tissue.shape, bool)
    mass[ys - 12: ys, 25:70] = sim.grid[ys - 12: ys, 25:70] >= 0
    o2_before = sim.micro.o2[mass].mean()
    sim.vasc.laid_at[ys - 6, 35:60] = sim.t                  # a segment through the mass
    assert not sim.vasc.perfused(sim.t + 11.9)[ys - 6, 35:60].any()
    assert sim.vasc.perfused(sim.t + 12.0)[ys - 6, 35:60].all()
    sim.t += 12.0
    sim.micro.set_perfused(sim.vasc.perfused(sim.t))
    sim.micro.update(sim.grid >= 0)
    assert sim.micro.o2[mass].mean() > o2_before + 5.0


def test_angiogenesis_can_be_switched_off():
    sim = _sim(enabled=False)
    _hypoxic_mass(sim)
    _advance_vessels(sim, 24.0)
    assert not sim.vasc.vegf.any() and not sim.vasc.new_vessels().any()


def test_crowding_counts_only_space_a_cell_could_enter():
    sim = _sim()
    crypt = sim.tissue.crypts[0]
    r = sim.tissue.surface_row + 20
    c = crypt.slots[crypt.base_lo - 1, 1] + 1              # crypt lumen, next to the left wall
    assert sim.tissue.types[r, c - 1] != LUMEN and sim.tissue.types[r, c] == LUMEN
    edge = _add_free(sim, r, c)
    assert sim.inputs(np.array([edge])).contact[0] == 0.0  # the wall is not crowding
    for rr in (r - 1, r + 1):
        _add_free(sim, rr, c)
    assert sim.inputs(np.array([edge])).contact[0] == 2 / 5  # 5 enterable neighbours
    for rr in (r - 1, r, r + 1):
        _add_free(sim, rr, c + 1)
    assert sim.inputs(np.array([edge])).contact[0] == 1.0


def test_sprouts_can_branch_from_a_mature_new_segment():
    sim = _sim(sprout_rate=50.0)
    v = sim.vasc
    r0 = sim.tissue.base_row + 6                            # deep stroma
    v.laid_at[r0, 2:11] = -100.0                            # mature horizontal new vessel
    v.original[:] = False                                   # isolate it from capillaries
    v.vegf = np.zeros(sim.tissue.shape)
    v.vegf[:r0, :12] = np.linspace(0.3, 0.05, r0)[:, None]  # VEGF rises upward
    v.vegf[r0, 2:11] = 0.06
    v._sprout(sim.t, 0.5)
    assert v.tips
    for _ in range(3):
        for tip in list(v.tips):
            assert v._move(tip, sim)                        # leaves its parent, not retired
    assert v.n_anastomoses == 0
    laid = np.argwhere(~np.isnan(v.laid_at) & (v.laid_at >= 0))
    assert (laid[:, 0] <= r0).all()                         # never down the gradient
    assert (laid[:, 0] < r0).sum() >= 3                     # mostly up toward the VEGF source


def test_tip_still_joins_a_different_vessel():
    sim = _sim()
    v = sim.vasc
    r0 = sim.tissue.base_row + 6
    v.original[:] = False
    v.laid_at[r0, 2:5] = -100.0                             # parent segment
    v.laid_at[r0 - 4, 2:12] = -100.0                        # another vessel above
    from tumorsim.vasculature import Tip
    tip = Tip(r0 - 3, 3, 0.0, np.zeros(2), {(r0 - 3, 3)},
              parent=v._parent_segment(r0, 3, v.any_vessel()))
    assert not v._move(tip, sim) and v.n_anastomoses == 1
