"""3D tissue: crypt-tube geometry, the epithelial sheet and its division rule."""
import numpy as np
import pytest

from tumorsim.config import Config
from tumorsim.geometry import EPITHELIUM, LUMEN, Sheet, Tissue3D, make_tissue
from tumorsim.simulation import Simulation


def _cfg(**geo):
    cfg = Config()
    cfg.geometry.dim = 3
    cfg.mutation.mu = 0.0
    for k, v in geo.items():
        setattr(cfg.geometry, k, v)
    return cfg


@pytest.fixture(scope="module")
def tissue():
    return make_tissue(_cfg().geometry)


def test_patch_has_one_tube_per_block(tissue):
    assert isinstance(tissue, Tissue3D) and tissue.shape == (81, 36, 36)
    assert len(tissue.crypts) == 9 and all(isinstance(c, Sheet) for c in tissue.crypts)
    sizes = {len(c) for c in tissue.crypts}
    assert sizes == {624}                                  # identical crypts


def test_sheet_structure(tissue):
    c, rb, rs = tissue.crypts[4], tissue.base_row, tissue.surface_row
    per_level = lambda r: int((c.slots[:, 0] == r).sum())         # noqa: E731
    assert len(c.base_slots) == 9                          # base cap = the stem-cell niche
    assert per_level(rb) == 21 and per_level(rb - 20) == 12 and per_level(rs) == 135
    cy, cx = c.centre
    assert tissue.types[rb - 5, cy, cx] == LUMEN           # open lumen up the tube
    assert tissue.types[rs, cy, cx] == LUMEN               # open mouth
    assert tissue.types[rb, cy, cx] == EPITHELIUM          # closed base


def test_heights_rise_up_the_wall_and_neighbours_are_symmetric(tissue):
    c = tissue.crypts[0]
    for j in range(len(c)):
        for nb in c.neighbours[j]:
            assert j in c.neighbours[nb]
            assert abs(int(c.height[nb]) - int(c.height[j])) <= 2
    wall = (c.slots[:, 0] > tissue.surface_row) & (c.slots[:, 0] < tissue.base_row)
    lv = tissue.base_row - c.slots[wall, 0]
    assert np.array_equal(c.height[wall], lv + 1)


def test_extrusion_ridge_is_the_block_boundary_on_the_surface(tissue):
    c = tissue.crypts[4]
    ridge = c.slots[c.extrusion]
    assert len(ridge) > 0 and (ridge[:, 0] == tissue.surface_row).all()
    P = tissue.p.crypt_pitch
    on_edge = np.isin(ridge[:, 1] % P, (0, P - 1)) | np.isin(ridge[:, 2] % P, (0, P - 1))
    assert on_edge.all()
    assert not c.extrusion[c.base_slots].any()              # never shed from the niche


def _consistent(sim):
    for k, occ in enumerate(sim.chains):
        for s, i in enumerate(occ):
            if i >= 0:
                assert sim.pop.alive[i] and sim.pop.crypt[i] == k and sim.pop.slot[i] == s
                assert sim.grid[sim.pop.site(i)] == i
                assert sim.pop.site(i) == tuple(int(v) for v in sim.tissue.crypts[k].slots[s])
    assert (sim.grid >= 0).sum() == len(sim.pop.live())


def test_sheet_division_pushes_up_and_conserves_cells():
    sim = Simulation(_cfg(), seed=0)
    k, sheet = 4, sim.tissue.crypts[4]
    stem = sim.chains[k][sheet.base_slots[0]]
    before = len(sim.pop.live())
    shed_before = sim.counts["shed"].sum()
    sim._divide_on_sheet(stem)
    shed = sim.counts["shed"].sum() - shed_before
    assert len(sim.pop.live()) == before + 1 - shed
    assert shed == 1                                        # a full sheet must shed one cell
    _consistent(sim)


def test_three_d_tissue_runs_and_stays_consistent():
    sim = Simulation(_cfg(), seed=2)
    n0 = len(sim.pop.live())
    sim.run(30.0)                  # first divisions need G1 + S/G2/M ≈ 17 h from quiescence
    _consistent(sim)
    assert abs(len(sim.pop.live()) - n0) < 0.02 * n0
    assert sim.counts["births"].sum() > 0 and sim.counts["necrosis"].sum() == 0


def test_crypt_conversion_endpoints_use_one_criterion_in_both_geometries():
    """"APC-null crypt" means the whole epithelium in 2D and 3D; "base and walls" excludes
    the surface in both. One old surface cell holds back only the first."""
    for cfg, k in ((Config(), 3), (_cfg(), 4)):
        cfg.mutation.mu = 0.0
        sim = Simulation(cfg, seed=0, initial_genotypes={k: ["APC"]})
        crypt, occ = sim.tissue.crypts[k], sim.chains[k]
        surface = np.flatnonzero((crypt.slots[:, 0] <= sim.tissue.surface_row) & (occ >= 0))
        apc_null = sim.pop.alleles[occ[crypt.base_slots[0]]].copy()
        wild = sim.pop.alleles[sim.chains[0][0]].copy()
        for s in np.flatnonzero(occ >= 0):                  # convert the whole epithelium ...
            sim.pop.alleles[occ[s]] = apc_null
        sim.pop.alleles[occ[surface[0]]] = wild             # ... but one surface cell
        sim.milestones.pop("APC-null crypt", None)
        sim.recorder.endpoints.clear()
        sim.recorder.update_milestones()
        assert "APC-null crypt base and walls" in sim.recorder.endpoints
        assert "APC-null crypt" not in sim.milestones
        sim.pop.alleles[occ[surface[0]]] = apc_null
        sim.recorder.update_milestones()
        assert "APC-null crypt" in sim.milestones


def test_absolute_caps_scale_with_domain_size():
    """Immune and sprout caps were set on the 2D section; the 3D patch scales them by its
    number of sites, and cap_reference_sites = 0 keeps them fixed."""
    two = Simulation(Config(), seed=0)
    assert (two.cap_scale, two.immune.max_cells, two.vasc.max_tips) == (1.0, 400, 40)
    three = Simulation(_cfg(), seed=0)
    assert three.cap_scale == pytest.approx(81 * 36 * 36 / 7776)
    assert (three.immune.max_cells, three.vasc.max_tips) == (5400, 540)
    fixed = _cfg(cap_reference_sites=0)
    assert Simulation(fixed, seed=0).immune.max_cells == 400


def test_immune_neighbour_table_matches_wrap(tissue):
    from tumorsim.immune import neighbour_table
    table = neighbour_table(tissue)
    rng = np.random.default_rng(0)
    for flat in rng.integers(0, table.shape[0], 200).tolist() + [0, table.shape[0] - 1]:
        site = np.unravel_index(flat, tissue.shape)
        for j, o in enumerate(tissue.offsets):
            nb = tissue.wrap(tuple(int(a) + b for a, b in zip(site, o)))
            want = -1 if nb is None else np.ravel_multi_index(nb, tissue.shape)
            assert table[flat, j] == want
