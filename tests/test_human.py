"""Human calibration mechanisms: asymmetric niche divisions, the niche EGFR brake, and the
human 2D configuration (docs/human_calibration.md)."""
import numpy as np
import pytest

from tumorsim import intracellular as ic
from tumorsim.config import Config
from tumorsim.simulation import Simulation


def _human(**geo):
    cfg = Config.from_yaml("configs/human_2d.yaml")
    cfg.mutation.mu = 0.0
    cfg.geometry.n_crypts = 2
    for k, v in geo.items():
        setattr(cfg.geometry, k, v)
    return cfg


def test_human_section_has_seven_stem_cells_and_82_cell_crypts():
    sim = Simulation(_human(), seed=0)
    crypt = sim.tissue.crypts[0]
    assert len(crypt.base_slots) == 7
    column = crypt.slots[: crypt.base_lo + 1]                    # surface to base, one wall
    assert (column[:, 0] > sim.tissue.surface_row).sum() == 81  # 80 rows + the base row
    assert sim.tissue.dx == 5.0


def test_no_niche_replacement_keeps_stem_cells_in_place():
    """With niche_replacement = 0 a full niche sends every daughter out, so niche cells
    change only when one is lost and a neighbour's daughter fills the space; the niche
    never stays empty."""
    sim = Simulation(_human(niche_replacement=0.0), seed=1)
    niche = {k: c.base_slots for k, c in enumerate(sim.tissue.crypts)}
    before = {k: sim.pop.uid[sim.chains[k][s]].copy() for k, s in niche.items()}
    deaths0 = sum(sim.counts[c].sum() for c in ("apoptosis", "anoikis", "necrosis"))
    sim.run(72)
    births_in_niche = 0
    for k, s in niche.items():
        now = sim.chains[k][s]
        assert (now >= 0).all()
        births_in_niche += int((sim.pop.uid[now] != before[k]).sum())
    deaths = sum(sim.counts[c].sum() for c in ("apoptosis", "anoikis", "necrosis")) - deaths0
    assert births_in_niche <= deaths                     # replaced only where a cell died
    assert sim.counts["births"].sum() > 0


def test_niche_brake_slows_stem_cells_and_mutants_escape_it():
    cfg = _human()
    sim = Simulation(cfg, seed=0)
    crypt = sim.tissue.crypts[0]
    slots = [crypt.base_lo + 1, crypt.base_lo - 12]               # base, transit zone
    at = tuple(crypt.slots[slots].T)
    m = sim.micro
    n = len(slots)
    inp = ic.Inputs(wnt=m.wnt[at], egf=m.egf[at], bmp=m.bmp[at], o2=m.o2[at],
                    glucose=m.glucose[at], contact=np.zeros(n), damage=np.zeros(n),
                    niche=m.niche[at])

    def g1(apc=1.0, kras=0.0):
        mod = ic.Modifiers.wild_type(n)
        mod.apc[:], mod.kras_active[:] = apc, kras
        p = cfg.intracellular
        x = ic.integrate(ic.quiescent_state(n), inp, mod, p, 40.0)
        ic.reset_after_mitosis(x)
        t = np.full(n, np.inf)
        for k in range(300):
            x = ic.integrate(x, inp, mod, p, 0.5)
            t[(x[:, ic.E2F] > cfg.cell_cycle.e2f_commit) & np.isinf(t)] = (k + 1) * 0.5
        return t

    wt, apc, kras = g1(), g1(apc=0.0), g1(kras=1.0)
    assert wt[0] > 2 * wt[1]                           # slow stem cells, fast transit cells
    assert apc[0] < wt[0] / 2 and kras[0] < wt[0] / 2  # both mutants escape the brake


def test_matrix_free_2d_solver_matches_scipy():
    from tumorsim.microenvironment import Microenvironment
    cfg = _human()
    sim = Simulation(cfg, seed=0)
    ref_p = Config.from_yaml("configs/human_2d.yaml").fields
    ref_p.solver = "auto"
    ref = Microenvironment(sim.tissue, ref_p)
    occ = sim.grid >= 0
    ref.update(occ)
    sim.micro.update(occ)
    for f in ("o2", "glucose", "wnt", "egf", "niche"):
        a, b = getattr(ref, f), getattr(sim.micro, f)
        assert np.abs(a - b).max() <= 1e-8 * np.abs(a).max()
