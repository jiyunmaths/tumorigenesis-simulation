"""Immune surveillance: chemokine, CD8 T and NK cell agents, neoantigen-dependent killing.

Immune cells live on their own layer of the grid (at most one per site), so they can
infiltrate between epithelial and tumour cells. They enter from perfused vessels where the
chemokine is high, move up its gradient through tissue, and kill:

- CD8 T cells: rate ∝ immunogenicity (mutation burden) × MHC-I × (1 − PD-L1 block) ×
  (1 − exhaustion). Each kill, and contact with PD-L1+ cells, adds exhaustion.
- NK cells: rate ∝ stress (an oncogenic driver hit) × (1 − MHC-I): "missing self".

B2M loss (no MHC-I) hides a cell from T cells but exposes it to NK cells; a CD274 (PD-L1)
gain blunts T cells. Which escape route wins is left to selection.
"""
from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from . import genotype
from .config import ImmuneParams
from .geometry import STROMA, VESSEL

if TYPE_CHECKING:
    from .simulation import Simulation

T_CELL, NK_CELL = 0, 1


def kill_rates(kind: int, alleles: np.ndarray, tmb: np.ndarray, exhaustion: float,
               p: ImmuneParams) -> np.ndarray:
    """Per-hour kill rate of one immune cell against each candidate target."""
    mhc = genotype.mhc_class_i(alleles)
    if kind == T_CELL:
        vigour = max(0.0, 1.0 - exhaustion)
        imm = genotype.immunogenicity(tmb, p.neoantigen_half)
        return p.kill_rate_t * imm * mhc * (1.0 - p.pdl1_block * genotype.pd_l1(alleles)) * vigour
    stressed = genotype.dysplastic(alleles)          # stress ligands come with transformation
    return p.kill_rate_nk * stressed * (1.0 - mhc)


class ImmuneSystem:
    def __init__(self, tissue, p: ImmuneParams, rng: np.random.Generator):
        self.tissue, self.p, self.rng = tissue, p, rng
        self.grid = np.full(tissue.shape, -1, dtype=np.int64)
        self.chemokine = np.zeros(tissue.shape)
        self.kind: list[int] = []
        self.site: list[tuple] = []
        self.born: list[float] = []
        self.exhaustion: list[float] = []
        self.progress: list[float] = []
        self.alive: list[bool] = []
        self.recruited = 0

    # ---------------------------------------------------------------- state
    @property
    def row(self) -> list[int]:
        return [s[0] for s in self.site]

    @property
    def col(self) -> list[int]:
        return [s[-1] for s in self.site]

    def positions(self) -> np.ndarray:
        """(n, ndim + 1) array of site coordinates and kind for live immune cells."""
        idx = self.live()
        out = np.zeros((len(idx), self.tissue.ndim + 1), dtype=np.int64)
        for row, i in enumerate(idx):
            out[row, :-1] = self.site[i]
            out[row, -1] = self.kind[i]
        return out

    def live(self) -> np.ndarray:
        return np.flatnonzero(np.asarray(self.alive, dtype=bool))

    def counts(self) -> dict[str, int]:
        idx = self.live()
        kind = np.asarray(self.kind)[idx] if len(idx) else np.zeros(0, int)
        exhausted = np.asarray(self.exhaustion)[idx] >= 1.0 if len(idx) else np.zeros(0, bool)
        return dict(t_cells=int((kind == T_CELL).sum()), nk_cells=int((kind == NK_CELL).sum()),
                    t_exhausted=int((exhausted & (kind == T_CELL)).sum()))

    # ---------------------------------------------------------------- fields
    def update_fields(self, sim: "Simulation") -> None:
        """Chemokine from dysplastic cells, stronger for immunogenic ones."""
        if not self.p.enabled:
            return
        pop = sim.pop
        idx = pop.live()
        stressed = genotype.dysplastic(pop.alleles[idx])
        strength = np.zeros(self.tissue.shape)
        if stressed.any():
            cells = idx[stressed]
            imm = genotype.immunogenicity(pop.tmb[cells], self.p.neoantigen_half)
            strength[pop.coords(cells)] = self.p.chemokine_base + imm
        self.chemokine = sim.micro.secreted(strength, self.p.chemokine_length_um,
                                            previous=self.chemokine if self.chemokine.any() else None)

    # ---------------------------------------------------------------- dynamics
    def step(self, sim: "Simulation", dt: float) -> None:
        if not self.p.enabled:
            return
        self._recruit(sim, dt)
        for i in self.live():
            if self.rng.random() < -np.expm1(-dt / self.p.lifespan_h):
                self._die(i)
                continue
            self._move(i, sim, dt)
            self._kill(i, sim, dt)

    def _recruit(self, sim: "Simulation", dt: float) -> None:
        p = self.p
        room = p.max_cells - len(self.live())
        if room <= 0 or self.chemokine.max() < p.recruit_threshold:
            return
        sites = np.argwhere(sim.vasc.perfused(sim.t) & (self.chemokine >= p.recruit_threshold)
                            & (self.grid < 0))
        if not len(sites):
            return
        chem = self.chemokine[tuple(sites.T)]
        enter = self.rng.random(len(sites)) < -np.expm1(-p.recruit_rate * chem * dt)
        for row in sites[enter][:room]:
            kind = T_CELL if self.rng.random() < p.t_cell_fraction else NK_CELL
            self._add(kind, tuple(int(v) for v in row), sim.t)

    def _add(self, kind: int, site: tuple, t: float) -> int:
        i = len(self.kind)
        for lst, v in ((self.kind, kind), (self.site, site), (self.born, t),
                       (self.exhaustion, 0.0), (self.progress, 0.0), (self.alive, True)):
            lst.append(v)
        self.grid[site] = i
        self.recruited += 1
        return i

    def _die(self, i: int) -> None:
        self.alive[i] = False
        self.grid[self.site[i]] = -1

    def _move(self, i: int, sim: "Simulation", dt: float) -> None:
        """Steps up the chemokine gradient through tissue (stroma, vessels, cells)."""
        tissue, types = self.tissue, self.tissue.types
        self.progress[i] += self.p.speed_um_h * dt / tissue.dx
        while self.progress[i] >= 1.0:
            self.progress[i] -= 1.0
            here = self.site[i]
            options, weights = [], []
            for o in tissue.offsets:
                nb = tissue.wrap(tuple(a + b for a, b in zip(here, o)))
                if nb is None or self.grid[nb] >= 0:
                    continue
                if types[nb] not in (STROMA, VESSEL) and sim.grid[nb] < 0:
                    continue                          # no empty lumen
                options.append(nb)
                weights.append(self.p.chemotaxis * (self.chemokine[nb] - self.chemokine[here]))
            if not options:
                return
            w = np.exp(np.array(weights) - max(weights))
            nb = options[self.rng.choice(len(options), p=w / w.sum())]
            self.grid[here] = -1
            self.grid[nb] = i
            self.site[i] = nb

    def _kill(self, i: int, sim: "Simulation", dt: float) -> None:
        p, pop = self.p, sim.pop
        tissue, here = self.tissue, self.site[i]
        targets = []
        for o in [(0,) * tissue.ndim] + tissue.offsets:
            nb = tissue.wrap(tuple(a + b for a, b in zip(here, o)))
            if nb is not None and sim.grid[nb] >= 0:
                targets.append(sim.grid[nb])
        if not targets:
            return
        targets = np.array(targets)
        alleles = pop.alleles[targets]
        if self.kind[i] == T_CELL and genotype.pd_l1(alleles).any():
            self.exhaustion[i] += p.exhaustion_pdl1_rate * dt
        rates = kill_rates(self.kind[i], alleles, pop.tmb[targets], self.exhaustion[i], p)
        best = int(np.argmax(rates))
        if rates[best] > 0 and self.rng.random() < -np.expm1(-rates[best] * dt):
            sim._remove(int(targets[best]), "killed_by_T" if self.kind[i] == T_CELL
                        else "killed_by_NK")
            if self.kind[i] == T_CELL:
                self.exhaustion[i] += p.exhaustion_per_kill
