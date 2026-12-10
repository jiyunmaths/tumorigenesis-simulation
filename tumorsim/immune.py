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


def neighbour_table(tissue) -> np.ndarray:
    """(sites, offsets) flat indices of each site's neighbours in `tissue.offsets` order,
    −1 where a neighbour leaves the vertical range; periodic axes wrap, as in `wrap`."""
    shape = tissue.shape
    coords = np.indices(shape).reshape(len(shape), -1)
    table = np.empty((coords.shape[1], len(tissue.offsets)), dtype=np.intp)
    for j, o in enumerate(tissue.offsets):
        c = coords + np.array(o)[:, None]
        valid = (c[0] >= 0) & (c[0] < shape[0])
        c[0] = np.clip(c[0], 0, shape[0] - 1)
        for ax in range(1, len(shape)):
            c[ax] %= shape[ax]
        table[:, j] = np.where(valid, np.ravel_multi_index(tuple(c), shape), -1)
    return table


class ImmuneSystem:
    def __init__(self, tissue, p: ImmuneParams, rng: np.random.Generator,
                 cap_scale: float = 1.0):
        self.tissue, self.p, self.rng = tissue, p, rng
        self.max_cells = round(p.max_cells * cap_scale)  # see GeometryParams.cap_reference_sites
        self.grid = np.full(tissue.shape, -1, dtype=np.int64)
        # neighbour lookups by flat index: each move or kill is then a few array
        # operations instead of tuple arithmetic over 8 (2D) or 26 (3D) offsets
        self._nbr = neighbour_table(tissue)
        self._passable = np.isin(tissue.types, (STROMA, VESSEL)).reshape(-1)
        self.chemokine = np.zeros(tissue.shape)
        self.kind: list[int] = []
        self.flat: list[int] = []          # flat grid index of each immune cell
        self.born: list[float] = []
        self.exhaustion: list[float] = []
        self.progress: list[float] = []
        self.alive: list[bool] = []
        self.recruited = 0

    # ---------------------------------------------------------------- state
    @property
    def site(self) -> list[tuple]:
        """Grid coordinates of every immune cell (live or not), derived from `flat`."""
        coords = np.unravel_index(np.asarray(self.flat, dtype=np.intp), self.tissue.shape)
        return list(zip(*(c.tolist() for c in coords)))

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
        if len(idx):
            out[:, :-1] = np.column_stack(np.unravel_index(np.asarray(self.flat)[idx],
                                                           self.tissue.shape))
            out[:, -1] = np.asarray(self.kind)[idx]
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
        room = self.max_cells - len(self.live())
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
        flat = int(np.ravel_multi_index(site, self.tissue.shape))
        for lst, v in ((self.kind, kind), (self.flat, flat), (self.born, t),
                       (self.exhaustion, 0.0), (self.progress, 0.0), (self.alive, True)):
            lst.append(v)
        self.grid[site] = i
        self.recruited += 1
        return i

    def _die(self, i: int) -> None:
        self.alive[i] = False
        self.grid.reshape(-1)[self.flat[i]] = -1

    def _move(self, i: int, sim: "Simulation", dt: float) -> None:
        """Steps up the chemokine gradient through tissue (stroma, vessels, cells)."""
        # flat views (the grids are C-contiguous), so writes to igrid land in self.grid
        igrid, sgrid, chem = self.grid.reshape(-1), sim.grid.reshape(-1), self.chemokine.reshape(-1)
        self.progress[i] += self.p.speed_um_h * dt / self.tissue.dx
        while self.progress[i] >= 1.0:
            self.progress[i] -= 1.0
            here = self.flat[i]
            nb = self._nbr[here]
            nb = nb[nb >= 0]
            # one immune cell per site, and no empty lumen
            nb = nb[(igrid[nb] < 0) & (self._passable[nb] | (sgrid[nb] >= 0))]
            if not len(nb):
                return
            weights = self.p.chemotaxis * (chem[nb] - chem[here])
            w = np.exp(weights - weights.max())
            # rng.choice(len(nb), p=w / w.sum()), written out: the same draw and result,
            # without choice's per-call argument checks
            cdf = (w / w.sum()).cumsum()
            cdf /= cdf[-1]
            to = int(nb[cdf.searchsorted(self.rng.random(), side="right")])
            igrid[here] = -1
            igrid[to] = i
            self.flat[i] = to

    def _kill(self, i: int, sim: "Simulation", dt: float) -> None:
        p, pop, sgrid = self.p, sim.pop, sim.grid.reshape(-1)
        here = self.flat[i]
        nb = self._nbr[here]
        sites = np.concatenate(([here], nb[nb >= 0]))    # own site first, then offset order
        targets = sgrid[sites]
        targets = targets[targets >= 0]
        if not len(targets):
            return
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
