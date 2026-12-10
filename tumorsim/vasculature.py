"""Tumour angiogenesis: VEGF from hypoxic cells, sprouting, tip migration, perfusion.

The original capillaries are fixed tissue sites (`geometry.VESSEL`). New vessels are an
overlay on the grid: a site can hold a new capillary segment *and* a cell, as capillaries
run between cells. Each new segment starts carrying blood `perfusion_delay_h` after it is
laid. From then on it exchanges O2 and glucose like an original capillary.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from .config import AngiogenesisParams
from .geometry import STROMA, VESSEL

if TYPE_CHECKING:
    from .simulation import Simulation

def _unit(o: tuple) -> np.ndarray:
    """Unit vector of a neighbour offset. 2D keeps np.hypot so its arithmetic is unchanged."""
    v = np.array(o, dtype=float)
    return v / (np.hypot(o[0], o[1]) if len(o) == 2 else np.sqrt(v @ v))


@dataclass
class Tip:
    site: tuple
    born: float
    direction: np.ndarray
    trail: set = field(default_factory=set)
    parent: set = field(default_factory=set)   # vessel sites the tip branched from
    progress: float = 0.0


class Vasculature:
    def __init__(self, tissue, p: AngiogenesisParams, rng: np.random.Generator,
                 cap_scale: float = 1.0):
        self.tissue, self.p, self.rng = tissue, p, rng
        self.max_tips = round(p.max_tips * cap_scale)    # see GeometryParams.cap_reference_sites
        self.original = tissue.types == VESSEL
        self.laid_at = np.full(tissue.shape, np.nan)      # time each new segment was laid
        self.vegf = np.zeros(tissue.shape)
        self.tips: list[Tip] = []
        self.n_sprouts = 0
        self.n_anastomoses = 0

    # ---------------------------------------------------------------- state
    def new_vessels(self) -> np.ndarray:
        return ~np.isnan(self.laid_at)

    def perfused(self, t: float) -> np.ndarray:
        with np.errstate(invalid="ignore"):
            mature = self.laid_at <= t - self.p.perfusion_delay_h + 1e-9
        return self.original | mature

    def any_vessel(self) -> np.ndarray:
        return self.original | self.new_vessels()

    # ---------------------------------------------------------------- update
    def update(self, sim: "Simulation", dt: float) -> None:
        """Advance angiogenesis by dt hours and hand the perfused network to the fields."""
        if not self.p.enabled:
            return
        occupied = sim.grid >= 0
        self.vegf = sim.micro.vegf(occupied, self.p.o2_vegf, self.p.vegf_length_um,
                                   previous=self.vegf if self.vegf.any() else None)
        self._sprout(sim.t, dt)
        self._migrate(sim, dt)
        sim.micro.set_perfused(self.perfused(sim.t))

    def _sprout(self, t: float, dt: float) -> None:
        p = self.p
        if len(self.tips) >= self.max_tips:
            return
        candidates = np.argwhere(self.perfused(t) & (self.vegf >= p.sprout_threshold))
        if not len(candidates):
            return
        fire = self.rng.random(len(candidates)) < -np.expm1(-p.sprout_rate * dt)
        vessels = self.any_vessel()
        for row in self.rng.permutation(candidates[fire]):
            site = tuple(int(v) for v in row)
            if len(self.tips) >= self.max_tips or self._near_tip(site):
                continue
            self.tips.append(Tip(site, t, np.zeros(self.tissue.ndim), {site},
                                 parent=self._parent_segment(site, vessels)))
            self.n_sprouts += 1

    def _parent_segment(self, origin: tuple, vessels: np.ndarray, radius: int = 2) -> set:
        """Vessel sites near a sprout's origin: the segment it branches from, which must not
        count as an anastomosis partner."""
        span = range(-radius, radius + 1)
        out = set()
        for o in itertools.product(span, repeat=self.tissue.ndim):
            site = self.tissue.wrap(tuple(a + b for a, b in zip(origin, o)))
            if site is not None and vessels[site]:
                out.add(site)
        return out

    def _near_tip(self, site: tuple) -> bool:
        return any(self.tissue.chebyshev(tip.site, site) < self.p.min_tip_spacing
                   for tip in self.tips)

    def _migrate(self, sim: "Simulation", dt: float) -> None:
        p, survivors = self.p, []
        step = p.tip_speed_um_h * dt / self.tissue.dx
        for tip in self.tips:
            tip.progress += step
            alive = sim.t - tip.born <= p.max_tip_age_h
            while alive and tip.progress >= 1.0:
                tip.progress -= 1.0
                alive = self._move(tip, sim)
            if alive and self.vegf[tip.site] >= p.tip_stop_vegf:
                survivors.append(tip)
        self.tips = survivors

    def _move(self, tip: Tip, sim: "Simulation") -> bool:
        """One step up the VEGF gradient. Returns False once the tip retires."""
        types, vessels = self.tissue.types, self.any_vessel()
        options, weights = [], []
        for o in self.tissue.offsets:
            nb = self.tissue.wrap(tuple(a + b for a, b in zip(tip.site, o)))
            if nb is None or nb in tip.trail or nb in tip.parent:
                continue
            if vessels[nb]:                         # anastomosis: join another vessel
                self.n_anastomoses += 1
                return False
            # sprouts need tissue to grow along: stroma or sites holding cells
            if types[nb] != STROMA and sim.grid[nb] < 0:
                continue
            d = _unit(o)
            bias = self.p.chemotaxis * (self.vegf[nb] - self.vegf[tip.site])
            bias += self.p.persistence * float(d @ tip.direction)
            options.append((nb, d))
            weights.append(bias)
        if not options:
            return False
        w = np.exp(np.array(weights) - max(weights))
        nb, d = options[self.rng.choice(len(options), p=w / w.sum())]
        tip.site, tip.direction = nb, d
        tip.trail.add(nb)
        self.laid_at[nb] = sim.t
        return True
