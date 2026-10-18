"""Tumour angiogenesis: VEGF from hypoxic cells, sprouting, tip migration, perfusion.

The original capillaries are fixed tissue sites (`geometry.VESSEL`). New vessels are an
overlay on the grid: a site can hold a new capillary segment *and* a cell, as capillaries
run between cells. Each new segment starts carrying blood `perfusion_delay_h` after it is
laid. From then on it exchanges O2 and glucose like an original capillary.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np

from .config import AngiogenesisParams
from .geometry import STROMA, VESSEL, Tissue

if TYPE_CHECKING:
    from .simulation import Simulation

_OFFSETS = np.array([(dr, dc) for dr in (-1, 0, 1) for dc in (-1, 0, 1) if dr or dc])


@dataclass
class Tip:
    r: int
    c: int
    born: float
    direction: np.ndarray
    trail: set = field(default_factory=set)
    parent: set = field(default_factory=set)   # vessel sites the tip branched from
    progress: float = 0.0


class Vasculature:
    def __init__(self, tissue: Tissue, p: AngiogenesisParams, rng: np.random.Generator):
        self.tissue, self.p, self.rng = tissue, p, rng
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
        if len(self.tips) >= p.max_tips:
            return
        candidates = np.argwhere(self.perfused(t) & (self.vegf >= p.sprout_threshold))
        if not len(candidates):
            return
        fire = self.rng.random(len(candidates)) < -np.expm1(-p.sprout_rate * dt)
        vessels = self.any_vessel()
        for r, c in self.rng.permutation(candidates[fire]):
            if len(self.tips) >= p.max_tips or self._near_tip(r, c):
                continue
            r, c = int(r), int(c)
            self.tips.append(Tip(r, c, t, np.zeros(2), {(r, c)},
                                 parent=self._parent_segment(r, c, vessels)))
            self.n_sprouts += 1

    def _parent_segment(self, r0: int, c0: int, vessels: np.ndarray, radius: int = 2) -> set:
        """Vessel sites near a sprout's origin: the segment it branches from, which must not
        count as an anastomosis partner."""
        ny, nx = self.tissue.shape
        return {(r, c % nx) for r in range(max(r0 - radius, 0), min(r0 + radius + 1, ny))
                for c in range(c0 - radius, c0 + radius + 1) if vessels[r, c % nx]}

    def _near_tip(self, r: int, c: int) -> bool:
        nx = self.tissue.nx
        for tip in self.tips:
            dc = abs(tip.c - c)
            if max(abs(tip.r - r), min(dc, nx - dc)) < self.p.min_tip_spacing:
                return True
        return False

    def _migrate(self, sim: "Simulation", dt: float) -> None:
        p, survivors = self.p, []
        step = p.tip_speed_um_h * dt / self.tissue.dx
        for tip in self.tips:
            tip.progress += step
            alive = sim.t - tip.born <= p.max_tip_age_h
            while alive and tip.progress >= 1.0:
                tip.progress -= 1.0
                alive = self._move(tip, sim)
            if alive and self.vegf[tip.r, tip.c] >= p.tip_stop_vegf:
                survivors.append(tip)
        self.tips = survivors

    def _move(self, tip: Tip, sim: "Simulation") -> bool:
        """One step up the VEGF gradient. Returns False once the tip retires."""
        ny, nx = self.tissue.shape
        types, vessels = self.tissue.types, self.any_vessel()
        options, weights = [], []
        for dr, dc in _OFFSETS:
            r, c = tip.r + dr, (tip.c + dc) % nx
            if not 0 <= r < ny or (r, c) in tip.trail or (r, c) in tip.parent:
                continue
            if vessels[r, c]:                       # anastomosis: join another vessel
                self.n_anastomoses += 1
                return False
            # sprouts need tissue to grow along: stroma or sites holding cells
            if types[r, c] != STROMA and sim.grid[r, c] < 0:
                continue
            d = np.array([dr, dc], dtype=float) / np.hypot(dr, dc)
            bias = self.p.chemotaxis * (self.vegf[r, c] - self.vegf[tip.r, tip.c])
            bias += self.p.persistence * float(d @ tip.direction)
            options.append((r, c, d))
            weights.append(bias)
        if not options:
            return False
        w = np.exp(np.array(weights) - max(weights))
        r, c, d = options[self.rng.choice(len(options), p=w / w.sum())]
        tip.r, tip.c, tip.direction = r, c, d
        tip.trail.add((r, c))
        self.laid_at[r, c] = sim.t
        return True
