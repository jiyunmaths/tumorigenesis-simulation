"""2D longitudinal section through a row of colonic crypts.

Rows run from the gut lumen (row 0) down to the submucosa; columns are periodic.
Every crypt owns an ordered chain of epithelial slots (the conveyor belt) running
from the left surface extrusion point, down the left wall, across the base and up to
the right extrusion point.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .config import GeometryParams

LUMEN, EPITHELIUM, STROMA, VESSEL = 0, 1, 2, 3


@dataclass
class Crypt:
    index: int
    slots: np.ndarray       # (L, 2) row, col of each chain slot
    base_lo: int            # first/last slot index on the crypt base
    base_hi: int
    height: np.ndarray      # (L,) path distance from the base in sites

    def __len__(self) -> int:
        return len(self.slots)

    def push_direction(self, slot: int, rng: np.random.Generator) -> int:
        """Direction in which a division at `slot` displaces its neighbours."""
        if slot < self.base_lo:
            return -1
        if slot > self.base_hi:
            return 1
        return -1 if rng.random() < 0.5 else 1


class Tissue:
    def __init__(self, p: GeometryParams):
        if p.crypt_pitch % 2 or p.crypt_pitch < 2 * p.lumen_half_width + 5:
            raise ValueError("crypt_pitch must be even and leave stroma between crypts")
        self.p = p
        self.dx = p.dx_um
        self.surface_row = p.gut_lumen_rows
        self.base_row = self.surface_row + p.crypt_depth
        self.ny = self.base_row + 1 + p.submucosa_rows
        self.nx = p.n_crypts * p.crypt_pitch
        self.shape = (self.ny, self.nx)

        self.types = np.full(self.shape, STROMA, dtype=np.int8)
        self.types[: self.surface_row, :] = LUMEN
        self.crypts = [self._build_crypt(k) for k in range(p.n_crypts)]
        self._place_vessels()
        self.wnt_source = self._wnt_sources()
        self.bmp_source = self._bmp_sources()
        self.egf_source = self.types == STROMA

    def _build_crypt(self, k: int) -> Crypt:
        p, ys, yb = self.p, self.surface_row, self.base_row
        left_edge = k * p.crypt_pitch
        cx = left_edge + p.crypt_pitch // 2
        lw, rw = cx - p.lumen_half_width - 1, cx + p.lumen_half_width + 1

        self.types[ys:yb, lw + 1 : rw] = LUMEN
        path = [(ys, c) for c in range(left_edge, lw)]
        path += [(r, lw) for r in range(ys, yb + 1)]
        base_lo = len(path)
        path += [(yb, c) for c in range(lw + 1, rw)]
        base_hi = len(path) - 1
        path += [(r, rw) for r in range(yb, ys - 1, -1)]
        path += [(ys, c) for c in range(rw + 1, left_edge + p.crypt_pitch)]
        slots = np.array(path, dtype=np.int32)
        self.types[slots[:, 0], slots[:, 1]] = EPITHELIUM

        idx = np.arange(len(slots))
        height = np.maximum(np.maximum(base_lo - idx, idx - base_hi), 0)
        return Crypt(k, slots, base_lo, base_hi, height)

    def _place_vessels(self) -> None:
        p = self.p
        for k in range(p.n_crypts):
            mid = k * p.crypt_pitch                      # intercrypt midline
            cx = mid + p.crypt_pitch // 2
            for r in range(self.surface_row + 2, self.base_row + 1, p.vessel_spacing):
                self.types[r, mid] = VESSEL
            r_below = min(self.base_row + 3, self.ny - 1)
            self.types[r_below, cx] = VESSEL

    def _wnt_sources(self) -> np.ndarray:
        rad = self.p.wnt_source_radius
        near_base = np.zeros(self.shape, dtype=bool)
        for crypt in self.crypts:
            for r, c in crypt.slots[crypt.base_lo - 1 : crypt.base_hi + 2]:
                rows = slice(max(r - rad, 0), min(r + rad + 1, self.ny))
                cols = np.arange(c - rad, c + rad + 1) % self.nx
                near_base[rows, cols] = True
        return near_base & (self.types == STROMA)

    def _bmp_sources(self) -> np.ndarray:
        rows = np.zeros(self.shape, dtype=bool)
        rows[self.surface_row + 1 : self.surface_row + 1 + self.p.bmp_source_rows, :] = True
        return rows & (self.types == STROMA)
