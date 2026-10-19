"""Tissue geometry: a 2D longitudinal section, or a 3D voxel patch of crypts.

Axis 0 is always vertical: it runs from the gut lumen (0) down to the submucosa and has
hard boundaries. Every other axis is horizontal and periodic.

2D: every crypt owns an ordered chain of epithelial slots (the conveyor belt) running
from the left surface extrusion point, down the left wall, across the base and up to the
right extrusion point.

3D: every crypt is a tube. Its epithelium is a sheet of slots — a base cap, the wall rings
and its square share of the surface — each with a height (distance from the stem-cell
niche) and a list of sheet neighbours. Cells are pushed up the sheet and shed at the
boundary between crypts.
"""
from __future__ import annotations

import itertools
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
    niche_height: int = 0   # the niche is the slots with height <= this

    def __len__(self) -> int:
        return len(self.slots)

    @property
    def base_slots(self) -> np.ndarray:
        """Slots of the stem-cell niche (height <= niche_height; the base by default)."""
        return np.flatnonzero(self.height <= self.niche_height)

    @property
    def niche_bounds(self) -> tuple[int, int]:
        """First and last chain slot of the niche (it is contiguous)."""
        return self.base_lo - self.niche_height, self.base_hi + self.niche_height

    def push_direction(self, slot: int, rng: np.random.Generator) -> int:
        """Direction in which a division at `slot` displaces its neighbours."""
        if slot < self.base_lo:
            return -1
        if slot > self.base_hi:
            return 1
        return -1 if rng.random() < 0.5 else 1


def _offsets(ndim: int) -> list[tuple[int, ...]]:
    """Neighbour offsets in lexicographic order (8 in 2D, 26 in 3D). The order is part of
    the model: neighbour searches draw random permutations of it."""
    return [o for o in itertools.product((-1, 0, 1), repeat=ndim) if any(o)]


class _Grid:
    """Neighbour arithmetic shared by both geometries."""
    shape: tuple
    ndim: int

    def wrap(self, site) -> tuple | None:
        """Site with periodic axes wrapped, or None if it leaves the vertical range."""
        if not 0 <= site[0] < self.shape[0]:
            return None
        return (int(site[0]),) + tuple(int(v) % n for v, n in zip(site[1:], self.shape[1:]))

    def neighbours(self, site):
        """In-range neighbours of a site, in offset order."""
        for o in self.offsets:
            nb = self.wrap(tuple(a + b for a, b in zip(site, o)))
            if nb is not None:
                yield nb

    def chebyshev(self, a, b) -> int:
        """Chebyshev distance with periodic horizontal axes."""
        d = abs(a[0] - b[0])
        for x, y, n in zip(a[1:], b[1:], self.shape[1:]):
            h = abs(x - y)
            d = max(d, min(h, n - h))
        return d


class Tissue(_Grid):
    ndim = 2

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
        self.offsets = _offsets(2)

        self.types = np.full(self.shape, STROMA, dtype=np.int8)
        self.types[: self.surface_row, :] = LUMEN
        self.crypts = [self._build_crypt(k) for k in range(p.n_crypts)]
        self._place_vessels()
        self.wnt_source = self._wnt_sources()
        self.bmp_source = self._bmp_sources()
        self.egf_source = self._egf_sources()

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
        return Crypt(k, slots, base_lo, base_hi, height, p.niche_height)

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

    def _egf_sources(self) -> np.ndarray:
        deep = np.zeros(self.shape, dtype=bool)
        deep[self.surface_row + 1 + self.p.egf_source_skip_rows:] = True
        return deep & (self.types == STROMA)


# ---------------------------------------------------------------- 3D
@dataclass
class Sheet:
    """A 3D crypt's epithelium: base cap, wall rings and its share of the surface."""
    index: int
    slots: np.ndarray            # (L, 3) vertical, y, x of each slot
    height: np.ndarray           # (L,) steps above the stem-cell niche
    neighbours: list             # per slot: array of neighbouring slot indices in the sheet
    centre: tuple                # (y, x) of the crypt axis
    extrusion: np.ndarray = None  # (L,) slots bordering another crypt's sheet: cells shed here

    def __len__(self) -> int:
        return len(self.slots)

    @property
    def base_slots(self) -> np.ndarray:
        return np.flatnonzero(self.height == 0)


class Tissue3D(_Grid):
    """A square patch of crypts, periodic in both horizontal axes.

    Each crypt sits at the centre of a `crypt_pitch` × `crypt_pitch` block. Its lumen is
    the column of sites within `lumen_radius` of the axis, open at the surface; the wall is
    the one-site ring outside it; the base cap closes the bottom. Heights rise by one per
    level up the wall and by one per ring of Chebyshev distance across the surface, so the
    whole block boundary is a ridge where cells are shed — the 3D counterpart of the 2D
    extrusion point midway between crypts.
    """
    ndim = 3

    def __init__(self, p: GeometryParams):
        if p.crypt_pitch % 2 or p.crypt_pitch < 2 * (p.lumen_radius + 1) + 4:
            raise ValueError("crypt_pitch must be even and leave stroma between crypts")
        self.p = p
        self.dx = p.dx_um
        self.surface_row = p.gut_lumen_rows
        self.base_row = self.surface_row + p.crypt_depth
        self.nr = self.base_row + 1 + p.submucosa_rows
        self.ny = self.nx = p.grid_crypts * p.crypt_pitch
        self.shape = (self.nr, self.ny, self.nx)
        self.offsets = _offsets(3)

        self.types = np.full(self.shape, STROMA, dtype=np.int8)
        self.types[: self.surface_row] = LUMEN
        g = p.grid_crypts
        self.crypts = [self._build_crypt(gy * g + gx, gy, gx) for gy in range(g) for gx in range(g)]
        self._mark_extrusion()
        self._place_vessels()
        self.wnt_source = self._wnt_sources()
        self.bmp_source = self._bmp_sources()
        self.egf_source = self.types == STROMA

    def _build_crypt(self, k: int, gy: int, gx: int) -> Sheet:
        p, rs, rb = self.p, self.surface_row, self.base_row
        P = p.crypt_pitch
        cy, cx = gy * P + P // 2, gx * P + P // 2
        ys, xs = np.mgrid[gy * P:(gy + 1) * P, gx * P:(gx + 1) * P]
        dist = np.hypot(ys - cy, xs - cx)
        cheb = np.maximum(abs(ys - cy), abs(xs - cx))
        lumen = dist < p.lumen_radius
        ring = (dist >= p.lumen_radius) & (dist < p.lumen_radius + 1)
        ring_cheb = int(cheb[ring].max())
        top = 1 + (rb - rs)                         # height of the wall ring at the surface

        slots, height = [], []

        def add(mask, r, h):
            for y, x, hh in zip(ys[mask], xs[mask], np.broadcast_to(h, ys.shape)[mask]):
                slots.append((r, int(y), int(x)))
                height.append(int(hh))

        add(lumen, rb, 0)                           # base cap: the stem-cell niche
        add(ring, rb, 1)
        for r in range(rb - 1, rs, -1):            # wall rings, one level at a time
            add(ring, r, 1 + (rb - r))
            self.types[r, ys[lumen], xs[lumen]] = LUMEN
        surface = ~lumen                            # the block's surface, mouth left open
        add(surface, rs, top + np.maximum(cheb - ring_cheb, 0))
        self.types[rs, ys[lumen], xs[lumen]] = LUMEN

        slots_arr = np.array(slots, dtype=np.int32)
        self.types[slots_arr[:, 0], slots_arr[:, 1], slots_arr[:, 2]] = EPITHELIUM
        index = {tuple(sl): j for j, sl in enumerate(map(tuple, slots_arr))}
        neighbours = []
        for sl in map(tuple, slots_arr):
            nbs = [index[nb] for nb in self.neighbours(sl) if nb in index]
            neighbours.append(np.array(nbs, dtype=np.int64))
        return Sheet(k, slots_arr, np.array(height), neighbours, (cy, cx))

    def _mark_extrusion(self) -> None:
        """A slot is on the extrusion ridge when it touches another crypt's sheet."""
        owner = np.full(self.shape, -1, dtype=np.int64)
        for c in self.crypts:
            owner[c.slots[:, 0], c.slots[:, 1], c.slots[:, 2]] = c.index
        for c in self.crypts:
            c.extrusion = np.array([any(owner[nb] not in (-1, c.index)
                                        for nb in self.neighbours(tuple(sl)))
                                    for sl in c.slots])

    def _place_vessels(self) -> None:
        """Capillaries around every crypt: vertical vessels at the midpoints of the block
        edges and at the block corners (where four crypts meet), with a site every
        `vessel_spacing_3d` rows, plus a plexus below the crypt bases. The spacing was
        calibrated against 2D (see GeometryParams.vessel_spacing_3d)."""
        p, P, rs, rb = self.p, self.p.crypt_pitch, self.surface_row, self.base_row
        n, step = self.ny, p.vessel_spacing_3d
        edge_mid = [(e, m) for e in range(0, n, P) for m in range(P // 2, n, P)]
        columns = edge_mid + [(m, e) for e, m in edge_mid]
        columns += [(e, f) for e in range(0, n, P) for f in range(0, n, P)]   # corners
        for r in range(rs + 2, rb + 1, step):
            for y, x in columns:
                self.types[r, y, x] = VESSEL
        r_below = min(rb + 3, self.nr - 1)
        for e in range(0, n, P):
            for m in range(0, n, step):
                self.types[r_below, e, m] = VESSEL
                self.types[r_below, m, e] = VESSEL

    def _wnt_sources(self) -> np.ndarray:
        rad = self.p.wnt_source_radius
        near_base = np.zeros(self.shape, dtype=bool)
        for crypt in self.crypts:
            for r, y, x in crypt.slots[crypt.slots[:, 0] == self.base_row]:
                rows = slice(max(r - rad, 0), min(r + rad + 1, self.nr))
                yy = np.arange(y - rad, y + rad + 1) % self.ny
                xx = np.arange(x - rad, x + rad + 1) % self.nx
                near_base[rows, yy[:, None], xx[None, :]] = True
        return near_base & (self.types == STROMA)

    def _bmp_sources(self) -> np.ndarray:
        rows = np.zeros(self.shape, dtype=bool)
        rows[self.surface_row + 1: self.surface_row + 1 + self.p.bmp_source_rows] = True
        return rows & (self.types == STROMA)


def make_tissue(p: GeometryParams):
    if p.dim == 2:
        return Tissue(p)
    if p.dim == 3:
        return Tissue3D(p)
    raise ValueError(f"geometry.dim must be 2 or 3, got {p.dim}")
