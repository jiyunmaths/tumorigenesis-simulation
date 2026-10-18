"""Struct-of-arrays storage for all cell agents."""
from __future__ import annotations

import numpy as np

from . import genotype
from .intracellular import NV

G1, S, G2, M = 0, 1, 2, 3
PHASE_NAMES = ("G1", "S", "G2", "M")


class CellPopulation:
    """Cells live at array indices; dead entries are reclaimed by `compact()`.

    Indices change on compaction, so anything that must outlive it (lineage) uses
    the permanent `uid`.
    """

    _FIELDS = {
        # position as (vertical, y, x); 2D sections leave y at 0 and index (vertical, x)
        "alive": (bool, ()), "pos": (np.int32, (3,)),
        "crypt": (np.int32, ()), "slot": (np.int32, ()),
        "phase": (np.int8, ()), "timer": (float, ()), "g1_time": (float, ()),
        "damage": (float, ()), "x": (float, (NV,)),
        "alleles": (bool, (genotype.N_GENES, 2)),
        "uid": (np.int64, ()), "parent_uid": (np.int64, ()), "clone": (np.int64, ()),
        "generation": (np.int32, ()), "birth_time": (float, ()),
        "tmb": (np.int32, ()),          # mutation burden (passengers + drivers)
        # times (h) at which this cell's LINEAGE first reached a phenotype; inf = never.
        # Inherited at division, so they answer "did escape precede invasion in this
        # lineage?" without storing the whole tree.
        "escape_time": (float, ()), "invasive_time": (float, ()),
    }

    def __init__(self, capacity: int = 1024, ndim: int = 2):
        self.n = 0                     # used entries (alive or dead)
        self.next_uid = 0
        self.ndim = ndim
        self.axes = (0, 2) if ndim == 2 else (0, 1, 2)   # pos columns used for indexing
        for name, (dtype, shape) in self._FIELDS.items():
            setattr(self, name, np.zeros((capacity,) + shape, dtype=dtype))

    # ---------------------------------------------------------------- positions
    @property
    def row(self) -> np.ndarray:
        """Vertical coordinate (a view: assigning into it moves the cell)."""
        return self.pos[:, 0]

    @property
    def col(self) -> np.ndarray:
        """Horizontal x coordinate (a view)."""
        return self.pos[:, 2]

    def coords(self, idx: np.ndarray) -> tuple:
        """Index tuple for grids of the tissue's shape, for many cells at once."""
        return tuple(self.pos[idx, a] for a in self.axes)

    def site(self, i: int) -> tuple:
        """Grid site of one cell, as a tuple of ints."""
        return tuple(int(self.pos[i, a]) for a in self.axes)

    def move(self, i: int, site: tuple) -> None:
        for a, v in zip(self.axes, site):
            self.pos[i, a] = v

    @property
    def capacity(self) -> int:
        return len(self.alive)

    def live(self) -> np.ndarray:
        return np.flatnonzero(self.alive[: self.n])

    def _grow(self) -> None:
        for name in self._FIELDS:
            old = getattr(self, name)
            new = np.zeros((2 * len(old),) + old.shape[1:], dtype=old.dtype)
            new[: len(old)] = old
            setattr(self, name, new)

    def add(self, site: tuple, crypt: int, slot: int, x: np.ndarray,
            alleles: np.ndarray, t: float, parent: int | None = None) -> int:
        if self.n == self.capacity:
            self._grow()
        i = self.n
        self.n += 1
        self.alive[i] = True
        self.pos[i] = 0
        self.move(i, site)
        self.crypt[i], self.slot[i] = crypt, slot
        self.phase[i], self.timer[i], self.g1_time[i], self.damage[i] = G1, 0.0, 0.0, 0.0
        self.tmb[i] = 0
        self.escape_time[i] = self.invasive_time[i] = np.inf
        self.x[i] = x
        self.alleles[i] = alleles
        self.uid[i] = self.next_uid
        self.next_uid += 1
        self.birth_time[i] = t
        if parent is None:
            self.parent_uid[i], self.clone[i], self.generation[i] = -1, self.uid[i], 0
        else:
            self.parent_uid[i] = self.uid[parent]
            self.clone[i] = self.clone[parent]
            self.generation[i] = self.generation[parent] + 1
            self.phase[i], self.damage[i] = self.phase[parent], self.damage[parent]
            self.tmb[i] = self.tmb[parent]
            self.escape_time[i] = self.escape_time[parent]
            self.invasive_time[i] = self.invasive_time[parent]
        return i

    def compact(self) -> np.ndarray:
        """Drop dead entries. Returns old-index → new-index map (−1 for removed)."""
        keep = self.live()
        remap = np.full(self.n, -1, dtype=np.int64)
        remap[keep] = np.arange(len(keep))
        for name in self._FIELDS:
            arr = getattr(self, name)
            arr[: len(keep)] = arr[keep]
            arr[len(keep): self.n] = 0
        self.n = len(keep)
        return remap
