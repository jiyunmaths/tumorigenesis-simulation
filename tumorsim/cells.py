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
        "alive": (bool, ()), "row": (np.int32, ()), "col": (np.int32, ()),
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

    def __init__(self, capacity: int = 1024):
        self.n = 0                     # used entries (alive or dead)
        self.next_uid = 0
        for name, (dtype, shape) in self._FIELDS.items():
            setattr(self, name, np.zeros((capacity,) + shape, dtype=dtype))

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

    def add(self, row: int, col: int, crypt: int, slot: int, x: np.ndarray,
            alleles: np.ndarray, t: float, parent: int | None = None) -> int:
        if self.n == self.capacity:
            self._grow()
        i = self.n
        self.n += 1
        self.alive[i] = True
        self.row[i], self.col[i], self.crypt[i], self.slot[i] = row, col, crypt, slot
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
