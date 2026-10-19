"""Quasi-steady reaction–diffusion fields on the tissue grid.

Each field solves, in grid units (dx = 1),
    ∇²c − a(x) c + κ(x) (c_blood − c) + s(x) = 0,
with a = (dx / L)² set by a local diffusion length L, κ the capillary exchange
coefficient, periodic boundaries in x and zero flux at the top and bottom.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .config import FieldParams

try:                                     # matrix-free 3D solver; scipy is the fallback
    from . import _fields3d
except ImportError:
    _fields3d = None
from .geometry import EPITHELIUM, LUMEN, VESSEL, Tissue


def neg_laplacian(*shape: int) -> sp.csr_matrix:
    """−∇² on a grid of any dimension: Neumann (zero-flux) along axis 0, the vertical,
    periodic along every other axis. It is the graph Laplacian of the grid."""
    idx = np.arange(int(np.prod(shape))).reshape(shape)
    rows, cols = [], []
    for axis in range(1, len(shape)):
        for shift in (1, -1):
            rows.append(idx.ravel())
            cols.append(np.roll(idx, shift, axis=axis).ravel())
    rows += [idx[1:].ravel(), idx[:-1].ravel()]
    cols += [idx[:-1].ravel(), idx[1:].ravel()]
    r, c = np.concatenate(rows), np.concatenate(cols)
    n = int(np.prod(shape))
    adj = sp.csr_matrix((np.ones(len(r)), (r, c)), shape=(n, n))
    deg = np.asarray(adj.sum(axis=1)).ravel()
    return (sp.diags(deg) - adj).tocsr()


def solve_steady(lap: sp.csr_matrix, sink: np.ndarray, exchange: np.ndarray,
                 c_blood: float, source: np.ndarray, guess: np.ndarray | None = None,
                 rtol: float = 1e-10, matrix_free: bool = False) -> np.ndarray:
    """Solve the symmetric positive-definite system. 2D: with a guess (the previous
    field), Jacobi-preconditioned conjugate gradients; otherwise, or if CG fails, a direct
    sparse solve. 3D: always conjugate gradients (the matrix-free numba solver, or scipy
    without numba), starting from zero when there is no previous field; a direct 3D solve
    takes about a minute. `matrix_free` uses the numba solver for a 2D grid too, as a 3D
    grid one site thick (its periodic middle axis then adds nothing to the stencil)."""
    shape = sink.shape
    if matrix_free and len(shape) == 2 and _fields3d is not None:
        as3 = lambda a: None if a is None else np.asarray(a).reshape(shape[0], 1, shape[1])  # noqa: E731
        return solve_steady(lap, as3(sink), as3(exchange), c_blood, as3(source), as3(guess),
                            rtol).reshape(shape)
    if len(shape) == 3 and _fields3d is not None:
        x = (np.zeros(shape) if guess is None
             else np.array(guess, dtype=np.float64, order="C", copy=True))
        b = np.ascontiguousarray(exchange * c_blood + source, dtype=np.float64)
        diag = _fields3d.degree(shape) + sink + exchange
        if _fields3d.pcg(diag, b, x, rtol, 20000) >= 0:
            return x
    a = (lap + sp.diags((sink + exchange).ravel())).tocsr()
    b = (exchange * c_blood + source).ravel()
    if guess is None and len(shape) == 3:      # without numba: scipy CG, still not direct
        guess = np.zeros(shape)
    if guess is not None:
        x, info = spla.cg(a, b, x0=guess.ravel(), rtol=rtol, maxiter=20000,
                          M=sp.diags(1.0 / a.diagonal()))
        if info == 0:
            return x.reshape(shape)
    return spla.spsolve(a.tocsc(), b).reshape(shape)


class Microenvironment:
    def __init__(self, tissue: Tissue, p: FieldParams):
        self.tissue, self.p = tissue, p
        if p.solver not in ("auto", "matrix_free"):
            raise ValueError(f"fields.solver must be 'auto' or 'matrix_free', not {p.solver!r}")
        self.lap = neg_laplacian(*tissue.shape)
        self.lumen = tissue.types == LUMEN
        self.exchange = np.where(tissue.types == VESSEL, p.vessel_exchange, 0.0)
        self.o2 = np.full(tissue.shape, p.o2_blood)
        self.glucose = np.full(tissue.shape, p.glucose_blood)
        self.wnt = self._signal(tissue.wnt_source, p.wnt_length_um)
        self.bmp = self._signal(tissue.bmp_source, p.bmp_length_um)
        self.egf = self._signal(tissue.egf_source, p.egf_length_um)
        self.niche = (self._signal(tissue.wnt_source, p.niche_length_um) if p.niche_length_um > 0
                      else np.zeros(tissue.shape))

    def set_perfused(self, perfused: np.ndarray) -> None:
        """Capillary sites that exchange O2 and glucose with blood (original + new)."""
        self.exchange = np.where(perfused, self.p.vessel_exchange, 0.0)

    def secreted(self, strength: np.ndarray, length_um: float,
                 previous: np.ndarray | None = None) -> np.ndarray:
        """Field secreted with per-site `strength` that diffuses and decays (decay length
        `length_um`). Scaled so a large region secreting at strength 1 gives about 1."""
        if not strength.any():
            return np.zeros(self.tissue.shape)
        a = self._a(length_um)
        sink = np.full(self.tissue.shape, a)
        return self._solve(sink, np.zeros_like(sink), 0.0, a * strength,
                            guess=previous)

    def vegf(self, occupied: np.ndarray, o2_threshold: float, length_um: float,
             previous: np.ndarray | None = None) -> np.ndarray:
        """VEGF from hypoxic cells: strength max(0, 1 − O2/threshold) at occupied sites."""
        hypoxic = np.clip(1.0 - self.o2 / o2_threshold, 0.0, 1.0) * occupied
        return self.secreted(hypoxic, length_um, previous)

    def _solve(self, *args, **kw) -> np.ndarray:
        return solve_steady(self.lap, *args, matrix_free=self.p.solver == "matrix_free", **kw)

    def _a(self, length_um: float) -> float:
        return (self.tissue.dx / length_um) ** 2

    def _signal(self, source: np.ndarray, length_um: float) -> np.ndarray:
        """Secreted ligand, normalised to a maximum of 1 over the epithelium.
        A field with no source sites is identically zero."""
        sink = np.full(self.tissue.shape, self._a(length_um))
        # no guess: 2D keeps the direct solve (bit-for-bit reproducible results) and 3D
        # starts conjugate gradients from zero (see solve_steady)
        c = self._solve(sink, np.zeros_like(sink), 0.0, source.astype(float))
        epi_max = c[self.tissue.types == EPITHELIUM].max()
        return c / epi_max if epi_max > 0 else np.zeros_like(c)

    def update(self, occupied: np.ndarray) -> None:
        """Re-solve O2 and glucose for the current cell layout."""
        p = self.p
        self.o2 = self._nutrient(occupied, p.o2_blood, p.o2_length_cell_um,
                                 p.o2_length_stroma_um, p.o2_length_lumen_um, self.o2)
        self.glucose = self._nutrient(occupied, p.glucose_blood, p.glucose_length_cell_um,
                                      p.glucose_length_stroma_um, p.glucose_length_lumen_um,
                                      self.glucose)

    def _nutrient(self, occupied, c_blood, l_cell, l_stroma, l_lumen, previous) -> np.ndarray:
        sink = np.where(self.lumen, self._a(l_lumen), self._a(l_stroma))
        sink = np.where(occupied, self._a(l_cell), sink)
        return self._solve(sink, self.exchange, c_blood, np.zeros(self.tissue.shape),
                            guess=previous)
