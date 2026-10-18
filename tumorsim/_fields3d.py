"""Matrix-free preconditioned conjugate gradients for the 3D reaction–diffusion fields.

Solves (−∇² + diag(a)) c = b on a (vertical, y, x) grid: zero flux at the top and bottom
of the vertical axis, periodic in y and x. The stencil is applied directly, so no sparse
matrix is built, and every vector operation is a parallel loop.

Everything inside numba works on flat 1D arrays with explicit index arithmetic. An earlier
version updated reshaped views in place inside parallel loops, and numba silently dropped
some of those writes (`x[i] += …` on a reshape view), so the solver never converged. Flat
arrays avoid view semantics altogether; `tests/test_fields3d.py` guards this.
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange


@njit(cache=True, parallel=True)
def _apply(x, diag, out, n0, n1, n2):
    """out = (−∇² + diag) x on flat arrays; `diag` already holds the neighbour count plus
    the local sink and exchange terms."""
    plane = n1 * n2
    for i in prange(n0):
        for j in range(n1):
            jm = j - 1 if j > 0 else n1 - 1
            jp = j + 1 if j < n1 - 1 else 0
            for k in range(n2):
                km = k - 1 if k > 0 else n2 - 1
                kp = k + 1 if k < n2 - 1 else 0
                c = i * plane + j * n2 + k
                s = (x[i * plane + jm * n2 + k] + x[i * plane + jp * n2 + k]
                     + x[i * plane + j * n2 + km] + x[i * plane + j * n2 + kp])
                if i > 0:
                    s += x[c - plane]
                if i < n0 - 1:
                    s += x[c + plane]
                out[c] = diag[c] * x[c] - s


@njit(cache=True, parallel=True)
def _dot(a, b):
    s = 0.0
    for i in prange(a.size):
        s += a[i] * b[i]
    return s


@njit(cache=True, parallel=True)
def _step(x, r, p, ap, alpha):
    """x ← x + α p and r ← r − α Ap."""
    for i in prange(x.size):
        x[i] = x[i] + alpha * p[i]
        r[i] = r[i] - alpha * ap[i]


@njit(cache=True, parallel=True)
def _scale(r, inv_diag, z):
    for i in prange(r.size):
        z[i] = r[i] * inv_diag[i]


@njit(cache=True, parallel=True)
def _new_direction(p, z, beta):
    for i in prange(p.size):
        p[i] = z[i] + beta * p[i]


@njit(cache=True)
def _pcg_flat(diag, b, x, n0, n1, n2, rtol, maxiter):
    bnorm = np.sqrt(_dot(b, b))
    if bnorm == 0.0:
        x[:] = 0.0
        return 0
    inv_diag = 1.0 / diag
    ap = np.empty_like(b)
    _apply(x, diag, ap, n0, n1, n2)
    r = b - ap
    z = np.empty_like(b)
    _scale(r, inv_diag, z)
    p = z.copy()
    rz = _dot(r, z)
    for it in range(maxiter):
        if np.sqrt(_dot(r, r)) <= rtol * bnorm:
            return it
        _apply(p, diag, ap, n0, n1, n2)
        alpha = rz / _dot(p, ap)
        _step(x, r, p, ap, alpha)
        _scale(r, inv_diag, z)
        rz_new = _dot(r, z)
        _new_direction(p, z, rz_new / rz)
        rz = rz_new
    return -1


def pcg(diag: np.ndarray, b: np.ndarray, x: np.ndarray, rtol: float, maxiter: int) -> int:
    """Solve in place from the initial guess `x` (all arrays of the grid's 3D shape).
    Returns the iteration count, or −1 if ‖r‖ ≤ rtol ‖b‖ was not reached."""
    n0, n1, n2 = x.shape
    xf = x.reshape(-1)                     # NumPy view: writes land in x
    assert np.shares_memory(xf, x)
    return _pcg_flat(np.ascontiguousarray(diag, dtype=np.float64).reshape(-1),
                     np.ascontiguousarray(b, dtype=np.float64).reshape(-1),
                     xf, n0, n1, n2, rtol, maxiter)


def degree(shape: tuple) -> np.ndarray:
    """Number of grid neighbours of each site: 4 horizontal plus the vertical ones that exist."""
    deg = np.full(shape, 6.0)
    deg[0] -= 1.0
    deg[-1] -= 1.0
    return deg
