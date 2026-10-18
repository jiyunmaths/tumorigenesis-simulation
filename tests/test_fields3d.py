"""The matrix-free 3D field solver must agree with the sparse reference."""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from tumorsim import _fields3d as F
from tumorsim.microenvironment import neg_laplacian


def test_stencil_matches_sparse_laplacian():
    shape = (5, 4, 6)
    rng = np.random.default_rng(0)
    x, a = rng.random(shape), rng.random(shape)
    out = np.empty(x.size)
    F._apply(x.reshape(-1), (F.degree(shape) + a).reshape(-1), out, *shape)
    ref = neg_laplacian(*shape) @ x.ravel() + a.ravel() * x.ravel()
    np.testing.assert_allclose(out, ref, atol=1e-13)


def test_pcg_converges_and_updates_the_guess_in_place():
    shape = (7, 5, 6)
    rng = np.random.default_rng(1)
    a, b = rng.random(shape) * 0.05, rng.random(shape)
    x = np.zeros(shape)
    it = F.pcg(F.degree(shape) + a, b, x, 1e-10, 5000)
    assert it > 0                                     # converged, and actually iterated
    A = neg_laplacian(*shape) + sp.diags(a.ravel())
    assert np.linalg.norm(A @ x.ravel() - b.ravel()) <= 1e-9 * np.linalg.norm(b)
    ref = spla.spsolve(A.tocsc(), b.ravel())
    np.testing.assert_allclose(x.ravel(), ref, rtol=1e-8, atol=1e-10)


def test_3d_solves_without_a_guess_never_use_the_direct_solver(monkeypatch):
    """The first solve of a secreted field (chemokine, VEGF) has no previous field to start
    from; in 3D it must still take the iterative path."""
    import scipy.sparse.linalg as spla

    from tumorsim import microenvironment as me

    def forbidden(*a, **k):
        raise AssertionError("direct sparse solve used on a 3D grid")

    monkeypatch.setattr(spla, "spsolve", forbidden)
    shape = (12, 8, 8)
    rng = np.random.default_rng(0)
    sink = np.full(shape, 0.05)
    source = rng.random(shape) * (rng.random(shape) < 0.1)
    lap = me.neg_laplacian(*shape)
    for fast in (me._fields3d, None):          # numba solver, and the scipy fallback
        monkeypatch.setattr(me, "_fields3d", fast)
        c = me.solve_steady(lap, sink, np.zeros(shape), 0.0, source)
        a = lap + sp.diags(sink.ravel())
        assert np.linalg.norm(a @ c.ravel() - source.ravel()) <= 1e-8 * np.linalg.norm(source)
