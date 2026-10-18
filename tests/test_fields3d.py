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
