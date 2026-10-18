"""Compiled (numba) version of `intracellular.integrate`.

Each cell runs all of its sub-steps in a tight loop, and cells run in parallel. The
right-hand side mirrors `intracellular._production_loss_t` term by term; the tests
check that both paths agree.
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

# Order of the scalar parameters packed for the kernel.
PARAM_NAMES = ("k_bcat", "k_erk", "w_bcat", "w_erk", "KS", "KM", "KE", "K_I",
               "kP1", "kP2", "KCD", "KCE", "kDP", "KRP", "kRE",
               "kM", "dM", "kCD", "kCDS", "dCD", "kCE", "dCE", "kE", "kb", "dE", "dR", "dRP", "dRE",
               "k_klf4", "K_klf4_bcat", "d_klf4", "k53_arf", "K_arf", "d53",
               "k21_0", "k21", "k21_klf4", "d21", "d27", "d15")
(_K_BCAT, _K_ERK, _W_BCAT, _W_ERK, _KS, _KM, _KE, _K_I,
 _KP1, _KP2, _KCD, _KCE, _KDP, _KRP, _KRE,
 _KMYC, _DM, _KCD_SYN, _KCDS, _DCD, _KCE_SYN, _DCE, _KE_SYN, _KB, _DE, _DR, _DRP, _DRE,
 _K_KLF4, _K_KLF4_BCAT, _D_KLF4, _K53_ARF, _K_ARF, _D53,
 _K21_0, _K21, _K21_KLF4, _D21, _D27, _D15) = range(len(PARAM_NAMES))


def pack_params(p) -> np.ndarray:
    return np.array([getattr(p, name) for name in PARAM_NAMES], dtype=np.float64)


@njit(cache=True, inline="always")
def _hill4(x, k):
    x4 = x * x * x * x
    k4 = k * k * k * k
    return x4 / (k4 + x4)


@njit(cache=True, inline="always")
def _exp_update(x, P, L, h):
    """Exact step with P, L frozen; the gain (1 − e^(−hL))/L tends to h as L → 0."""
    hl = h * L
    gain = h if hl < 1e-10 else -np.expm1(-hl) / L
    return x * np.exp(-hl) + P * gain


@njit(cache=True)
def _rhs(x, P, L, i, drive, q):
    bcat, erk, myc, cycd, cyce, e2f = x[0], x[1], x[2], x[3], x[4], x[5]
    R, RP, RE, p53, p21, p27, p15, klf4 = x[6], x[7], x[8], x[9], x[10], x[11], x[12], x[13]
    L_bcat, P_erk, nutrient, P_rb, tp53, P53_base, P27, P15 = (
        drive[0, i], drive[1, i], drive[2, i], drive[3, i],
        drive[4, i], drive[5, i], drive[6, i], drive[7, i])

    P[0] = q[_K_BCAT]
    L[0] = L_bcat
    P[1] = P_erk
    L[1] = q[_K_ERK]

    S = nutrient * (q[_W_BCAT] * bcat + q[_W_ERK] * erk)
    fs = S / (q[_KS] + S)
    m = myc / (q[_KM] + myc)
    e = e2f / (q[_KE] + e2f)

    cki2 = p21 + p27
    cd_act = cycd / (1.0 + (cki2 + p15) / q[_K_I])
    ce_act = cyce / (1.0 + cki2 / q[_K_I])
    phos_R = q[_KP1] * cd_act / (q[_KCD] + R) + q[_KP2] * ce_act / (q[_KCE] + R)
    phos_RE = q[_KP1] * cd_act / (q[_KCD] + RE) + q[_KP2] * ce_act / (q[_KCE] + RE)
    dephos = q[_KDP] / (q[_KRP] + RP)

    P[2] = q[_KMYC] * fs
    L[2] = q[_DM]
    P[3] = q[_KCD_SYN] * m + q[_KCDS] * fs
    L[3] = q[_DCD]
    P[4] = q[_KCE_SYN] * m * e
    L[4] = q[_DCE]
    P[5] = q[_KE_SYN] * m * e + q[_KB] * m + phos_RE * RE
    L[5] = q[_DE] + q[_KRE] * R
    P[6] = P_rb + dephos * RP
    L[6] = q[_KRE] * e2f + phos_R + q[_DR]
    P[7] = phos_R * R + phos_RE * RE
    L[7] = dephos + q[_DRP]
    P[8] = q[_KRE] * R * e2f
    L[8] = phos_RE + q[_DRE]

    P[13] = q[_K_KLF4] * (1.0 - _hill4(bcat, q[_K_KLF4_BCAT]))
    L[13] = q[_D_KLF4]
    P[9] = P53_base + tp53 * q[_K53_ARF] * _hill4(myc, q[_K_ARF])
    L[9] = q[_D53]
    P[10] = q[_K21_0] + q[_K21] * p53 + q[_K21_KLF4] * klf4
    L[10] = q[_D21]
    P[11] = P27
    L[11] = q[_D27]
    P[12] = P15
    L[12] = q[_D15]


@njit(cache=True, parallel=True)
def integrate_kernel(xt, drive, q, h, n_sub):
    """Advance a variable-major (NV, N) state in place by n_sub steps of size h."""
    nv, n = xt.shape
    for i in prange(n):
        x = np.empty(nv)
        xs = np.empty(nv)
        P0 = np.empty(nv)
        L0 = np.empty(nv)
        P1 = np.empty(nv)
        L1 = np.empty(nv)
        for v in range(nv):
            x[v] = xt[v, i]
        for _ in range(n_sub):
            _rhs(x, P0, L0, i, drive, q)
            for v in range(nv):                      # predictor
                xs[v] = _exp_update(x[v], P0[v], L0[v], h)
            _rhs(xs, P1, L1, i, drive, q)
            for v in range(nv):                      # corrector with averaged P, L
                x[v] = _exp_update(x[v], 0.5 * (P0[v] + P1[v]), 0.5 * (L0[v] + L1[v]), h)
        for v in range(nv):
            xt[v, i] = x[v]
