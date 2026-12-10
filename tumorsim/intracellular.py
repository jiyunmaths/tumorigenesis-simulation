"""Per-cell signalling and Rb–E2F cell-cycle switch, integrated for all cells at once.

State is an (N, NV) array. Every right-hand side is written as production P minus
per-capita loss L·y. With P and L frozen over a step the solution is exact,
    y ← y e^(−Δt L) + (P / L)(1 − e^(−Δt L)),
which stays positive and stable for the stiff Rb·E2F binding term. A predictor step
followed by a corrector using the averaged P, L makes the scheme second order.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np

from .config import IntracellularParams

VARS = ("BCAT", "ERK", "MYC", "CYCD", "CYCE", "E2F", "RB", "RBP", "RBE2F",
        "P53", "P21", "P27", "P15", "KLF4")
NV = len(VARS)
(BCAT, ERK, MYC, CYCD, CYCE, E2F, RB, RBP, RBE2F, P53, P21, P27, P15, KLF4) = range(NV)


@dataclass
class Inputs:
    """Per-cell environment, each an (N,) array."""
    wnt: np.ndarray
    egf: np.ndarray
    bmp: np.ndarray
    o2: np.ndarray
    glucose: np.ndarray
    contact: np.ndarray
    damage: np.ndarray
    niche: np.ndarray | None = None      # stem-cell niche signal; None = zero everywhere

    def __post_init__(self):
        if self.niche is None:
            self.niche = np.zeros_like(np.asarray(self.wnt, dtype=float))

@dataclass
class Modifiers:
    """Per-cell gene function derived from the genotype, each an (N,) array in [0, 1]."""
    apc: np.ndarray
    kras_active: np.ndarray
    tp53: np.ndarray
    smad4: np.ndarray
    rb1: np.ndarray

    @classmethod
    def wild_type(cls, n: int) -> "Modifiers":
        # one array per gene: callers set single genes in place (e.g. mod.tp53[:] = 0),
        # which must not change the others
        return cls(apc=np.ones(n), kras_active=np.zeros(n), tp53=np.ones(n),
                   smad4=np.ones(n), rb1=np.ones(n))


def hill(x: np.ndarray, k: float, n: int) -> np.ndarray:
    xn = x ** n
    return xn / (k ** n + xn)


def hypoxia(o2: np.ndarray, p: IntracellularParams) -> np.ndarray:
    """0 when oxygenated, rising linearly to 1 at anoxia below `o2_hypoxic`."""
    return np.clip(1.0 - o2 / p.o2_hypoxic, 0.0, 1.0)


def mitogenic_drive(x: np.ndarray, inp: Inputs, p: IntracellularParams) -> np.ndarray:
    """S for an (N, NV) state."""
    return _nutrient_factor(inp, p) * (p.w_bcat * x[:, BCAT] + p.w_erk * x[:, ERK])


def _nutrient_factor(inp: Inputs, p: IntracellularParams) -> np.ndarray:
    f_o2 = np.clip(inp.o2 / p.o2_hypoxic, 0.0, 1.0)
    f_glc = np.clip(inp.glucose / p.glucose_low, 0.0, 1.0)
    return f_o2 * f_glc


class _Drive:
    """Terms that depend only on inputs and genotype, fixed over one `integrate` call."""

    def __init__(self, inp: Inputs, mod: Modifiers, p: IntracellularParams):
        egf = inp.egf
        if p.egfr_restraint > 0:
            egf = egf * (1.0 - p.egfr_restraint * inp.niche)
        ras = mod.kras_active + (1.0 - mod.kras_active) * egf / (egf + p.K_egf)
        self.L_bcat = p.k_bcat * (1.0 + p.r_destruction * mod.apc
                                  * (1.0 - p.wnt_max_inhibition * inp.wnt))
        self.P_erk = p.k_erk * ras
        self.nutrient = _nutrient_factor(inp, p)
        self.P_rb = mod.rb1 * p.kR
        self.tp53 = mod.tp53
        self.P53_base = mod.tp53 * (p.k53_0 + p.k53_dmg * inp.damage
                                    + p.k53_hypoxia * hypoxia(inp.o2, p))
        self.P27 = p.k27_0 + p.k27_c * hill(inp.contact, p.K_contact, p.n_contact)
        self.P15 = p.k15 * mod.smad4 * inp.bmp

    def stacked(self) -> np.ndarray:
        """(8, N) array in the order the compiled kernel reads."""
        n = len(self.L_bcat)
        rows = (self.L_bcat, self.P_erk, self.nutrient, self.P_rb, self.tp53,
                self.P53_base, self.P27, self.P15)
        return np.ascontiguousarray([np.broadcast_to(r, n) for r in rows], dtype=np.float64)


def _production_loss_t(xt: np.ndarray, d: _Drive, p: IntracellularParams):
    """Right-hand side for a variable-major (NV, N) state."""
    P = np.empty_like(xt)
    L = np.empty_like(xt)
    bcat, erk, myc, cycd, cyce, e2f, R, RP, RE, p53, p21, p27, p15, klf4 = xt

    # Wnt / β-catenin: APC-driven destruction is relieved by Wnt
    P[BCAT] = p.k_bcat
    L[BCAT] = d.L_bcat
    # EGF → RAS → ERK; mutant KRAS is constitutively active
    P[ERK] = d.P_erk
    L[ERK] = p.k_erk

    S = d.nutrient * (p.w_bcat * bcat + p.w_erk * erk)
    fs = S / (p.KS + S)
    m = myc / (p.KM + myc)
    e = e2f / (p.KE + e2f)

    # CDK inhibitors reduce the active kinase pools
    cki2 = p21 + p27
    cd_act = cycd / (1.0 + (cki2 + p15) / p.K_I)
    ce_act = cyce / (1.0 + cki2 / p.K_I)
    phos_coef_R = p.kP1 * cd_act / (p.KCD + R) + p.kP2 * ce_act / (p.KCE + R)
    phos_coef_RE = p.kP1 * cd_act / (p.KCD + RE) + p.kP2 * ce_act / (p.KCE + RE)
    dephos_coef = p.kDP / (p.KRP + RP)
    binding = p.kRE * R * e2f

    P[MYC] = p.kM * fs
    L[MYC] = p.dM
    P[CYCD] = p.kCD * m + p.kCDS * fs
    L[CYCD] = p.dCD
    P[CYCE] = p.kCE * m * e
    L[CYCE] = p.dCE
    P[E2F] = p.kE * m * e + p.kb * m + phos_coef_RE * RE
    L[E2F] = p.dE + p.kRE * R
    P[RB] = d.P_rb + dephos_coef * RP
    L[RB] = p.kRE * e2f + phos_coef_R + p.dR
    P[RBP] = phos_coef_R * R + phos_coef_RE * RE
    L[RBP] = dephos_coef + p.dRP
    P[RBE2F] = binding
    L[RBE2F] = phos_coef_RE + p.dRE

    # differentiation: KLF4 is repressed by β-catenin/TCF and induces p21 (p53-independent)
    P[KLF4] = p.k_klf4 * (1.0 - hill(bcat, p.K_klf4_bcat, 4))
    L[KLF4] = p.d_klf4

    # p53 arm: DNA damage, hypoxia and oncogenic (ARF) stress; CKIs
    P[P53] = d.P53_base + d.tp53 * p.k53_arf * hill(myc, p.K_arf, 4)
    L[P53] = p.d53
    P[P21] = p.k21_0 + p.k21 * p53 + p.k21_klf4 * klf4
    L[P21] = p.d21
    P[P27] = d.P27
    L[P27] = p.d27
    P[P15] = d.P15
    L[P15] = p.d15
    return P, L


def production_loss(x: np.ndarray, inp: Inputs, mod: Modifiers, p: IntracellularParams):
    """Production and per-capita loss for an (N, NV) state, both (N, NV)."""
    P, L = _production_loss_t(np.ascontiguousarray(x.T), _Drive(inp, mod, p), p)
    return P.T, L.T


def _exp_step(x: np.ndarray, P: np.ndarray, L: np.ndarray, h: float) -> np.ndarray:
    # exact solution with P, L frozen; gain = (1 − e^(−hL))/L, which tends to h as L → 0
    hl = h * L
    small = hl < 1e-10
    gain = np.divide(-np.expm1(-hl), L, out=np.full_like(L, h), where=~small)
    return x * np.exp(-hl) + P * gain


try:                                   # compiled kernel; set TUMORSIM_NO_NUMBA=1 to disable
    if os.environ.get("TUMORSIM_NO_NUMBA"):
        raise ImportError
    from . import _kernel
except ImportError:
    _kernel = None


def integrate(x: np.ndarray, inp: Inputs, mod: Modifiers, p: IntracellularParams,
              duration: float, use_numba: bool | None = None) -> np.ndarray:
    n_sub = max(1, int(round(duration / p.dt_ode)))
    h = duration / n_sub
    d = _Drive(inp, mod, p)
    # always a private copy: for one cell or Fortran-ordered input, x.T is already
    # contiguous and ascontiguousarray would return a view the kernel then overwrites
    xt = np.array(x.T, dtype=np.float64, order="C", copy=True)
    if (_kernel is not None) if use_numba is None else use_numba:
        if _kernel is None:
            raise RuntimeError("numba is not available")
        _kernel.integrate_kernel(xt, d.stacked(), _kernel.pack_params(p), h, n_sub)
        return np.ascontiguousarray(xt.T)
    for _ in range(n_sub):
        P0, L0 = _production_loss_t(xt, d, p)
        P1, L1 = _production_loss_t(_exp_step(xt, P0, L0, h), d, p)
        xt = _exp_step(xt, 0.5 * (P0 + P1), 0.5 * (L0 + L1), h)
    return np.ascontiguousarray(xt.T)


def quiescent_state(n: int) -> np.ndarray:
    """A G0-like starting state: hypophosphorylated Rb holding E2F."""
    x = np.zeros((n, NV))
    x[:, BCAT] = 0.1
    x[:, RB] = 2.5
    x[:, RBE2F] = 0.5
    return x


def reset_after_mitosis(x: np.ndarray) -> None:
    """Exit from M: Rb is dephosphorylated, E2F and cyclin E are degraded (in place)."""
    x[:, RB] += x[:, RBP]
    x[:, RBP] = 0.0
    x[:, E2F] *= 0.01
    x[:, CYCE] = 0.0
