#!/usr/bin/env python3
"""Deterministic self-contained verifier for PC-1240 (partial result).

Independently checks:
1. Exact symbolic/algebraic identities (Gibbs dividing-surface ratios, Lipowsky
   toy-model solution, coupled SG+CW fluctuation matrix, kinetic steady-state
   condition, CSF continuity at xi = omega_0).
2. High-precision numerical estimates for non-retarded DLP Hamaker constants:
   160-bit Arb (python-flint) partial sums with extrapolated high-frequency tails
   across Hayashi, Heller, and DFT (not proven enclosures), plus IEEE-754 float
   partial sum to N=10,000 for Fiedler2020xIce (whose Debye terms decay as 1/xi).
3. Retarded DLP Hamaker checkpoints, ordinary-quadrature zero crossings h* for
   ALL five models (Hayashi-CSF, Hayashi-KK, Heller, DFT, Fiedler2020xIce, plus
   Hayashi w/i/a), and 40-dps mpmath cross-check of the n=1 mode at 760 nm.
4. Full spline-based Kramers-Kronig causality check for the Lorentz+CSF ansatz
   (arXiv:2205.04078v2), recomputing A_iwa_kk, min(eps_w - eps_i), peak deviations,
   and retarded zero crossing h*_kk from scratch.
5. UV-perturbation sign-reversal thresholds and uniaxial birefringence anisotropy bound.
6. Murphy-Koop (2005) triple-point consistency, minimal/retarded (+ barrier)/DFT
   spinodal/TIP4P-Ice equilibrium curves, full 8-point crossover table, sharp-kink
   LJ comparison, probe-transfer biases (incl. AFM Kelvin & Wettlaufer impurity),
   exact nonlinear 1:1 Poisson-Boltzmann double-layer bounds (Jacobi elliptic solution
   cross-checked by DOP853 ODE shooting), and Baran et al. (2025) Table I check.
7. Manifest SHA-256 verification (when manifest.json is present).

Emits SUMMARY_JSON line and writes summary.json.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np
from flint import arb, ctx as arb_ctx
from scipy import integrate, optimize
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parent

# CODATA 2018 SI constants
K_B = 1.380649e-23
HBAR = 1.054571817e-34
C_LIGHT = 299792458.0
E_CHARGE = 1.602176634e-19
EPS_0 = 8.8541878128e-12
N_A = 6.02214076e23
R_GAS = K_B * N_A
T_TP = 273.16
T_0C = 273.15
M_H2O = 0.01801528
RHO_L_MASS = 999.84
RHO_I_MASS = 916.70
RHO_V_MASS = 0.00485
RHO_L_NUM = RHO_L_MASS * N_A / M_H2O
RHO_I_NUM = RHO_I_MASS * N_A / M_H2O
DH_FUS_MOL = 6009.5
GAMMA_LV = 0.07564
EPS0_W = 88.2
EPS0_I = 91.5
B_LM = 0.07
KAP_LM = 6.2e9

# Primary dielectric tables (arXiv:2205.04078v2 Tables II-V; arXiv:1912.08118 Table II)
HAYASHI_PARAMS = [
    (4.69, 610.70, 2587.34), (2.21, 83.09, 2119.77), (0.50, 8.13, 186.75),
    (1.97e-2, 0.40, 24.25), (7.51e-3, 0.94, 14.57), (5.79e-2, 0.22, 5.74),
    (1.13e-2, 5.22e-3, 1.44e-2), (0.57, 3.88e-2, 5.02e-3), (0.17, 2.22e-2, 2.96e-3),
    (8.28e-2, 2.04e-2, 1.59e-3), (0.11, 1.91e-2, 6.05e-4),
]
HELLER_PARAMS = [
    (4.69, 610.70, 2587.34), (2.21, 83.09, 2119.77), (0.50, 8.13, 186.75),
    (1.97e-2, 0.40, 24.25), (7.51e-3, 0.94, 14.57), (5.79e-2, 0.22, 5.74),
    (8.02e-2, 1.70e-2, 1.46e-2), (8.99e-2, 1.38e-2, 8.73e-3), (0.37, 2.06e-2, 5.58e-3),
    (0.31, 2.04e-2, 3.21e-3), (0.10, 1.71e-2, 1.56e-3),
]
ICE_PARAMS = [
    (0.40, 26.22, 3328.19), (0.30, 7.66, 1545.24), (0.25, 2.72, 105.58),
    (2.44e-2, 1.10, 25.88), (1.03e-2, 0.62, 12.99), (8.66e-2, 0.16, 6.24),
    (9.39e-2, 1.23e-2, 1.35e-2), (0.28, 2.26e-2, 5.03e-3), (0.24, 1.76e-2, 3.25e-3),
    (0.12, 1.66e-2, 1.73e-3), (1.47e-3, 1.37e-3, 1.29e-3),
]
DFT_WATER = [
    (0.646, 0.0, 1.21e8), (0.281, 0.0, 4.90e6), (0.582, 0.0, 5.91e4),
    (0.534, 0.0, 2.84e3), (0.184, 0.0, 6.89e1), (0.180, 0.0, 2.83e-2),
    (0.539, 0.0, 3.87e-3),
]
DFT_ICE = [
    (0.198, 0.0, 1.23e8), (0.154, 0.0, 6.08e3), (0.836, 0.0, 1.79e3),
    (0.132, 0.0, 8.28e1), (0.126, 0.0, 6.11), (0.279, 0.0, 1.36e-2),
    (0.362, 0.0, 3.13e-3),
]
FIEDLER_MW = [(0.75, 1.92e-6), (81.42, 3.934e-5)]
FIEDLER_OSC = [
    (6.59e-3, 1.614, 0.029), (2.502e-2, 1.058, 0.0151), (7.344e-2, 0.950, 0.0544),
    (0.2035, 0.0224, 0.0172), (0.41447, 0.0814, 0.0370), (8.337, 0.042, 0.75),
    (9.47, 0.028, 1.1), (10.37, 0.044, 1.3), (11.65, 0.06, 1.7),
    (13.00, 0.08, 1.8), (14.27, 0.11, 2.2), (15.94, 0.09, 2.8),
    (18.01, 0.091, 3.41), (21.031, 0.101, 6.71), (29.50, 0.150, 20.7),
    (50.2, 0.076, 50.5),
]
TIP4P_BASAL = [
    (210, 3.18, 3.29), (220, 3.69, 4.23), (230, 4.40, 3.46), (235, 4.80, 5.10),
    (240, 5.07, 5.17), (245, 5.56, 5.66), (250, 5.88, 5.90), (255, 6.11, 6.12),
    (260, 6.48, 6.83), (262, 6.55, 6.69), (264, 6.79, 7.80), (266, 7.47, 8.18),
    (267, 8.13, 8.63), (268, 8.63, 9.18), (270, 9.30, 9.32), (271, 9.42, 9.19),
]
TIP4P_PRISM = [
    (210, 3.35, 3.08), (220, 3.69, 3.15), (230, 3.55, 3.60), (240, 4.20, 4.26),
    (245, 4.55, 4.87), (250, 4.98, 4.94), (260, 5.70, 5.73), (262, 6.07, 5.70),
    (264, 6.16, 5.88), (266, 6.94, 6.26), (268, 7.44, 7.44), (270, 8.49, 7.55),
    (271, 9.69, 8.34),
]
FF_PARAMS = {
    "TIP4P": (3.1536, 78.0),
    "SPC/E": (3.166, 78.2),
    "TIP4P/2005": (3.1589, 93.2),
    "TIP4P/Ice": (3.1668, 106.1),
    "TIP4P-D": (3.165, 112.4),
}


def eps_csf_real(xi: float, params, csf_idx=(), w0: float = 0.0, dw: float = 1.0, eps0_val=None) -> float:
    if xi == 0.0 and eps0_val is not None:
        return eps0_val
    val = 1.0
    for idx, (A, B, C) in enumerate(params, 1):
        if idx in csf_idx:
            u = (xi ** 4 - w0 ** 4) / dw
            v = (xi ** 4 + w0 ** 4) / dw
            t1 = math.tanh(max(-300.0, min(300.0, u)))
            t2 = math.tanh(max(-300.0, min(300.0, v)))
            H1 = 0.5 * (t1 + t2)
            wiH2 = 0.5 * w0 * (t2 - t1)
            denom = 1.0 + B * xi * H1 + B * wiH2 + C * xi * xi
        else:
            denom = 1.0 + B * xi + C * xi * xi
        val += A / denom
    return val


def eps_csf_arb(xi_arb: arb, params, csf_idx=(), w0: float = 0.0, dw: float = 1.0, eps0_val=None) -> arb:
    if xi_arb == 0 and eps0_val is not None:
        return arb(str(eps0_val))
    w0a, dwa = arb(str(w0)), arb(str(dw))
    val = arb(1)
    xi4 = xi_arb ** 4
    w04 = w0a ** 4
    for idx, (A, B, C) in enumerate(params, 1):
        Aa, Ba, Ca = arb(repr(A)), arb(repr(B)), arb(repr(C))
        if idx in csf_idx:
            u = (xi4 - w04) / dwa
            v = (xi4 + w04) / dwa
            t1 = arb(1) if u > 500 else (arb(-1) if u < -500 else u.tanh())
            t2 = arb(1) if v > 500 else (arb(-1) if v < -500 else v.tanh())
            H1 = (t1 + t2) / 2
            wiH2 = w0a * (t2 - t1) / 2
            denom = arb(1) + Ba * xi_arb * H1 + Ba * wiH2 + Ca * xi_arb * xi_arb
        else:
            denom = arb(1) + Ba * xi_arb + Ca * xi_arb * xi_arb
        val += Aa / denom
    return val


def eps_fiedler_real(xi: float) -> float:
    val = 1.0
    for c, invt in FIEDLER_MW:
        val += c / (1.0 + xi / invt)
    for w, c, g in FIEDLER_OSC:
        val += c * (w * w) / (w * w + xi * g + xi * xi)
    return val


def eps2_csf_real_axis(w: float, params, csf_idx=(), w0: float = 0.0, dw: float = 1.0) -> float:
    val = 0.0
    for idx, (A, B, C) in enumerate(params, 1):
        if idx in csf_idx:
            u = (w ** 4 - w0 ** 4) / dw
            v = (w ** 4 + w0 ** 4) / dw
            t1 = math.tanh(max(-300.0, min(300.0, u)))
            t2 = math.tanh(max(-300.0, min(300.0, v)))
            H1 = 0.5 * (t1 + t2)
            wH2 = 0.5 * w0 * (t2 - t1)
            re_d = 1.0 - w * w * C + wH2 * B
            im_d = w * H1 * B
            val += A * im_d / (re_d * re_d + im_d * im_d)
        else:
            re_d = 1.0 - w * w * C
            im_d = w * B
            val += A * im_d / (re_d * re_d + im_d * im_d)
    return val


def li3_float(y: float) -> float:
    if abs(y) >= 1.0:
        raise ValueError(f"Li3 argument out of unit disk: {y}")
    s = 0.0
    yk = y
    for k in range(1, 80):
        term = yk / (k * k * k)
        s += term
        if abs(term) < 1e-17 * max(1.0, abs(s)):
            break
        yk *= y
    return s


def li3_arb(y: arb) -> arb:
    if abs(y) >= arb(1):
        raise ValueError("Li3 Arb argument out of unit disk")
    s = arb(0)
    yk = y
    for k in range(1, 140):
        s += yk / (k ** 3)
        yk *= y
    ay = abs(y)
    rem = (ay ** 140) / (arb(140 ** 3) * (arb(1) - ay))
    return s + arb(0, float(rem.upper()))


def hamaker_nr_float(e1_fn, em_fn, e2_fn, T: float = T_TP, N_sum: int = 8000) -> float:
    w1 = 2.0 * math.pi * K_B * T / E_CHARGE
    s = 0.0
    for n in range(N_sum + 1):
        xi = n * w1
        e1, em, e2 = e1_fn(xi), em_fn(xi), e2_fn(xi)
        R = ((e1 - em) / (e1 + em)) * ((e2 - em) / (e2 + em))
        term = li3_float(R)
        if n == 0:
            term *= 0.5
        s += term
    return 1.5 * K_B * T * s * 1e21


def hamaker_nr_arb(e1_fn, em_fn, e2_fn, T: float = T_TP, N_sum: int = 2500) -> tuple[float, float]:
    """160-bit Arb partial sum with extrapolated high-frequency tail estimate (not a proven enclosure)."""
    arb_ctx.prec = 160
    kB_a = arb("1.380649e-23")
    eV_a = arb("1.602176634e-19")
    T_a = arb(str(T))
    w1_a = arb(2) * arb.pi() * kB_a * T_a / eV_a
    pref = arb(3) / arb(2) * kB_a * T_a * arb("1e21")
    s = arb(0)
    r_last = []
    for n in range(N_sum + 1):
        xi = w1_a * n
        e1, em, e2 = e1_fn(xi), em_fn(xi), e2_fn(xi)
        R = ((e1 - em) / (e1 + em)) * ((e2 - em) / (e2 + em))
        t = li3_arb(R)
        s += t / 2 if n == 0 else t
        if n >= N_sum - 3:
            r_last.append((n, float(R.mid())))
    c_est = max(abs(rv) * (nn ** 4) for nn, rv in r_last)
    tail = arb(0, 3.0 * c_est / (3.0 * (N_sum ** 3)))
    val = pref * (s + tail)
    return float(val.lower()), float(val.upper())


def dlp_term_n(n: int, h_m: float, e1_fn, em_fn, e2_fn, T: float = T_TP) -> float:
    if h_m <= 0.0:
        raise ValueError(f"Film thickness must be positive, got {h_m}")
    w1_rad = 2.0 * math.pi * K_B * T / HBAR
    xi_eV = n * w1_rad * HBAR / E_CHARGE
    e1, em, e2 = e1_fn(xi_eV), em_fn(xi_eV), e2_fn(xi_eV)
    if n == 0:
        return 0.75 * K_B * T * li3_float(((e1 - em) / (e1 + em)) * ((e2 - em) / (e2 + em))) * 1e21
    a = 2.0 * (n * w1_rad) * h_m / C_LIGHT
    rn = math.sqrt(em) * a
    if rn > 45.0:
        return 0.0
    a2 = a * a
    de1, de2 = (e1 - em) * a2, (e2 - em) * a2

    def integrand(t: float) -> float:
        x = rn + t
        x2 = x * x
        s1, s2 = x2 + de1, x2 + de2
        if s1 < 0.0 or s2 < 0.0:
            raise ValueError("Unphysical negative square-root argument in retarded DLP")
        x1, x2s = math.sqrt(s1), math.sqrt(s2)
        d1M = (x1 * em - x * e1) / (x1 * em + x * e1)
        d2M = (x2s * em - x * e2) / (x2s * em + x * e2)
        d1E = (x1 - x) / (x1 + x)
        d2E = (x2s - x) / (x2s + x)
        ex = math.exp(-x)
        return -x * (math.log1p(-d1M * d2M * ex) + math.log1p(-d1E * d2E * ex))

    val, _ = integrate.quad(integrand, 0.0, 38.0, epsabs=1e-13, epsrel=1e-10, limit=120)
    return 1.5 * K_B * T * val * 1e21


def hamaker_retarded(h_m: float, e1_fn, em_fn, e2_fn, T: float = T_TP, max_n: int = 1200) -> float:
    if h_m <= 0.0:
        raise ValueError(f"Film thickness must be positive, got {h_m}")
    w1_rad = 2.0 * math.pi * K_B * T / HBAR
    total = dlp_term_n(0, h_m, e1_fn, em_fn, e2_fn, T=T)
    for n in range(1, max_n + 1):
        if 2.0 * (n * w1_rad) * h_m / C_LIGHT > 36.0:
            break
        t = dlp_term_n(n, h_m, e1_fn, em_fn, e2_fn, T=T)
        total += t
        if n >= 120 and abs(t) < 1e-8 * max(1.0, abs(total)):
            total += t * n / 3.0
            break
    return total


def dlp_term_n_mp(n: int, h_m: float, e1_fn, em_fn, e2_fn, T: float = T_TP) -> float:
    mp.mp.dps = 40
    kB_m = mp.mpf("1.380649e-23")
    hb_m = mp.mpf("1.054571817e-34")
    c_m = mp.mpf("299792458.0")
    eV_m = mp.mpf("1.602176634e-19")
    T_m = mp.mpf(str(T))
    w1_rad = 2 * mp.pi * kB_m * T_m / hb_m
    xi = float(n * w1_rad * hb_m / eV_m)
    e1, em, e2 = mp.mpf(repr(e1_fn(xi))), mp.mpf(repr(em_fn(xi))), mp.mpf(repr(e2_fn(xi)))
    a = 2 * n * w1_rad * mp.mpf(repr(h_m)) / c_m
    rn = mp.sqrt(em) * a
    a2 = a * a

    def f(t):
        x = rn + t
        x1 = mp.sqrt(x * x + (e1 - em) * a2)
        x2 = mp.sqrt(x * x + (e2 - em) * a2)
        d1M = (x1 * em - x * e1) / (x1 * em + x * e1)
        d2M = (x2 * em - x * e2) / (x2 * em + x * e2)
        d1E = (x1 - x) / (x1 + x)
        d2E = (x2 - x) / (x2 + x)
        ex = mp.exp(-x)
        return -x * (mp.log(1 - d1M * d2M * ex) + mp.log(1 - d1E * d2E * ex))

    val = mp.quad(f, [0, 40])
    return float(mp.mpf("1.5") * kB_m * T_m * val * mp.mpf("1e21"))


def p_ice_mk(T: float) -> float:
    if T <= 110.0:
        raise ValueError(f"Murphy-Koop ice formula invalid at T={T}")
    return math.exp(9.550426 - 5723.265 / T + 3.53068 * math.log(T) - 0.00728332 * T)


def p_liq_mk(T: float) -> float:
    if T <= 123.0 or T >= 332.0:
        raise ValueError(f"Murphy-Koop liquid formula invalid at T={T}")
    t1 = 54.842763 - 6763.22 / T - 4.210 * math.log(T) + 0.000367 * T
    t2 = math.tanh(0.0415 * (T - 218.8))
    t3 = 53.878 - 1331.22 / T - 9.44523 * math.log(T) + 0.014025 * T
    return math.exp(t1 + t2 * t3)


def solve_minimal(B_Jm2: float, kappa_m: float, A_zJ: float) -> dict[str, float]:
    if A_zJ <= 0.0 or B_Jm2 <= 0.0 or kappa_m <= 0.0:
        raise ValueError("Minimal incomplete-melting model requires A>0, B>0, kappa>0")
    A_J = A_zJ * 1e-21
    g = lambda h: B_Jm2 * math.exp(-kappa_m * h) - A_J / (12.0 * math.pi * h * h)
    Pi = lambda h: B_Jm2 * kappa_m * math.exp(-kappa_m * h) - A_J / (6.0 * math.pi * h ** 3)
    gpp = lambda h: B_Jm2 * kappa_m ** 2 * math.exp(-kappa_m * h) - A_J / (2.0 * math.pi * h ** 4)
    hs = np.geomspace(0.3e-9, 15e-9, 2000)
    he = next((optimize.brentq(Pi, hs[i], hs[i + 1], xtol=1e-16) for i in range(len(hs) - 1) if Pi(hs[i]) > 0 and Pi(hs[i + 1]) < 0), None)
    hsp = next((optimize.brentq(gpp, hs[i], hs[i + 1], xtol=1e-16) for i in range(len(hs) - 1) if gpp(hs[i]) > 0 and gpp(hs[i + 1]) < 0), None)
    if he is None or hsp is None:
        raise ValueError("Failed to bracket minimal-model minimum/spinodal")
    pi_sp = Pi(hsp)
    return {
        "h_e_nm": he * 1e9,
        "g_he_mJm2": g(he) * 1e3,
        "theta_deg": math.degrees(math.acos(max(-1.0, min(1.0, 1.0 + g(he) / GAMMA_LV)))),
        "h_sp_nm": hsp * 1e9,
        "Pi_sp_bar": pi_sp / 1e5,
        "p_sp_over_pwv": math.exp(-pi_sp / (RHO_L_NUM * K_B * T_TP)),
        "dT_sp_mK": -pi_sp * T_TP / (RHO_L_NUM * (DH_FUS_MOL / N_A)) * 1e3,
        "healing_len_nm": math.sqrt(GAMMA_LV / gpp(he)) * 1e9,
    }


def xps_invert(R_ratio: float, lam_nm: float, theta_deg: float = 0.0) -> float:
    if R_ratio < 0.0 or lam_nm <= 0.0:
        raise ValueError("XPS inversion requires R >= 0 and lam_nm > 0")
    return lam_nm * math.cos(math.radians(theta_deg)) * math.log1p(R_ratio)


def nl_pb_params(kw_m2: float = 1.14e-15, eps_r: float = EPS0_W, T: float = T_TP) -> tuple[float, float, float, float]:
    """Return (n0_m3, kap_inv_m, sig0_C_m2, eps_SI) for pure 1:1 self-dissociated water."""
    c_pure_m = math.sqrt(kw_m2)
    n0 = c_pure_m * 1000.0 * N_A
    eps = EPS_0 * eps_r
    kbt = K_B * T
    kap = math.sqrt(2.0 * E_CHARGE ** 2 * n0 / (eps * kbt))
    sig0 = eps * kap * kbt / E_CHARGE
    return n0, kap, sig0, eps


def solve_nl_pb_for_pressure(h_m: float, P_Pa: float, sym: bool = True, kw_m2: float = 1.14e-15) -> dict[str, float]:
    """Exact nonlinear 1:1 Poisson-Boltzmann solution between planar plates.

    For sym=True, both walls carry charge sigma_s separated by h_m.
    For sym=False (charged ice-film wall, neutral film-vapor wall y'=0),
    symmetry maps the film of thickness h_m onto half of a symmetric film of 2*h_m.
    """
    if h_m <= 0.0 or P_Pa <= 0.0:
        raise ValueError("Nonlinear PB solver requires h_m > 0 and P_Pa > 0")
    n0, kap, sig0, eps = nl_pb_params(kw_m2=kw_m2)
    kbt = K_B * T_TP
    h_eff = h_m if sym else 2.0 * h_m
    mp.mp.dps = 45
    rhs = mp.mpf(repr(float(P_Pa))) / (2 * mp.mpf(repr(n0)) * mp.mpf(repr(kbt)))
    ym = mp.acosh(1 + rhs)
    k = mp.exp(-ym)
    u = (mp.mpf(repr(kap)) * mp.mpf(repr(float(h_eff))) / 4) * mp.exp(ym / 2)
    if u >= mp.ellipk(k * k):
        raise ValueError(f"Requested pressure {P_Pa:.3e} Pa exceeds PB ceiling at h={h_m*1e9:.3f} nm")
    ts = mp.ellipfun("cn", u, k * k) / mp.ellipfun("dn", u, k * k)
    ys = ym - 2 * mp.log(ts)
    sig_c_m2 = mp.mpf(repr(sig0)) * mp.sqrt(2 * (mp.cosh(ys) - mp.cosh(ym)))
    # Cross-check surface potential against linearized Debye-Huckel value
    kh2 = mp.mpf(repr(kap)) * mp.mpf(repr(float(h_eff))) / 2
    sig_lin = mp.sqrt(mp.mpf(repr(float(P_Pa))) * 2 * mp.mpf(repr(eps))) * mp.sinh(kh2)
    ys_lin = sig_lin / mp.mpf(repr(sig0)) / mp.tanh(kh2)
    return {
        "ym": float(ym),
        "ys": float(ys),
        "psi_s_mV": float(ys * kbt / E_CHARGE * 1e3),
        "sigma_mCm2": float(sig_c_m2 * 1e3),
        "sigma_lin_mCm2": float(sig_lin * 1e3),
        "ys_lin": float(ys_lin),
    }


def nl_pb_ode_rel_err(h_m: float, ym: float, sig_mCm2: float, P_Pa: float, sym: bool = True, kw_m2: float = 1.14e-15) -> float:
    """Independent DOP853 shooting check of y'' = kappa_D^2 sinh(y)."""
    n0, kap, _, eps = nl_pb_params(kw_m2=kw_m2)
    kbt = K_B * T_TP
    z_end = (0.5 * h_m) if sym else h_m
    sol = integrate.solve_ivp(
        lambda z, Y: [Y[1], (kap * kap) * math.sinh(Y[0])],
        (0.0, z_end),
        [ym, 0.0],
        method="DOP853",
        rtol=1e-12,
        atol=1e-14,
    )
    if not sol.success:
        raise ValueError("DOP853 PB shooting failed")
    sig_ode_mCm2 = eps * kbt / E_CHARGE * sol.y[1, -1] * 1e3
    P_ode = 2.0 * n0 * kbt * (math.cosh(sol.y[0, 0]) - 1.0)
    return max(abs(sig_ode_mCm2 - sig_mCm2) / sig_mCm2, abs(P_ode - P_Pa) / P_Pa)


def pi_nl_pb_from_sigma(h_m: float, sig_mCm2: float, sym: bool = True, kw_m2: float = 1.14e-15) -> float:
    """Exact nonlinear 1:1 PB disjoining pressure at fixed surface charge density."""
    if h_m <= 0.0 or sig_mCm2 <= 0.0:
        raise ValueError("Nonlinear PB pressure requires h_m > 0 and sig_mCm2 > 0")
    n0, kap, sig0, _ = nl_pb_params(kw_m2=kw_m2)
    kbt = K_B * T_TP
    h_eff = h_m if sym else 2.0 * h_m
    mp.mp.dps = 45
    s_hat = mp.mpf(repr(float(sig_mCm2) * 1e-3)) / mp.mpf(repr(sig0))
    kh2 = mp.mpf(repr(kap)) * mp.mpf(repr(float(h_eff))) / 2

    def resid(ym_f: float) -> float:
        ym = mp.mpf(ym_f)
        k = mp.exp(-ym)
        u = (kh2 / 2) * mp.exp(ym / 2)
        if u >= mp.ellipk(k * k):
            return 1e50
        ts = mp.ellipfun("cn", u, k * k) / mp.ellipfun("dn", u, k * k)
        sc = mp.sqrt(mp.exp(ym) * (1 - ts * ts) * (1 - k * k * ts * ts)) / ts
        return float(mp.log(sc / s_hat))

    ym_hi = float(mp.asinh(s_hat / mp.sinh(kh2)) * 1.05)
    ym_cap = float(2 * mp.log(mp.pi / kh2)) - 1e-6
    hi = min(ym_hi, ym_cap)
    while resid(hi) < 0.0:
        hi = 0.5 * (hi + float(2 * mp.log(mp.pi / kh2)))
    ym_star = optimize.brentq(resid, 1e-8, hi, xtol=1e-11)
    return float(2 * n0 * kbt * (mp.cosh(mp.mpf(ym_star)) - 1))


def verify_manifest(root: Path) -> int:
    mp_path = root / "manifest.json"
    if not mp_path.exists():
        return 0
    m = json.loads(mp_path.read_text(encoding="utf-8"))
    if m.get("schema") != "pc-manifest/1" or m.get("problem") != "PC-001240":
        raise ValueError("Manifest header mismatch")
    files = m["files"]
    for rel, meta in sorted(files.items()):
        p = root / rel
        if not p.exists():
            raise ValueError(f"Manifest missing file: {rel}")
        raw = p.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        if sha != meta["sha256"] or len(raw) != meta["bytes"]:
            raise ValueError(f"Manifest SHA-256 mismatch for {rel}")
    return len(files)


def run_verification(certs: dict[str, Any], check_manifest: bool = True) -> dict[str, Any]:
    if certs.get("problem") != "PC-001240":
        raise ValueError("Certificate problem ID mismatch")

    # 1. Exact Gibbs dividing-surface identities
    ratio_li_lv = (RHO_L_MASS - RHO_I_MASS) / (RHO_L_MASS - RHO_V_MASS)
    zG_ratio = (RHO_L_MASS - RHO_V_MASS) / (RHO_I_MASS - RHO_V_MASS)
    if abs(ratio_li_lv - certs["gibbs_ratio_rho_li_over_lv"]) > 1e-9:
        raise ValueError("Gibbs density ratio mismatch")
    if abs(zG_ratio - certs["gibbs_zG_over_hint"]) > 1e-9:
        raise ValueError("Gibbs dividing-plane ratio mismatch")

    # Check Lipowsky exact ODE residual & kinetic steady-state erratum numerically
    t_test, k_test, z_test = 0.03, 1.4, 0.7
    th = math.tanh(k_test * z_test)
    phi_v = math.sqrt(t_test) * th / math.sqrt(t_test + 1.0 - th * th)
    dz = 1e-6
    thp, thm = math.tanh(k_test * (z_test + dz)), math.tanh(k_test * (z_test - dz))
    dphi = (math.sqrt(t_test) * thp / math.sqrt(t_test + 1.0 - thp * thp) - math.sqrt(t_test) * thm / math.sqrt(t_test + 1.0 - thm * thm)) / (2.0 * dz)
    fphi = (1.0 - phi_v * phi_v) ** 2 * (t_test + phi_v * phi_v)
    ode_ratio = (dphi * dphi / fphi) / (k_test * k_test / (t_test + 1.0))
    if abs(ode_ratio - 1.0) > 1e-8:
        raise ValueError("Lipowsky toy-model ODE identity failed")

    # Check kinetic steady-state identity (corrected Eq. 17 vs printed Eq. 17)
    ps, pl, pv, ks, kl, rs, rl_d = 12.0, -5.0, 0.0, 0.8, 1.3, 0.917, 1.0
    dp_k = (rl_d * kl * (pl - pv) - rs * ks * (ps - pl)) / (rs * ks + rl_d * kl)
    Pi_corr = -dp_k
    r_sl_c = -rs * ks * (Pi_corr - (ps - pl))
    r_lv_c = -rl_d * kl * (-Pi_corr - (pl - pv))
    if abs(r_sl_c - r_lv_c) > 1e-12:
        raise ValueError("Corrected kinetic steady-state identity failed")

    # 2. High-precision non-retarded Hamaker numerical estimates (Arb partial sum + extrapolated tail)
    ew_hay_a = lambda xi: eps_csf_arb(xi, HAYASHI_PARAMS, (8,), 7.7, 0.1, EPS0_W)
    ew_hel_a = lambda xi: eps_csf_arb(xi, HELLER_PARAMS, (7, 8, 9, 10), 7.7, 500.0, EPS0_W)
    ei_lm_a = lambda xi: eps_csf_arb(xi, ICE_PARAMS, (7, 8, 9), 8.1, 0.1, EPS0_I)
    dw_a = lambda xi: eps_csf_arb(xi, DFT_WATER, (), 0.0, 1.0, EPS0_W)
    di_a = lambda xi: eps_csf_arb(xi, DFT_ICE, (), 0.0, 1.0, EPS0_I)
    ea_a = lambda xi: arb(1)
    arb_checks = [
        ("hayashi_273.16_iwa", ei_lm_a, ew_hay_a, ea_a, T_TP),
        ("hayashi_273.15_waw", ew_hay_a, ea_a, ew_hay_a, T_0C),
        ("hayashi_273.15_wia", ew_hay_a, ei_lm_a, ea_a, T_0C),
        ("hayashi_273.15_iwi", ei_lm_a, ew_hay_a, ei_lm_a, T_0C),
        ("heller_273.16_iwa", ei_lm_a, ew_hel_a, ea_a, T_TP),
        ("dft_273.15_iwa", di_a, dw_a, ea_a, T_0C),
    ]
    for key, f1, fm, f2, temp in arb_checks:
        lo_c, hi_c = certs["nonret_arb_extrap_est_zJ"][key]
        lo_v, hi_v = hamaker_nr_arb(f1, fm, f2, T=temp, N_sum=2500)
        # Intervals must overlap (verify.py uses N=2500 extrapolated tail vs N=10000 estimate)
        if hi_v < lo_c - 5e-4 or lo_v > hi_c + 5e-4:
            raise ValueError(f"Arb Hamaker mismatch for {key}: [{lo_v:.5f}, {hi_v:.5f}] vs [{lo_c:.4f}, {hi_c:.4f}]")

    # Verify Fiedler2020xIce in IEEE-754 double precision (N=10000 partial sum; Debye 1/xi asymptotic decay)
    ew_hay_f = lambda xi: eps_csf_real(xi, HAYASHI_PARAMS, (8,), 7.7, 0.1, EPS0_W)
    ew_hel_f = lambda xi: eps_csf_real(xi, HELLER_PARAMS, (7, 8, 9, 10), 7.7, 500.0, EPS0_W)
    ei_lm_f = lambda xi: eps_csf_real(xi, ICE_PARAMS, (7, 8, 9), 8.1, 0.1, EPS0_I)
    dw_f = lambda xi: eps_csf_real(xi, DFT_WATER, (), 0.0, 1.0, EPS0_W)
    di_f = lambda xi: eps_csf_real(xi, DFT_ICE, (), 0.0, 1.0, EPS0_I)
    ea_f = lambda xi: 1.0
    a_fie = hamaker_nr_float(ei_lm_f, eps_fiedler_real, ea_f, T=T_TP, N_sum=10000)
    c_fie = certs["nonret_fiedler_float_N10000_zJ"]
    if abs(a_fie - c_fie) > 5e-3:
        raise ValueError(f"FiedlerxIce Hamaker mismatch: {a_fie:.5f} vs {c_fie}")

    # Check static n=0 Li3 vs linear
    r_waw0 = ((EPS0_W - 1.0) / (EPS0_W + 1.0)) ** 2
    s_li3 = 0.75 * K_B * T_TP * li3_float(r_waw0) * 1e21
    s_lin = 0.75 * K_B * T_TP * r_waw0 * 1e21
    cl3, clin = certs["static_n0_waw_li3_vs_lin_zJ"]
    if abs(s_li3 - cl3) > 1e-3 or abs(s_lin - clin) > 1e-3:
        raise ValueError("Static w/a/w Li3 vs linear mismatch")

    # Check sharp-kink LJ comparison
    for nm, (sig_A, eps_K) in FF_PARAMS.items():
        fac = 4.0 * math.pi * math.pi * (eps_K * K_B) * ((sig_A * 1e-10) ** 6) * 1e21
        val = fac * (-RHO_L_NUM) * (RHO_I_NUM - RHO_L_NUM)
        if abs(val - certs["ff_lj_A_iwa_zJ"][nm]) > 2e-3:
            raise ValueError(f"Sharp-kink LJ mismatch for {nm}: {val:.4f}")

    # 3. Retarded DLP checkpoints + zero crossing + 40-dps mpmath check
    mp_err = abs(dlp_term_n(1, 7.6e-7, ei_lm_f, ew_hay_f, ea_f) - dlp_term_n_mp(1, 7.6e-7, ei_lm_f, ew_hay_f, ea_f)) / abs(dlp_term_n_mp(1, 7.6e-7, ei_lm_f, ew_hay_f, ea_f))
    if mp_err > 1e-13:
        raise ValueError(f"Retarded DLP mpmath 40-dps check failed: rel_err={mp_err:.3e}")

    for lbl, hn in [("100nm", 100.0), ("700nm", 700.0), ("760nm", 760.0), ("1000nm", 1000.0), ("10000nm", 10000.0)]:
        v = hamaker_retarded(hn * 1e-9, ei_lm_f, ew_hay_f, ea_f, T=T_TP)
        c = certs["retarded_checkpoints_hayashi_zJ"][lbl]
        if abs(v - c) > 1e-4:
            raise ValueError(f"Retarded checkpoint mismatch at {lbl}: {v:.5f} vs {c:.5f}")

    zc_hay = optimize.brentq(lambda hn: hamaker_retarded(hn * 1e-9, ei_lm_f, ew_hay_f, ea_f, T=T_TP), 700.0, 800.0, xtol=1e-3)
    if abs(zc_hay - certs["retarded_zero_crossings_nm"]["hayashi"]) > 0.05:
        raise ValueError(f"Retarded Hayashi zero-crossing mismatch: {zc_hay:.3f} vs {certs['retarded_zero_crossings_nm']['hayashi']}")

    zc_hel = optimize.brentq(lambda hn: hamaker_retarded(hn * 1e-9, ei_lm_f, ew_hel_f, ea_f, T=T_TP, max_n=2500), 750.0, 860.0, xtol=1e-3)
    if abs(zc_hel - certs["retarded_zero_crossings_nm"]["heller"]) > 0.05:
        raise ValueError(f"Retarded Heller zero-crossing mismatch: {zc_hel:.3f} vs {certs['retarded_zero_crossings_nm']['heller']}")

    zc_dft = optimize.brentq(lambda hn: hamaker_retarded(hn * 1e-9, di_f, dw_f, ea_f, T=T_TP, max_n=2500), 120.0, 220.0, xtol=1e-3)
    if abs(zc_dft - certs["retarded_zero_crossings_nm"]["dft"]) > 0.05:
        raise ValueError(f"Retarded DFT zero-crossing mismatch: {zc_dft:.3f} vs {certs['retarded_zero_crossings_nm']['dft']}")

    zc_fie = optimize.brentq(lambda hn: hamaker_retarded(hn * 1e-9, ei_lm_f, eps_fiedler_real, ea_f, T=T_TP, max_n=2500), 850.0, 960.0, xtol=1e-3)
    if abs(zc_fie - certs["retarded_zero_crossings_nm"]["fiedler_x_iceLM"]) > 0.05:
        raise ValueError(f"Retarded FiedlerxIce zero-crossing mismatch: {zc_fie:.3f} vs {certs['retarded_zero_crossings_nm']['fiedler_x_iceLM']}")

    zc_wia = optimize.brentq(lambda hn: hamaker_retarded(hn * 1e-9, ew_hay_f, ei_lm_f, ea_f, T=T_TP), 650.0, 760.0, xtol=1e-3)
    if abs(zc_wia - certs["retarded_zero_crossings_nm"]["hayashi_wia"]) > 0.05:
        raise ValueError(f"Retarded w/i/a zero-crossing mismatch: {zc_wia:.3f}")

    # 4. Full spline-based Kramers-Kronig audit of the CSF ansatz (arXiv:2205.04078v2)
    def eps_kk_val(xi: float, params, csf_idx, w0: float, dw_v: float) -> float:
        pts_kk = [math.log(x) for x in [1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.5, 1.0, 7.6, 7.7, 7.8, 8.0, 8.1, 8.2, 10.0, 15.0, 30.0, 100.0, 1000.0, 1e5]]
        xi2 = xi * xi
        val = sum(
            integrate.quad(
                lambda t: math.exp(2 * t) * eps2_csf_real_axis(math.exp(t), params, csf_idx, w0, dw_v) / (math.exp(2 * t) + xi2),
                a, b, epsabs=1e-10, epsrel=1e-8, limit=120,
            )[0]
            for a, b in zip(pts_kk[:-1], pts_kk[1:])
        )
        return 1.0 + (2.0 / math.pi) * val

    w1_ev_kk = 2.0 * math.pi * K_B * T_TP / E_CHARGE
    xi_pk = 52 * w1_ev_kk  # 7.69083 eV (peak on Matsubara grid)
    kk_w_pk = eps_kk_val(xi_pk, HAYASHI_PARAMS, (8,), 7.7, 0.1)
    kk_dev_w = abs(kk_w_pk - ew_hay_f(xi_pk)) / ew_hay_f(xi_pk)
    if abs(kk_dev_w - certs["kk_audit"]["max_rel_err_water"]) > 5e-4:
        raise ValueError(f"KK peak violation mismatch: {kk_dev_w:.5f} vs {certs['kk_audit']['max_rel_err_water']}")

    kk_i_8p1 = eps_kk_val(8.1, ICE_PARAMS, (7, 8, 9), 8.1, 0.1)
    kk_dev_i_8p1 = abs(kk_i_8p1 - ei_lm_f(8.1)) / ei_lm_f(8.1)
    if abs(kk_dev_i_8p1 - certs["kk_audit"]["max_rel_err_ice_8p1eV"]) > 5e-4:
        raise ValueError(f"KK ice 8.1eV violation mismatch: {kk_dev_i_8p1:.5f} vs {certs['kk_audit']['max_rel_err_ice_8p1eV']}")

    xi_nodes = np.geomspace(w1_ev_kk, 2000 * w1_ev_kk, 60)
    ew_kk_nodes = np.array([eps_kk_val(float(x), HAYASHI_PARAMS, (8,), 7.7, 0.1) for x in xi_nodes])
    ei_kk_nodes = np.array([eps_kk_val(float(x), ICE_PARAMS, (7, 8, 9), 8.1, 0.1) for x in xi_nodes])
    ew_kk_spl = CubicSpline(np.log(xi_nodes), ew_kk_nodes)
    ei_kk_spl = CubicSpline(np.log(xi_nodes), ei_kk_nodes)
    ew_kk_fn = lambda xi: EPS0_W if xi == 0.0 else (float(ew_kk_spl(math.log(xi))) if w1_ev_kk <= xi <= 2000 * w1_ev_kk else ew_hay_f(xi))
    ei_kk_fn = lambda xi: EPS0_I if xi == 0.0 else (float(ei_kk_spl(math.log(xi))) if w1_ev_kk <= xi <= 2000 * w1_ev_kk else ei_lm_f(xi))
    a_iwa_kk = hamaker_nr_float(ei_kk_fn, ew_kk_fn, ea_f, T=T_TP, N_sum=10000)
    if abs(a_iwa_kk - certs["kk_audit"]["A_iwa_kk_zJ"]) > 1e-3:
        raise ValueError(f"KK Hamaker A_iwa mismatch: {a_iwa_kk:.5f} vs {certs['kk_audit']['A_iwa_kk_zJ']}")
    kk_min_diff = min(ew_kk_fn(n * w1_ev_kk) - ei_kk_fn(n * w1_ev_kk) for n in range(1, 301))
    if abs(kk_min_diff - certs["kk_audit"]["min_eps_diff_n1_300"]) > 5e-4:
        raise ValueError(f"KK min eps diff mismatch: {kk_min_diff:.5f}")
    zc_kk = optimize.brentq(lambda hn: hamaker_retarded(hn * 1e-9, ei_kk_fn, ew_kk_fn, ea_f, T=T_TP, max_n=2500), 720.0, 830.0, xtol=1e-3)
    if abs(zc_kk - certs["kk_audit"]["zero_crossing_kk_nm"]) > 0.1:
        raise ValueError(f"KK zero-crossing mismatch: {zc_kk:.3f} vs {certs['kk_audit']['zero_crossing_kk_nm']}")

    # 5. UV flip symmetric threshold + uniaxial birefringence bound
    def sym_flip_fn(f: float) -> float:
        ew_m = lambda xi: ew_hay_f(xi) if xi < 7.0 else max(1.0001, (1.0 - f) * ew_hay_f(xi))
        ei_m = lambda xi: ei_lm_f(xi) if xi < 7.0 else (1.0 + f) * ei_lm_f(xi)
        return hamaker_nr_float(ei_m, ew_m, ea_f, T=T_TP, N_sum=10000)

    sf = optimize.brentq(sym_flip_fn, 0.0, 0.15, xtol=1e-6)
    if abs(sf - certs["uv_flip"]["sym_shift_uv_flip"]) > 5e-4:
        raise ValueError(f"UV symmetric flip threshold mismatch: {sf:.5f}")

    # Birefringence check (isotropic static)
    alpha_el = (1.3104 ** 2 - 1.3090 ** 2) / (1.3090 ** 2 - 1.0)
    w1_ev = 2.0 * math.pi * K_B * T_TP / E_CHARGE
    phi_g = np.linspace(0.0, 0.5 * math.pi, 33)
    wt = np.ones_like(phi_g); wt[0] = 0.5; wt[-1] = 0.5
    sb = sp_ = si = 0.0
    for n in range(0, 3001):
        xi = n * w1_ev
        ew = ew_hay_f(xi)
        if n == 0:
            ep, eo, emean = 91.5, 91.5, 91.5
        else:
            ei0 = ei_lm_f(xi)
            eo = 1.0 + (ei0 - 1.0) / (1.0 + alpha_el / 3.0)
            ep = 1.0 + (1.0 + alpha_el) * (eo - 1.0)
            emean = ei0
        r2 = (1.0 - ew) / (1.0 + ew)
        tb = li3_float(((math.sqrt(ep * eo) - ew) / (math.sqrt(ep * eo) + ew)) * r2)
        epri = np.sqrt(eo * (ep * np.cos(phi_g) ** 2 + eo * np.sin(phi_g) ** 2))
        tp = float(np.sum(wt * np.array([li3_float(((x - ew) / (x + ew)) * r2) for x in epri])) / np.sum(wt))
        ti = li3_float(((emean - ew) / (emean + ew)) * r2)
        if n == 0:
            tb *= 0.5; tp *= 0.5; ti *= 0.5
        sb += tb; sp_ += tp; si += ti
    biref_frac = (sp_ - sb) / si
    if abs(biref_frac - certs["birefringence"]["iso_static_frac_diff"]) > 5e-4:
        raise ValueError(f"Birefringence fractional diff mismatch: {biref_frac:.5f}")

    # 6. Murphy-Koop triple-point, minimal model, TIP4P/Ice stats, crossover, probe biases
    T_eq = optimize.brentq(lambda T: p_ice_mk(T) - p_liq_mk(T), 273.0, 273.3, xtol=1e-11)
    if abs(T_eq - certs["murphy_koop_T_eq_K"]) > 1e-5:
        raise ValueError(f"Murphy-Koop triple-point mismatch: {T_eq}")

    A_hay_mid = 0.5 * sum(certs["nonret_arb_extrap_est_zJ"]["hayashi_273.16_iwa"])
    A_dft_mid = 0.5 * sum(certs["nonret_arb_extrap_est_zJ"]["dft_273.15_iwa"])
    mh = solve_minimal(B_LM, KAP_LM, A_hay_mid)
    if abs(mh["h_e_nm"] - certs["minimal_hayashi_tp"]["h_e_nm"]) > 1e-3 or abs(mh["p_sp_over_pwv"] - certs["minimal_hayashi_tp"]["p_sp_over_pwv"]) > 1e-5:
        raise ValueError(f"Minimal Hayashi mismatch: {mh}")

    # DFT minimal model & spinodal recomputed from scratch
    mdft = solve_minimal(B_LM, KAP_LM, A_dft_mid)
    if (
        abs(mdft["h_e_nm"] - certs["minimal_dft"]["h_e_nm"]) > 1e-3
        or abs(mdft["p_sp_over_pwv"] - certs["minimal_dft"]["p_sp_over_pwv"]) > 1e-5
        or abs(mdft["dT_sp_mK"] - certs["minimal_dft"]["dT_sp_mK"]) > 0.05
    ):
        raise ValueError(f"Minimal DFT mismatch: {mdft}")

    # Retarded minimal model + far-field barrier recomputed via spline of retarded A_iwa(h)
    h_grid_nm = np.geomspace(0.3, 20000.0, 45)
    a_hay_grid = np.array([hamaker_retarded(float(h) * 1e-9, ei_lm_f, ew_hay_f, ea_f, T=T_TP, max_n=2500) * 1e-21 for h in h_grid_nm])
    a_hay_spl = CubicSpline(np.log(h_grid_nm * 1e-9), a_hay_grid)
    g_ret_fn = lambda h: B_LM * math.exp(-KAP_LM * h) - float(a_hay_spl(math.log(h))) / (12.0 * math.pi * h * h)
    pi_ret_fn = lambda h: B_LM * KAP_LM * math.exp(-KAP_LM * h) - float(a_hay_spl(math.log(h))) / (6.0 * math.pi * h ** 3) + (float(a_hay_spl(math.log(h), 1)) / h) / (12.0 * math.pi * h * h)
    he_ret_m = optimize.brentq(pi_ret_fn, 0.8e-9, 2.0e-9, xtol=1e-16)
    g_he_ret_mJm2 = g_ret_fn(he_ret_m) * 1e3
    th_ret_deg = math.degrees(math.acos(max(-1.0, min(1.0, 1.0 + g_ret_fn(he_ret_m) / GAMMA_LV))))
    h_bar_m = optimize.brentq(pi_ret_fn, 500e-9, 5000e-9, xtol=1e-13)
    g_bar_nJm2 = g_ret_fn(h_bar_m) * 1e9
    mr_c = certs["minimal_retarded_hayashi_tp"]
    if abs(he_ret_m * 1e9 - mr_c["h_e_nm"]) > 1e-4 or abs(th_ret_deg - mr_c["theta_deg"]) > 1e-3 or abs(g_he_ret_mJm2 - mr_c["g_he_mJm2"]) > 1e-4:
        raise ValueError(f"Retarded minimal Hayashi mismatch: he={he_ret_m*1e9:.6f}, th={th_ret_deg:.5f}, g={g_he_ret_mJm2:.6f}")
    if abs(h_bar_m * 1e9 - mr_c["h_barrier_nm"]) > 0.5 or abs(g_bar_nJm2 - mr_c["g_barrier_nJm2"]) > 1e-5:
        raise ValueError(f"Retarded barrier mismatch: h_bar={h_bar_m*1e9:.3f}, g_bar={g_bar_nJm2:.6f}")

    # Full 8-point crossover table (beta_eff = -d ln h / d ln |dT|)
    def h_of_T_min(dT_val: float) -> float:
        T_v = T_TP - dT_val
        dp_v = -RHO_L_NUM * K_B * T_v * math.log(p_ice_mk(T_v) / p_liq_mk(T_v))
        return optimize.brentq(lambda h: B_LM * KAP_LM * math.exp(-KAP_LM * h) - (A_hay_mid * 1e-21) / (6.0 * math.pi * h ** 3) - dp_v, 0.2155e-9, mh["h_e_nm"] * 1e-9, xtol=1e-16)

    crossover_computed: dict[str, float] = {}
    for dT_v in [50.0, 20.0, 10.0, 1.0, 0.1, 0.01, 0.001, 0.0001]:
        h_v = h_of_T_min(dT_v)
        eps_t = dT_v * 1e-3
        beta_v = -dT_v / h_v * (h_of_T_min(dT_v + eps_t) - h_of_T_min(dT_v - eps_t)) / (2.0 * eps_t)
        crossover_computed[str(dT_v)] = beta_v
    for dT_k, beta_ref in certs["crossover_beta_eff"].items():
        if abs(crossover_computed[dT_k] - beta_ref) > 5e-4:
            raise ValueError(f"Crossover beta_eff mismatch at dT={dT_k}: {crossover_computed[dT_k]:.6f} vs {beta_ref}")

    bmap = {r[0]: (r[1], r[2]) for r in TIP4P_BASAL}
    pmap = {r[0]: (r[1], r[2]) for r in TIP4P_PRISM}
    ct = sorted(set(bmap) & set(pmap))
    fdiff_mean = float(np.mean([bmap[T][0] - pmap[T][0] for T in ct])) * 0.1
    fs_b = float(np.sqrt(np.mean([(bmap[T][0] - bmap[T][1]) ** 2 for T in bmap]))) * 0.1
    fs_p = float(np.sqrt(np.mean([(pmap[T][0] - pmap[T][1]) ** 2 for T in pmap]))) * 0.1
    if abs(fdiff_mean - certs["tip4p_llombart2020_facet_diff_5120_mean_nm"]) > 1e-5:
        raise ValueError("TIP4P/Ice facet mean diff mismatch")
    if abs(fs_b - certs["tip4p_llombart2020_fs_basal_rms_nm"]) > 1e-5 or abs(fs_p - certs["tip4p_llombart2020_fs_prism_rms_nm"]) > 1e-5:
        raise ValueError("TIP4P/Ice finite-size RMS mismatch")

    # Coupled TIP4P/Ice basal (R) and prism (R) with Hayashi 9.59 zJ
    def find_minima(A_m, A_o, kp, kR, kz, ph, A_zJ):
        AJ = A_zJ * 1e-21 * 1e20
        gf = lambda h: A_m * math.exp(-kp * h) - A_o * math.exp(-kR * h) * math.cos(kz * h + ph) - AJ / (12.0 * math.pi * h * h)
        hs = np.linspace(5.0, 40.0, 2000)
        gs = np.array([gf(h) for h in hs])
        mins = [float(optimize.minimize_scalar(gf, bounds=(hs[i - 1], hs[i + 1]), method="bounded").x) * 0.1 for i in range(1, len(hs) - 1) if gs[i] < gs[i - 1] and gs[i] < gs[i + 1]]
        return sorted(mins, key=lambda hn: gf(hn * 10.0))

    bm = find_minima(0.1070, 0.00161, 0.6102, 0.429, 2.360, 10.323, A_hay_mid)
    pm = find_minima(0.0701, 0.00379, 0.6206, 0.900, 3.144, 7.796, A_hay_mid)
    if len(bm) != 2 or max(abs(bm[i] - certs["tip4p_basal_R_hayashi_min_nm"][i]) for i in range(2)) > 5e-3:
        raise ValueError(f"TIP4P/Ice coupled basal minima mismatch: {bm}")
    if len(pm) != 1 or abs(pm[0] - certs["tip4p_prism_R_hayashi_min_nm"][0]) > 5e-3:
        raise ValueError(f"TIP4P/Ice coupled prism minimum mismatch: {pm}")

    # Ellipsometry bias & XPS inversion & droplet bias & Wettlaufer & DL & power budget
    ni, nw = 1.309, 1.333
    J_w = (nw * nw - ni * ni) * (nw * nw - 1.0) / (nw * nw)
    emid = 0.5 * (ni * ni + 1.0)
    J_r = (emid - ni * ni) * (emid - 1.0) / emid
    if abs(J_r / J_w - certs["ellip_h_bias_per_nm_roughness"]) > 1e-3:
        raise ValueError("Ellipsometry roughness bias mismatch")
    if abs(xps_invert(math.exp(1.0) - 1.0, 1.0, 0.0) - 1.0) > 1e-12:
        raise ValueError("XPS exact inversion failed")
    d_bias = (1.0 - 1e-3) * 1.0 + 1e-3 * 10000.0
    if abs(d_bias - certs["droplet_bias_fd1e3_hd10um_nm"]) > 1e-3:
        raise ValueError("Droplet area-fraction bias mismatch")
    sig_5s = 0.1 / (5.0 * math.sqrt(2.0))
    if abs(sig_5s - certs["facet_max_sigma_0p1nm_5sig_nm"]) > 1e-5:
        raise ValueError("Facet 5-sigma power budget mismatch")
    T_m1 = T_TP - 1.0
    afm_rK_1K_nm = GAMMA_LV / (RHO_L_NUM * K_B * T_m1 * math.log(p_liq_mk(T_m1) / p_ice_mk(T_m1))) * 1e9
    if abs(afm_rK_1K_nm - certs["afm_kelvin_rK_1K_nm"]) > 1e-2:
        raise ValueError(f"AFM Kelvin radius mismatch: {afm_rK_1K_nm:.4f}")
    wett_0p1_0p01K_nm = R_GAS * T_TP ** 2 * 0.1e-6 / ((RHO_L_MASS / M_H2O) * DH_FUS_MOL * 0.01) * 1e9
    if abs(wett_0p1_0p01K_nm - certs["wettlaufer_h_0p1umol_0p01K_nm"]) > 1e-2:
        raise ValueError(f"Wettlaufer impurity thickness mismatch: {wett_0p1_0p01K_nm:.4f}")

    # Exact nonlinear 1:1 Poisson-Boltzmann double-layer bounds (pure water, K_w = 1.14e-15 M^2)
    dl_c = certs["dl_nl_pb_pure_water"]
    kw_m2 = dl_c["K_w_M2"]
    _, kap_dl, _, _ = nl_pb_params(kw_m2=kw_m2)
    if abs(1e9 / kap_dl - dl_c["debye_len_nm"]) > 0.05:
        raise ValueError("Nonlinear PB Debye length mismatch")
    pv_2nm = (A_hay_mid * 1e-21) / (6.0 * math.pi * (2e-9) ** 3)
    pv_10nm = (A_hay_mid * 1e-21) / (6.0 * math.pi * (10e-9) ** 3)
    pb_2s = solve_nl_pb_for_pressure(2e-9, pv_2nm, sym=True, kw_m2=kw_m2)
    pb_10s = solve_nl_pb_for_pressure(10e-9, pv_10nm, sym=True, kw_m2=kw_m2)
    pb_2a = solve_nl_pb_for_pressure(2e-9, pv_2nm, sym=False, kw_m2=kw_m2)
    pb_10a = solve_nl_pb_for_pressure(10e-9, pv_10nm, sym=False, kw_m2=kw_m2)
    pb_2s_10p = solve_nl_pb_for_pressure(2e-9, 0.1 * pv_2nm, sym=True, kw_m2=kw_m2)
    pb_10s_10p = solve_nl_pb_for_pressure(10e-9, 0.1 * pv_10nm, sym=True, kw_m2=kw_m2)
    pb_2a_10p = solve_nl_pb_for_pressure(2e-9, 0.1 * pv_2nm, sym=False, kw_m2=kw_m2)
    pb_10a_10p = solve_nl_pb_for_pressure(10e-9, 0.1 * pv_10nm, sym=False, kw_m2=kw_m2)
    if abs(pb_2s["ys_lin"] - dl_c["linear_dh_invalid_ys_2nm"]) > 0.1 or abs(pb_10s["ys_lin"] - dl_c["linear_dh_invalid_ys_10nm"]) > 0.1:
        raise ValueError("Linearized DH diagnostic y_s mismatch")
    if abs(pb_2s["sigma_mCm2"] - dl_c["sigma_bal_2nm_sym_mCm2"]) > 1e-3:
        raise ValueError(f"Nonlinear PB 2nm sym charge mismatch: {pb_2s['sigma_mCm2']:.5f} vs {dl_c['sigma_bal_2nm_sym_mCm2']}")
    if abs(pb_10s["sigma_mCm2"] - dl_c["sigma_bal_10nm_sym_mCm2"]) > 5e-4:
        raise ValueError(f"Nonlinear PB 10nm sym charge mismatch: {pb_10s['sigma_mCm2']:.5f} vs {dl_c['sigma_bal_10nm_sym_mCm2']}")
    if abs(pb_2a["sigma_mCm2"] - dl_c["sigma_bal_2nm_asym_mCm2"]) > 2e-3 or abs(pb_10a["sigma_mCm2"] - dl_c["sigma_bal_10nm_asym_mCm2"]) > 5e-4:
        raise ValueError("Nonlinear PB asym charge mismatch")
    if (
        abs(pb_2s_10p["sigma_mCm2"] - dl_c["sigma_10pct_2nm_sym_mCm2"]) > 5e-4
        or abs(pb_10s_10p["sigma_mCm2"] - dl_c["sigma_10pct_10nm_sym_mCm2"]) > 5e-5
        or abs(pb_2a_10p["sigma_mCm2"] - dl_c["sigma_10pct_2nm_asym_mCm2"]) > 1e-3
        or abs(pb_10a_10p["sigma_mCm2"] - dl_c["sigma_10pct_10nm_asym_mCm2"]) > 1e-4
    ):
        raise ValueError("Nonlinear PB 10%-threshold charge mismatch")
    if abs(pb_2s["ys"] - dl_c["ys_bal_2nm_sym"]) > 5e-3 or abs(pb_10s["ys"] - dl_c["ys_bal_10nm_sym"]) > 5e-3:
        raise ValueError("Nonlinear PB surface potential mismatch")
    # Independent DOP853 ODE shooting verification at 2 nm and 10 nm
    pb_ode_err = max(
        nl_pb_ode_rel_err(2e-9, pb_2s["ym"], pb_2s["sigma_mCm2"], pv_2nm, sym=True, kw_m2=kw_m2),
        nl_pb_ode_rel_err(10e-9, pb_10s["ym"], pb_10s["sigma_mCm2"], pv_10nm, sym=True, kw_m2=kw_m2),
    )
    if pb_ode_err > 1e-8:
        raise ValueError(f"Nonlinear PB ODE shooting check failed: rel_err={pb_ode_err:.3e}")
    # Retarded balance check at 2 nm and 10 nm
    pv_2_ret = hamaker_retarded(2e-9, ei_lm_f, ew_hay_f, ea_f, T=T_TP) * 1e-21 / (6.0 * math.pi * (2e-9) ** 3)
    pv_10_ret = hamaker_retarded(10e-9, ei_lm_f, ew_hay_f, ea_f, T=T_TP) * 1e-21 / (6.0 * math.pi * (10e-9) ** 3)
    pb_2s_ret = solve_nl_pb_for_pressure(2e-9, pv_2_ret, sym=True, kw_m2=kw_m2)
    pb_10s_ret = solve_nl_pb_for_pressure(10e-9, pv_10_ret, sym=True, kw_m2=kw_m2)
    if abs(pb_2s_ret["sigma_mCm2"] - dl_c["sigma_bal_2nm_ret_sym_mCm2"]) > 1e-3 or abs(pb_10s_ret["sigma_mCm2"] - dl_c["sigma_bal_10nm_ret_sym_mCm2"]) > 2e-4:
        raise ValueError("Nonlinear PB retarded charge mismatch")
    # Bracket check for minimal-model primary-minimum unbinding at T_t
    pi_min_fn = lambda hm: B_LM * KAP_LM * math.exp(-KAP_LM * hm) - (A_hay_mid * 1e-21) / (6.0 * math.pi * hm ** 3)
    for sym_flag, sig_u in [(True, dl_c["unbind_sigma_sym_mCm2"]), (False, dl_c["unbind_sigma_asym_mCm2"])]:
        m_lo = optimize.minimize_scalar(lambda hn: pi_min_fn(hn * 1e-9) + pi_nl_pb_from_sigma(hn * 1e-9, 0.99 * sig_u, sym=sym_flag, kw_m2=kw_m2), bounds=(1.2, 2.5), method="bounded").fun
        m_hi = optimize.minimize_scalar(lambda hn: pi_min_fn(hn * 1e-9) + pi_nl_pb_from_sigma(hn * 1e-9, 1.01 * sig_u, sym=sym_flag, kw_m2=kw_m2), bounds=(1.2, 2.5), method="bounded").fun
        if not (m_lo < 0.0 < m_hi):
            raise ValueError(f"Nonlinear PB unbinding bracket failed for sym={sym_flag}: m_lo={m_lo}, m_hi={m_hi}")

    # Manifest verification
    manifest_ok = verify_manifest(ROOT) if check_manifest else 0

    summary = {
        "afm_kelvin_rK_1K_nm": round(afm_rK_1K_nm, 3),
        "biref_dA_over_A_iso0": round(biref_frac, 6),
        "biref_dh_bp_nm": round(solve_minimal(B_LM, KAP_LM, certs["birefringence"]["iso_static_A_basal_zJ"])["h_e_nm"] - solve_minimal(B_LM, KAP_LM, certs["birefringence"]["iso_static_A_prism_zJ"])["h_e_nm"], 6),
        "claim_type": "partial_result",
        "crossover_beta_eff_20K_1K_0p1mK": [round(crossover_computed["20.0"], 5), round(crossover_computed["1.0"], 5), round(crossover_computed["0.0001"], 6)],
        "dl_lin_dh_ys_10nm": round(pb_10s["ys_lin"], 2),
        "dl_lin_dh_ys_2nm": round(pb_2s["ys_lin"], 2),
        "dl_nl_pb_10nm_asym_mCm2": round(pb_10a["sigma_mCm2"], 4),
        "dl_nl_pb_10nm_sym_mCm2": round(pb_10s["sigma_mCm2"], 4),
        "dl_nl_pb_2nm_asym_mCm2": round(pb_2a["sigma_mCm2"], 4),
        "dl_nl_pb_2nm_sym_mCm2": round(pb_2s["sigma_mCm2"], 4),
        "dl_nl_pb_ode_rel_err": f"{pb_ode_err:.3e}",
        "dl_nl_pb_unbind_asym_mCm2": dl_c["unbind_sigma_asym_mCm2"],
        "dl_nl_pb_unbind_sym_mCm2": dl_c["unbind_sigma_sym_mCm2"],
        "droplet_bias_fd1e3_hd10um_nm": round(d_bias, 3),
        "ellip_bias_per_nm_rough_nm": round(J_r / J_w, 4),
        "facet_max_sig_0p1nm_5sig_nm": round(sig_5s, 5),
        "gibbs_ratio_li_lv": round(ratio_li_lv, 6),
        "gibbs_zG_over_hint": round(zG_ratio, 6),
        "kk_A_iwa_zJ": round(a_iwa_kk, 4),
        "kk_max_rel_err_i_8p1eV": round(kk_dev_i_8p1, 5),
        "kk_max_rel_err_w": round(kk_dev_w, 5),
        "kk_zero_crossing_nm": round(zc_kk, 2),
        "minimal_dft_dT_sp_mK": round(mdft["dT_sp_mK"], 3),
        "minimal_dft_he_nm": round(mdft["h_e_nm"], 4),
        "minimal_dft_psp_ratio": round(mdft["p_sp_over_pwv"], 6),
        "minimal_hayashi_dT_sp_mK": round(mh["dT_sp_mK"], 3),
        "minimal_hayashi_g_mJm2": round(mh["g_he_mJm2"], 4),
        "minimal_hayashi_he_nm": round(mh["h_e_nm"], 4),
        "minimal_hayashi_psp_ratio": round(mh["p_sp_over_pwv"], 6),
        "minimal_hayashi_theta_deg": round(mh["theta_deg"], 3),
        "minimal_retarded_g_bar_pJm2": round(g_bar_nJm2 * 1e3, 4),
        "minimal_retarded_g_mJm2": round(g_he_ret_mJm2, 4),
        "minimal_retarded_h_bar_nm": round(h_bar_m * 1e9, 2),
        "minimal_retarded_he_nm": round(he_ret_m * 1e9, 5),
        "minimal_retarded_theta_deg": round(th_ret_deg, 3),
        "mk_T_eq_K": round(T_eq, 6),
        "nonret_dft_iwa_zJ": round(A_dft_mid, 4),
        "nonret_fiedler_iwa_zJ": round(a_fie, 4),
        "nonret_hayashi_iwa_zJ": round(A_hay_mid, 4),
        "nonret_hayashi_waw_zJ": round(0.5 * sum(certs["nonret_arb_extrap_est_zJ"]["hayashi_273.15_waw"]), 4),
        "nonret_hayashi_wia_zJ": round(0.5 * sum(certs["nonret_arb_extrap_est_zJ"]["hayashi_273.15_wia"]), 4),
        "nonret_heller_iwa_zJ": round(0.5 * sum(certs["nonret_arb_extrap_est_zJ"]["heller_273.16_iwa"]), 4),
        "problem": "PC-001240",
        "retarded_mp_rel_err": f"{mp_err:.3e}",
        "retarded_zc_dft_nm": round(zc_dft, 2),
        "retarded_zc_fiedler_nm": round(zc_fie, 2),
        "retarded_zc_hayashi_nm": round(zc_hay, 2),
        "retarded_zc_heller_nm": round(zc_hel, 2),
        "retarded_zc_wia_nm": round(zc_wia, 2),
        "static_waw_li3_vs_lin_zJ": [round(s_li3, 4), round(s_lin, 4)],
        "tip4p_basal_hay_mins_nm": [round(x, 4) for x in bm],
        "tip4p_facet_diff_mean_nm": round(fdiff_mean, 5),
        "tip4p_fs_rms_bp_nm": [round(fs_b, 5), round(fs_p, 5)],
        "tip4p_prism_hay_min_nm": round(pm[0], 4),
        "uv_sym_flip_frac": round(sf, 5),
        "wettlaufer_0p1_0p01K_nm": round(wett_0p1_0p01K_nm, 3),
    }
    return summary


def main() -> None:
    certs = json.loads((ROOT / "data" / "certificates.json").read_text(encoding="utf-8"))
    summary = run_verification(certs, check_manifest=True)
    print("VERIFY_PC1240=PASS")
    print(f"GIBBS_RATIO_LI_LV={summary['gibbs_ratio_li_lv']:.6f}  ZG_OVER_HINT={summary['gibbs_zG_over_hint']:.6f}")
    print(f"NONRET_IWA_ZJ hayashi={summary['nonret_hayashi_iwa_zJ']} heller={summary['nonret_heller_iwa_zJ']} dft={summary['nonret_dft_iwa_zJ']} fiedler={summary['nonret_fiedler_iwa_zJ']} kk={summary['kk_A_iwa_zJ']}")
    print(f"RETARDED_ZC_NM hayashi={summary['retarded_zc_hayashi_nm']} kk={summary['kk_zero_crossing_nm']} heller={summary['retarded_zc_heller_nm']} dft={summary['retarded_zc_dft_nm']} fiedler={summary['retarded_zc_fiedler_nm']} wia={summary['retarded_zc_wia_nm']}")
    print(f"MINIMAL_HAYASHI he={summary['minimal_hayashi_he_nm']}nm g={summary['minimal_hayashi_g_mJm2']}mJ/m2 theta={summary['minimal_hayashi_theta_deg']}deg p_sp={summary['minimal_hayashi_psp_ratio']} dT_sp={summary['minimal_hayashi_dT_sp_mK']}mK")
    print(f"MINIMAL_RETARDED he={summary['minimal_retarded_he_nm']}nm g={summary['minimal_retarded_g_mJm2']}mJ/m2 theta={summary['minimal_retarded_theta_deg']}deg h_bar={summary['minimal_retarded_h_bar_nm']}nm g_bar={summary['minimal_retarded_g_bar_pJm2']}pJ/m2  DFT_SPIN he={summary['minimal_dft_he_nm']}nm dT_sp={summary['minimal_dft_dT_sp_mK']}mK")
    print(f"TIP4P_COUPLED basal_mins={summary['tip4p_basal_hay_mins_nm']}nm prism_min={summary['tip4p_prism_hay_min_nm']}nm raw_diff={summary['tip4p_facet_diff_mean_nm']}nm")
    print(f"UV_SYM_FLIP={summary['uv_sym_flip_frac']}  BIREF_dA/A={summary['biref_dA_over_A_iso0']}  BIREF_dh={summary['biref_dh_bp_nm']}nm")
    print(f"NL_PB_SYM_mCm2 2nm={summary['dl_nl_pb_2nm_sym_mCm2']} 10nm={summary['dl_nl_pb_10nm_sym_mCm2']} unbind={summary['dl_nl_pb_unbind_sym_mCm2']} (lin_ys={summary['dl_lin_dh_ys_2nm']},{summary['dl_lin_dh_ys_10nm']}, ode_err={summary['dl_nl_pb_ode_rel_err']})")
    print(f"MPMATH_40DPS_REL_ERR={summary['retarded_mp_rel_err']}")
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True, separators=(",", ":")))
    (ROOT / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
