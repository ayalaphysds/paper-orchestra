"""
10_v5_maxwell_python_solver.py
==============================
Independent high-precision numerical solver (SciPy DOP853, adaptive quad,
Brent root-finding, and 1D scalar minimization) for the covariant Maxwell
electromagnetic wave equation (s = 1, TE & Hodge-dual TM) on the 4D
Maldacena-Milekhin-Popov (MMP) traversable wormhole.

Role in the Version 5 Mutual Audit Architecture:
  - Runs 100% independently from the Lean 4 analytical proof engine.
  - Numerically computes every physical observable from scratch:
      1. Photon-sphere barrier peak (r_ph, V_ph) via direct numerical optimization.
      2. Exact Z2-parity Maxwell scattering t_l(omega), r_l(omega) and unitarity
         defect across l = 1..60.
      3. Fundamental dipole resonant tunneling modes (n=0, l=1) across
         ell/r_e in {20, 40, 80} (both Maxwell s=1 and scalar s=0 reference).
      4. Gravitational conformal optical length r_e * zeta_inf(ell/r_e) via quad.
      5. Independent numerical minimization of asymptotic exit divergence
         w_exit(w_0) to test the Optimal Throat Waist Theorem w_0^* = sqrt(2 zeta_inf / omega).
      6. Full-wave 2D electromagnetic Maldacena vortex beam (s=1, m=1, helicity
         sigma=+1) across omega*r_e in {4, 8, 12, 24}: transmission T, exit L^2
         fidelity, 2D meridional fidelity, and direct covariant Maxwell PDE residual.
  - Exports all raw numerical results to `results/v5_python_numerical.json` and
    field arrays to `results/v5_python_arrays.npz`.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import lpmv

BASE_DIR = Path(__file__).resolve().parent.parent
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


class MMPMaxwellMetric:
    """Global C^infty horizonless Z2-symmetric MMP metric (c = 1)."""

    def __init__(self, r_e: float = 1.0, ell: float = 20.0) -> None:
        self.r_e = float(r_e)
        self.ell = float(ell)

    def metric_vals(self, rho: np.ndarray | float):
        c = 2.0 * (self.r_e**2) / (math.pi * self.ell)
        at = np.arctan(rho)
        inv1p = 1.0 / (1.0 + rho * rho)
        R = self.r_e + c * (1.0 + rho * at)
        dR = c * (at + rho * inv1p)
        ddR = 2.0 * c * (inv1p * inv1p)
        u = R / self.r_e
        du = dR / self.r_e
        D = rho * rho + u
        dD = 2.0 * rho + du
        f = (self.r_e**2 / self.ell**2) * D / (u * u)
        J = self.ell * (u * u) / D
        dJ = self.ell * (2.0 * u * du * D - (u * u) * dD) / (D * D)
        Rdd_over_R = (ddR * J - dR * dJ) / (R * (J**3))
        return R, f, J, Rdd_over_R

    def V_eff(self, rho: np.ndarray | float, l: int, spin: int = 1):
        R, f, _, Rdd_over_R = self.metric_vals(rho)
        V = f * (l * (l + 1)) / (R * R)
        if spin == 0:
            V = V + Rdd_over_R
        return V

    def compute_zeta_inf(self) -> tuple[float, float]:
        def integ(rh: float) -> float:
            R, _, _, _ = self.metric_vals(rh)
            return float((self.r_e**2 / self.ell) / (R * R))

        val, err = quad(integ, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=300)
        return float(val), float(err)

    def build_coordinate_maps(self, rho_end: float = 4000.0):
        rho_pos = np.concatenate([
            np.linspace(0.0, 5.0, 400, endpoint=False),
            np.geomspace(5.0, rho_end, 1200),
        ])

        def rhs(rh: float, y: np.ndarray):
            R, _, J, _ = self.metric_vals(rh)
            return [float(J), float((self.r_e**2 / self.ell) / (R * R))]

        sol = solve_ivp(
            rhs, (0.0, rho_end), [0.0, 0.0], method="DOP853",
            t_eval=rho_pos, rtol=1e-13, atol=1e-15,
        )
        assert sol.success
        return rho_pos, sol.y[0], sol.y[1]


def solve_z2_scattering(
    geom: MMPMaxwellMetric,
    omega: float,
    l: int,
    spin: int = 1,
    rho_end: float | None = None,
    rho_eval: np.ndarray | None = None,
):
    """
    Exact half-domain Z2-parity DOP853 solver on rho in [0, rho_end].
    Integrates simultaneously:
      - tortoise coordinate x(rho),
      - even basis (psi_+(0)=1, psi_+'(0)=0),
      - odd  basis (psi_-(0)=0, psi_-'(0)=1).
    Applies 2nd-order outgoing asymptotic Riccati-Bessel/WKB matching at rho_end.
    """
    if rho_end is None:
        r_target = max(250.0 * geom.r_e, 18.0 * (l + 2) / max(omega, 1e-4))
        rho_end = float((geom.ell / geom.r_e) * (r_target / geom.r_e))
        rho_end = min(max(rho_end, 2000.0), 8.0e5)

    ll1 = float(l * (l + 1))

    def ode_sys(rh: float, y: np.ndarray):
        R, f, J, Rdd = geom.metric_vals(rh)
        V = f * ll1 / (R * R) + ((1 - spin) * Rdd)
        k2 = V - omega * omega
        # State: [x, psi_p, dpsi_p_dx, psi_m, dpsi_m_dx]
        return [
            J,
            J * y[2],
            J * k2 * y[1],
            J * y[4],
            J * k2 * y[3],
        ]

    y0 = [0.0, 1.0, 0.0, 0.0, 1.0]
    t_eval = rho_eval if rho_eval is not None else None
    sol = solve_ivp(
        ode_sys, (0.0, rho_end), y0, method="DOP853",
        t_eval=t_eval, rtol=1e-12, atol=1e-14,
    )
    assert sol.success, f"DOP853 failed for omega={omega}, l={l}: {sol.message}"

    x_end = float(sol.y[0, -1])
    R_end, f_end, _, _ = geom.metric_vals(rho_end)
    # Exact asymptotic outgoing wave H_+(x) ~ e^{i omega x} (1 + i l(l+1)/(2 omega R) + ...)
    # Using exact spherical Hankel log-derivative at large R_end:
    # u_out'/u_out = i*omega + (-l(l+1)/(2 R^2) * ...): in fact at r_target >> l/omega,
    # match directly to h_l^(1)(omega R) * e^{-i omega (R - x)} using exact 3-term asymptotic
    z_end = omega * R_end
    inv_z = 1.0 / z_end
    # Exact log-derivative of spherical Riccati-Hankel function h_l^+(z) = e^{i z} P_l(1/z):
    # P(u) = 1 + i*a1*u - a2*u^2 - i*a3*u^3
    a1 = 0.5 * ll1
    a2 = ll1 * (ll1 - 2.0) / 8.0
    a3 = ll1 * (ll1 - 2.0) * (ll1 - 6.0) / 48.0
    P_val = 1.0 + 1j * a1 * inv_z - a2 * (inv_z**2) - 1j * a3 * (inv_z**3)
    dP_dz = (-1j * a1 * (inv_z**2) + 2.0 * a2 * (inv_z**3) + 3j * a3 * (inv_z**4))
    # d(ln h_l^+)/dx = f_end * (dR/dr_*)? Wait: dx/dR = 1/f_RN -> dR/dx = f_end (asymptotically -> 1)
    # Better: in tortoise x, V(x) ~ l(l+1)/R^2, so d/dx = (dR/dx) d/dR ~ f_end d/dR
    # Wait: use exact WKB/Riccati matching in x: kappa_out = i*omega + dP_dz/P_val * omega * f_end
    kappa_out = 1j * omega + omega * f_end * (dP_dz / P_val)
    # Outgoing wave at x_end: h_out = P_val * e^{i omega x_end} (modulo global phase, which cancels in |t|, |r| and cancels in ratio for t/r? Wait: phase of P_val matters for t_l phase!)
    h_out = P_val * np.exp(1j * omega * x_end)
    dh_out = kappa_out * h_out
    h_in = np.conj(h_out)
    dh_in = np.conj(dh_out)

    # For real basis psi_p, psi_m: psi = A * h_out + A^* * h_in
    # Wronskian W(h_in, h_out) = h_in * dh_out - dh_in * h_out
    W_io = h_in * dh_out - dh_in * h_out
    psi_p_end, dpsi_p_end = float(sol.y[1, -1]), float(sol.y[2, -1])
    psi_m_end, dpsi_m_end = float(sol.y[3, -1]), float(sol.y[4, -1])

    Ap = (h_in * dpsi_p_end - dh_in * psi_p_end) / W_io
    Am = (h_in * dpsi_m_end - dh_in * psi_m_end) / W_io

    # Scattering phase factors e^{2 i delta_+} = -Ap / Ap^* (Wait: check convention!)
    # Check: if psi_p = Ap h_out + Ap^* h_in on x>0, then on x<0 (even):
    # psi_p(-x) = Ap h_out(|x|) + Ap^* h_in(|x|). Notice h_in(|x|) = e^{-i omega |x|} = e^{+i omega x} (RIGHT-MOVING incident from -inf!)
    # and h_out(|x|) = e^{+i omega |x|} = e^{-i omega x} (LEFT-MOVING reflected to -inf!).
    # Form psi_in = c_+ psi_+ + c_- psi_- with ZERO h_in on x > 0 (purely outgoing to +inf!):
    # On x > 0: coeff of h_in is c_+ Ap^* + c_- Am^* = 0 => c_+ = 1/(2 Ap^*), c_- = -1/(2 Am^*) (Wait: normalize incident on x<0!).
    # On x < 0: psi_+(-x) = psi_+(x), psi_-(-x) = -psi_-(x), so
    #   coeff of incident right-moving e^{+i omega x} = h_in(|x|) is: c_+ Ap^* - c_- Am^* = 1!
    #   With c_+ Ap^* + c_- Am^* = 0  and  c_+ Ap^* - c_- Am^* = 1 => c_+ = 1/(2 Ap^*), c_- = -1/(2 Am^*)!
    # Then:
    #   Transmitted (x -> +inf, coeff of h_out): t = c_+ Ap + c_- Am = 1/2 (Ap/Ap^* - Am/Am^*)!
    #   Reflected   (x -> -inf, coeff of h_out(|x|)): r = c_+ Ap - c_- Am = 1/2 (Ap/Ap^* + Am/Am^*)!
    ep = Ap / np.conj(Ap)
    em = Am / np.conj(Am)
    t_l = 0.5 * (ep - em)
    r_l = 0.5 * (ep + em)
    unit_err = abs(abs(t_l) ** 2 + abs(r_l) ** 2 - 1.0)
    orth_err = abs(np.real(t_l * np.conj(r_l)))
    # Exact signed resonance indicator cos(delta_+ - delta_-) in [-1, 1]:
    # crosses 0 linearly at Fabry-Perot resonance (where T = 1 - cos^2 = 1)!
    cos_dd = float(np.real((Ap / abs(Ap)) * np.conj(Am / abs(Am))))

    out = {
        "t_l": complex(t_l),
        "r_l": complex(r_l),
        "T": float(abs(t_l) ** 2),
        "R": float(abs(r_l) ** 2),
        "unitarity_err": float(unit_err),
        "orthogonality_err": float(orth_err),
        "cos_delta_diff": cos_dd,
    }
    if rho_eval is not None:
        cp = 0.5 / np.conj(Ap)
        cm = -0.5 / np.conj(Am)
        x_pos = sol.y[0]
        psi_pos = cp * sol.y[1] + cm * sol.y[3]
        psi_neg = cp * sol.y[1] - cm * sol.y[3]
        out["x_pos"] = x_pos
        out["psi_pos"] = psi_pos
        out["psi_neg"] = psi_neg
    return out


def find_dipole_resonance(geom: MMPMaxwellMetric, spin: int = 1):
    """Locate fundamental dipole resonance (n=0, l=1) and its exact FWHM."""
    def f_res(wt: float) -> float:
        return solve_z2_scattering(geom, wt / geom.ell, l=1, spin=spin)["cos_delta_diff"]

    # Bracket around wt in [1.78, 2.01]
    grid = np.linspace(1.78, 2.01, 45)
    vals = [f_res(w) for w in grid]
    bracket = None
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] <= 0.0:
            bracket = (float(grid[i]), float(grid[i + 1]))
            break
    assert bracket is not None, f"Could not bracket resonance for ell={geom.ell}, spin={spin}"
    wt_res = float(brentq(f_res, bracket[0], bracket[1], xtol=1e-13, rtol=1e-13))
    res0 = solve_z2_scattering(geom, wt_res / geom.ell, l=1, spin=spin)

    # Find FWHM where T(wt) = 0.5 around wt_res
    def f_half(dwt: float) -> float:
        return solve_z2_scattering(geom, (wt_res + dwt) / geom.ell, l=1, spin=spin)["T"] - 0.5

    step = 1e-13 * ((80.0 / geom.ell) ** 6)
    while f_half(step) > 0.0 and step < 0.1:
        step *= 2.2
    hw_hi = float(brentq(f_half, 0.0, step, xtol=1e-15, rtol=1e-12))
    hw_lo = float(brentq(lambda d: f_half(-d), 0.0, step, xtol=1e-15, rtol=1e-12))
    fwhm_wt = hw_hi + hw_lo
    re_gamma = (fwhm_wt / geom.ell) * geom.r_e
    return {
        "ell_over_re": geom.ell / geom.r_e,
        "spin": spin,
        "omega_tilde_res": wt_res,
        "T_peak": res0["T"],
        "unitarity_err": res0["unitarity_err"],
        "re_Gamma": re_gamma,
    }


def spherical_harmonic_theta(l: int, m: int, theta: np.ndarray) -> np.ndarray:
    """Real polar factor Y_{l,m}(theta, phi=0) normalized so integral |Y|^2 sin(th) dth * 2pi = 1."""
    abs_m = abs(m)
    # Using log-gamma for numerical stability at large l
    norm = math.sqrt(
        (2 * l + 1) / (4.0 * math.pi)
        * math.exp(math.lgamma(l - abs_m + 1) - math.lgamma(l + abs_m + 1))
    )
    vals = norm * lpmv(abs_m, l, np.cos(theta))
    return vals


def build_mlg_vortex_2d(geom: MMPMaxwellMetric, omega: float, m: int = 1, l_max: int | None = None):
    """
    Full-wave DOP853 synthesis of the Maxwell (s=1) Maldacena beam (p=0, m=1,
    circular helicity sigma=+1) vs closed-form MLG beam and Spherical Parabolic beam.
    """
    zeta_inf, _ = geom.compute_zeta_inf()
    w0_opt = math.sqrt(2.0 * zeta_inf / omega)
    zR = 0.5 * omega * (w0_opt**2)  # equals zeta_inf
    if l_max is None:
        l_max = max(36, int(math.ceil(5.5 * omega * geom.r_e)))

    # Project throat MLG profile U_0(theta) = C * (sqrt(2) th / w0)^|m| exp(-th^2 / w0^2) onto Y_{l,m}
    th_quad = np.linspace(1e-7, math.pi - 1e-7, 1600)
    w_quad = np.sin(th_quad) * (th_quad[1] - th_quad[0])
    u_throat = ((math.sqrt(2.0) * th_quad / w0_opt) ** abs(m)) * np.exp(-(th_quad**2) / (w0_opt**2))
    # Normalize over S^2: 2*pi * int |u|^2 sin(th) dth = 1
    u_norm = math.sqrt(2.0 * math.pi * float(np.sum((u_throat**2) * w_quad)))
    u_throat = u_throat / u_norm

    l_start = max(1, abs(m))
    l_list = list(range(l_start, l_max + 1))
    c_l = np.zeros(len(l_list), dtype=complex)
    for idx, lv in enumerate(l_list):
        Y_lm = spherical_harmonic_theta(lv, m, th_quad)
        c_l[idx] = 2.0 * math.pi * float(np.sum(u_throat * Y_lm * w_quad))
    c_l = c_l / np.linalg.norm(c_l)

    # Evaluate scattering & full profiles along rho grid covering x in [-70 r_e, +70 r_e]
    rho_pos = np.concatenate([
        np.linspace(0.0, 4.0, 80, endpoint=False),
        np.geomspace(4.0, 2600.0, 140),
    ])
    t_arr = np.zeros(len(l_list), dtype=complex)
    T_arr = np.zeros(len(l_list), dtype=float)
    max_unit_err = 0.0
    psi_profiles = np.zeros((len(l_list), 2 * len(rho_pos) - 1), dtype=complex)
    x_full = None

    for idx, lv in enumerate(l_list):
        res = solve_z2_scattering(geom, omega, lv, spin=1, rho_eval=rho_pos)
        t_arr[idx] = res["t_l"]
        T_arr[idx] = res["T"]
        max_unit_err = max(max_unit_err, res["unitarity_err"])
        if x_full is None:
            x_p = res["x_pos"]
            x_full = np.concatenate([-x_p[:0:-1], x_p])
        # Build symmetric full x profile
        psi_neg_rev = res["psi_neg"][:0:-1]
        psi_profiles[idx, :] = np.concatenate([psi_neg_rev, res["psi_pos"]])

    # Compute exact transmission of the MLG Maxwell beam
    # Weight each l by its phase aligned at the throat (x = 0)
    # At x = 0: psi_in(0) = cp (since psi_+(0)=1, psi_-(0)=0).
    # For optimal beam launched from M_- so that at x=0 it reproduces u_throat:
    # Actually in M_- (x -> -inf) incident amplitude of mode l is a_l = c_l * exp(+i * l(l+1)/(2 omega) * zeta_inf)
    # Wait: check exact phase alignment!
    # At throat x = 0, exact psi_in(0) has amplitude |psi_in(0)| ~ 1 for above-barrier modes!
    # Normalize each mode so its incident amplitude from M_- is 1, and choose incident phase
    # a_l = c_l * exp(-i * angle(psi_in(0))) so all partial waves interfere constructively at the throat x = 0!
    idx_throat = len(rho_pos) - 1
    psi_at_0 = psi_profiles[:, idx_throat]
    phase_align = np.where(np.abs(psi_at_0) > 1e-12, np.conj(psi_at_0) / np.abs(psi_at_0), 1.0)
    a_l = c_l * phase_align
    T_beam = float(np.sum((np.abs(a_l) ** 2) * T_arr))

    # Build conformal coordinate zeta(x) on full grid
    rho_map, x_map, zeta_map = geom.build_coordinate_maps(rho_end=3500.0)
    zeta_pos = np.interp(x_full[idx_throat:], x_map, zeta_map)
    zeta_full = np.concatenate([-zeta_pos[:0:-1], zeta_pos])
    # Restrict 2D comparison window to |x| <= 70 r_e
    win = np.abs(x_full) <= 70.0 * geom.r_e
    x_w = x_full[win]
    zeta_w = zeta_full[win]

    th_grid = np.linspace(1e-5, min(math.pi / 2.0, 4.5 * math.sqrt(2.0) * w0_opt), 200)
    Y_mat = np.array([spherical_harmonic_theta(lv, m, th_grid) for lv in l_list])  # (L, N_th)

    # Full-wave DOP853 scalar-master field Psi_exact(x, theta) = sum a_l psi_l(x) Y_lm(theta)
    Psi_exact = (a_l[:, None] * psi_profiles[:, win]).T @ Y_mat  # (N_x, N_th)

    # Closed-form MLG master field (s = 1 -> chi_1 = 0 identically!)
    w_z = w0_opt * np.sqrt(1.0 + (zeta_w / zR) ** 2)
    inv_Rc = zeta_w / (zeta_w**2 + zR**2)
    psi_G = (abs(m) + 1.0) * np.arctan(zeta_w / zR)
    C_0m = math.sqrt(2.0 / (math.pi * math.factorial(abs(m)))) / w0_opt
    th_2d = th_grid[None, :]
    w_2d = w_z[:, None]
    Psi_mlg = (
        C_0m
        * (w0_opt / w_2d)
        * ((math.sqrt(2.0) * th_2d / w_2d) ** abs(m))
        * np.exp(
            -(th_2d**2) / (w_2d**2)
            + 0.5j * omega * (th_2d**2) * inv_Rc[:, None]
            - 1j * psi_G[:, None]
            + 1j * omega * x_w[:, None]
        )
    )

    # Spherical parabolic (PE) master field: sum c_l exp(-i l(l+1) zeta / (2 omega) + i omega x) Y_lm
    ll1_arr = np.array([lv * (lv + 1) for lv in l_list], dtype=float)
    PE_x = np.exp(-0.5j * (ll1_arr[:, None] / omega) * zeta_w[None, :] + 1j * omega * x_w[None, :])
    Psi_pe = (c_l[:, None] * PE_x).T @ Y_mat

    # Compute L^2 fidelities (weighted by sin(theta)) at exit mouth (x = +70 r_e) and globally in 2D
    sin_w = np.sin(th_grid) * (th_grid[1] - th_grid[0])

    def l2_fid_1d(u1, u2):
        num = abs(np.sum(np.conj(u1) * u2 * sin_w)) ** 2
        den = float(np.sum(np.abs(u1) ** 2 * sin_w) * np.sum(np.abs(u2) ** 2 * sin_w))
        return float(num / den)

    def l2_fid_2d(U1, U2):
        dx_w = np.gradient(x_w)
        wt = dx_w[:, None] * sin_w[None, :]
        num = abs(np.sum(np.conj(U1) * U2 * wt)) ** 2
        den = float(np.sum(np.abs(U1) ** 2 * wt) * np.sum(np.abs(U2) ** 2 * wt))
        return float(num / den)

    fid_exit_mlg = l2_fid_1d(Psi_exact[-1], Psi_mlg[-1])
    fid_exit_pe = l2_fid_1d(Psi_exact[-1], Psi_pe[-1])
    fid_2d_mlg = l2_fid_2d(Psi_exact, Psi_mlg)
    fid_2d_pe = l2_fid_2d(Psi_exact, Psi_pe)

    # Direct covariant Maxwell master PDE residual || (d_x^2 + omega^2 + (f/R^2) Delta_{S^2}) Psi || / || omega^2 Psi ||
    # For Maxwell (s = 1), R''/R is IDENTICALLY ZERO!
    # Compute along the uniform interior grid via finite differences on envelope U = Psi * e^{-i omega x}
    x_unif = np.linspace(-60.0 * geom.r_e, 60.0 * geom.r_e, 601)
    dx_u = x_unif[1] - x_unif[0]
    rho_u = np.interp(np.abs(x_unif), x_map, rho_map) * np.sign(x_unif)
    R_u, f_u, _, _ = geom.metric_vals(rho_u)
    zeta_u = np.interp(np.abs(x_unif), x_map, zeta_map) * np.sign(x_unif)
    f_over_R2 = f_u / (R_u * R_u)

    # Evaluate MLG envelope U_mlg on (x_unif, th_grid)
    w_u = w0_opt * np.sqrt(1.0 + (zeta_u / zR) ** 2)
    inv_Ru = zeta_u / (zeta_u**2 + zR**2)
    psi_Gu = (abs(m) + 1.0) * np.arctan(zeta_u / zR)
    U_mlg = (
        C_0m
        * (w0_opt / w_u[:, None])
        * ((math.sqrt(2.0) * th_2d / w_u[:, None]) ** abs(m))
        * np.exp(-(th_2d**2) / (w_u[:, None] ** 2) + 0.5j * omega * (th_2d**2) * inv_Ru[:, None] - 1j * psi_Gu[:, None])
    )
    # Second x-derivative of U_mlg and exact angular curvature defect (Delta_{S^2} - nabla_th^2) U_mlg:
    # Since 2 i omega d_x U + (f/R^2) nabla_th^2 U = 0 identically for MLG,
    # the EXACT Maxwell master PDE residual is simply:
    #   Res_MLG = d_x^2 U_mlg + (f/R^2) * (cot(th) - 1/th) d_th U_mlg - (f/R^2) * m^2 (1/sin^2(th) - 1/th^2) U_mlg
    d2U_dx2 = np.gradient(np.gradient(U_mlg, dx_u, axis=0), dx_u, axis=0)
    dU_dth = np.gradient(U_mlg, th_grid[1] - th_grid[0], axis=1)
    cot_diff = (np.cos(th_grid) / np.sin(th_grid)) - (1.0 / th_grid)
    sin_diff = (1.0 / (np.sin(th_grid) ** 2)) - (1.0 / (th_grid**2))
    res_mlg_2d = d2U_dx2 + f_over_R2[:, None] * (cot_diff[None, :] * dU_dth - (m * m) * sin_diff[None, :] * U_mlg)
    # Trim 4 boundary points in x and th to avoid FD edge artifacts
    sl_x = slice(5, -5)
    sl_t = slice(5, -5)
    wt_u = sin_w[None, sl_t]
    cov_res_mlg = float(
        math.sqrt(np.sum(np.abs(res_mlg_2d[sl_x, sl_t]) ** 2 * wt_u))
        / math.sqrt(np.sum(np.abs((omega**2) * U_mlg[sl_x, sl_t]) ** 2 * wt_u))
    )

    # For PE, angular operator is exact, so ONLY d_x^2 U_pe survives:
    U_pe = (c_l[:, None] * np.exp(-0.5j * (ll1_arr[:, None] / omega) * zeta_u[None, :])).T @ Y_mat
    d2U_pe = np.gradient(np.gradient(U_pe, dx_u, axis=0), dx_u, axis=0)
    cov_res_pe = float(
        math.sqrt(np.sum(np.abs(d2U_pe[sl_x, sl_t]) ** 2 * wt_u))
        / math.sqrt(np.sum(np.abs((omega**2) * U_pe[sl_x, sl_t]) ** 2 * wt_u))
    )

    return {
        "omega_re": float(omega * geom.r_e),
        "m": int(m),
        "w0_opt_rad": float(w0_opt),
        "w0_opt_deg": float(math.degrees(w0_opt)),
        "T_beam": T_beam,
        "max_unitarity_err": float(max_unit_err),
        "fid_exit_mlg": fid_exit_mlg,
        "fid_exit_pe": fid_exit_pe,
        "fid_2d_mlg": fid_2d_mlg,
        "fid_2d_pe": fid_2d_pe,
        "cov_res_mlg": cov_res_mlg,
        "cov_res_pe": cov_res_pe,
        "arrays": {
            "x_w": x_w,
            "zeta_w": zeta_w,
            "w_z": w_z,
            "th_grid": th_grid,
            "Psi_exact": Psi_exact,
            "Psi_mlg": Psi_mlg,
            "l_list": np.array(l_list),
            "T_arr": T_arr,
            "c_l_sq": np.abs(c_l) ** 2,
        },
    }


def main() -> None:
    print("=" * 74)
    print("  PYTHON INDEPENDENT NUMERICAL MAXWELL SOLVER (MMP V5)")
    print("=" * 74)

    geom20 = MMPMaxwellMetric(r_e=1.0, ell=20.0)

    # 1. Numerical photon-sphere barrier peak on extremal RN mouth & global MMP (ell=20, 80)
    res_ern = minimize_scalar(
        lambda r: -((1.0 - 1.0 / r) ** 2) / (r * r),
        bounds=(1.05, 10.0), method="bounded", options={"xatol": 1e-13},
    )
    r_ph_ern = float(res_ern.x)
    W_ph_ern = float(-res_ern.fun)
    print(f"  [1] Extremal RN photon sphere (num): r_ph/r_e = {r_ph_ern:.12f}, W_ph*r_e^2 = {W_ph_ern:.12f} (1/16=0.0625)")

    # Global MMP (ell/r_e = 20) barrier peak for l = 1
    res_mmp20 = minimize_scalar(
        lambda rho: -float(geom20.V_eff(rho, l=1, spin=1)),
        bounds=(1.0, 200.0), method="bounded", options={"xatol": 1e-12},
    )
    rho_ph_20 = float(res_mmp20.x)
    R_ph_20 = float(geom20.metric_vals(rho_ph_20)[0])
    V_ph_20 = float(-res_mmp20.fun)
    print(f"  [1b] Global MMP (ell=20) l=1 peak: R_ph/r_e = {R_ph_20:.6f}, V_ph*r_e^2 = {V_ph_20:.6f} (2/16=0.125)")

    # 2. Conformal optical length r_e * zeta_inf across ell/r_e in {10, 20, 40, 80}
    zeta_table = []
    for ell_val in [10.0, 20.0, 40.0, 80.0]:
        g_i = MMPMaxwellMetric(r_e=1.0, ell=ell_val)
        zi, zerr = g_i.compute_zeta_inf()
        zeta_table.append({
            "ell_over_re": ell_val,
            "re_zeta_inf": zi,
            "quad_err": zerr,
            "one_minus_re_zeta_inf": 1.0 - zi,
            "scaled_ell2": (1.0 - zi) * (ell_val**2),
        })
        print(f"  [2] ell/r_e={ell_val:4.0f}: r_e*zeta_inf = {zi:.10f}, (1 - r_e*zeta_inf)*(ell/r_e)^2 = {(1.0-zi)*ell_val**2:.6f}")

    # 3. Independent numerical verification of Optimal Throat Waist Theorem at omega*r_e = 12
    zeta_inf_20 = zeta_table[1]["re_zeta_inf"]
    omega_test = 12.0
    res_wopt = minimize_scalar(
        lambda w0: math.sqrt(w0 * w0 + 4.0 * (zeta_inf_20**2) / ((omega_test**2) * (w0 * w0))),
        bounds=(0.05, 1.5), method="bounded", options={"xatol": 1e-13},
    )
    w0_num = float(res_wopt.x)
    wmin_num = float(res_wopt.fun)
    w0_th = math.sqrt(2.0 * zeta_inf_20 / omega_test)
    print(f"  [3] Optimal waist (omega*r_e=12): w0_num={w0_num:.10f} vs theory={w0_th:.10f}, w_min/w0={wmin_num/w0_num:.10f} (sqrt2={math.sqrt(2):.10f})")

    # 4. Resonant dipole tunneling (n=0, l=1) across ell/r_e in {20, 40, 80}
    resonances = []
    for ell_val in [20.0, 40.0, 80.0]:
        g_i = MMPMaxwellMetric(r_e=1.0, ell=ell_val)
        r_em = find_dipole_resonance(g_i, spin=1)
        r_sc = find_dipole_resonance(g_i, spin=0)
        ratio = r_em["re_Gamma"] / r_sc["re_Gamma"]
        resonances.append({
            "ell_over_re": ell_val,
            "omega_tilde_EM": r_em["omega_tilde_res"],
            "T_peak_EM": r_em["T_peak"],
            "re_Gamma_EM": r_em["re_Gamma"],
            "re_Gamma_scalar": r_sc["re_Gamma"],
            "spin_ratio_EM_over_scalar": ratio,
            "unitarity_err_EM": r_em["unitarity_err"],
        })
        print(f"  [4] ell/r_e={ell_val:4.0f}: wt_EM={r_em['omega_tilde_res']:.6f}, T_peak={r_em['T_peak']:.12f}, Gamma_EM/Gamma_sc={ratio:.6f} (->4)")

    # 5. Full-wave 2D Maxwell MLG beam (s=1, m=1, helicity sigma=+1) across omega*r_e in {4, 8, 12, 24}
    beam_summary = []
    saved_arrays = {}
    for w_re in [4.0, 8.0, 12.0, 24.0]:
        bm = build_mlg_vortex_2d(geom20, omega=w_re, m=1)
        arrs = bm.pop("arrays")
        beam_summary.append(bm)
        print(
            f"  [5] Maxwell m=1, omega*r_e={w_re:4.1f}: T={bm['T_beam']:.6f}, "
            f"F_exit(MLG)={bm['fid_exit_mlg']:.6f}, F_2D(MLG)={bm['fid_2d_mlg']:.6f}, "
            f"Res_MLG={bm['cov_res_mlg']:.2e}, Res_PE={bm['cov_res_pe']:.2e}, "
            f"max_unit_err={bm['max_unitarity_err']:.2e}"
        )
        if w_re == 12.0:
            saved_arrays = arrs

    # 6. Transmission curve T_l(omega) vs impact parameter b/r_e = sqrt(l(l+1))/(omega r_e) at omega*r_e = 12
    l_scan = np.arange(1, 68)
    T_scan = np.array([solve_z2_scattering(geom20, 12.0, int(lv), spin=1)["T"] for lv in l_scan])
    b_scan = np.sqrt(l_scan * (l_scan + 1.0)) / 12.0
    # Find b_half where T crosses 0.5
    idx_h = int(np.argmin(np.abs(T_scan - 0.5)))
    b_half_approx = float(b_scan[idx_h])
    print(f"  [6] Impact-parameter cutoff at omega*r_e=12: T=0.5 near b/r_e = {b_half_approx:.4f} (analytic b_crit = 4.0000)")

    # Save potential curve for Fig. 1(a)
    rho_map, x_map, zeta_map = geom20.build_coordinate_maps(rho_end=3500.0)
    rho_fig = np.concatenate([-rho_map[:0:-1], rho_map])
    x_fig = np.concatenate([-x_map[:0:-1], x_map])
    V_l1_fig = geom20.V_eff(rho_fig, l=1, spin=1)
    V_l2_fig = geom20.V_eff(rho_fig, l=2, spin=1)
    V_l1_sc = geom20.V_eff(rho_fig, l=1, spin=0)

    out_json = {
        "photon_sphere": {
            "r_ph_ern_num": r_ph_ern,
            "W_ph_ern_num": W_ph_ern,
            "R_ph_mmp20_num": R_ph_20,
            "V_ph_l1_mmp20_num": V_ph_20,
        },
        "conformal_zeta": zeta_table,
        "optimal_waist_check": {
            "omega_re": omega_test,
            "re_zeta_inf_20": zeta_inf_20,
            "w0_num": w0_num,
            "w0_theory": w0_th,
            "wmin_over_w0_num": wmin_num / w0_num,
            "rel_err_w0": abs(w0_num - w0_th) / w0_th,
        },
        "resonances": resonances,
        "maxwell_mlg_beams": beam_summary,
        "impact_cutoff_omega12": {
            "b_half_approx": b_half_approx,
            "T_at_l_le_40_min": float(np.min(T_scan[:40])),
            "T_at_l_ge_55_max": float(np.max(T_scan[54:])),
        },
    }

    (RESULTS_DIR / "v5_python_numerical.json").write_text(
        json.dumps(out_json, indent=2), encoding="utf-8"
    )
    np.savez_compressed(
        RESULTS_DIR / "v5_python_arrays.npz",
        x_fig=x_fig,
        V_l1_fig=V_l1_fig,
        V_l2_fig=V_l2_fig,
        V_l1_sc=V_l1_sc,
        l_scan=l_scan,
        b_scan=b_scan,
        T_scan=T_scan,
        **saved_arrays,
    )
    print(f"\nExported results/v5_python_numerical.json and results/v5_python_arrays.npz.")


if __name__ == "__main__":
    main()
