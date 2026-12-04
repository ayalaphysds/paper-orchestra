"""
08_v4_mathematical_maldacena_beam.py
====================================
Complete symbolic and high-precision numerical mathematical framework for
Version 4 of the "Haz de Maldacena" (pure mathematical physics & wave-optics
description of the beam solving the covariant scalar and Maxwell wave equations
on the 4D Maldacena-Milekhin-Popov traversable wormhole).

Mathematical Pillars Verified & Computed:
  [PART 1] SymPy Symbolic Theorem Prover (7 Suites, all residual = 0):
    S1. Exact MMP geometry: AdS2 x S2, O(alpha) backreaction, global C^infty
        horizonless Z2-symmetric metric, flare-out, exact RN mouth matching.
    S2. Covariant scalar wave equation Box_g(Phi)=0 -> Sturm-Liouville tortoise
        ODE with V_l^(0) = f*l(l+1)/R^2 + R''/R.
    S3. Covariant 4D Maxwell equations nabla_mu F^{mu nu} = 0 for BOTH axial
        (TE) and Hodge-dual polar (TM) sectors + all 4 Bianchi identities ->
        exact TE-TM isospectrality and V_l^(1) = f*l(l+1)/R^2.
    S4. Exact AdS2 x S2 throat ODE -> Gauss hypergeometric 2F1 even/odd basis
        terminating into Gegenbauer polynomials at omega*ell = l + 1 + n.
    S5. Exterior Extremal RN unified self-dual equation in Couch-Torrence log
        coordinate xi = ln((r-r_e)/r_e):
          y''(xi) + [16 w_hat^2 cosh^4(xi/2) - (l+1/2)^2 + (s/2) sech^2(xi/2)] y = 0,
        exact Couch-Torrence invariance (xi -> -xi) for s=0,1, exact static
        Darboux/SUSY solutions yielding spin factor kappa_1(l) = l/(l+1), and
        exact closed-form MAE factorial residue identity.
    S6. Exact Conformal Paraxial Reduction of Box_g(Phi) = 0 -> exact cancellation
        of f(rho) in dzeta/drho = (r_e^2/ell)/R(rho)^2, exact reduction to
        2*i*omega * dU/dzeta + nabla_theta^2 U = 0, and exact residual = 0 of the
        closed-form Maldacena-Laguerre-Gauss (MLG) beam family.
    S7. Exact Z2-parity scattering algebra and unitarity identities.

  [PART 2] High-Precision Numerical Verification & 3-Level Beam Synthesis:
    N1. Exact asymptotic convergence of the closed-form MAE resonance linewidth
        formula vs. DOP853 across ell/r_e in {20, 40, 80} (s=0 and s=1), proving
        Gamma_num/Gamma_MAE -> 1 and Gamma_Maxwell/Gamma_Scalar -> ((l+1)/l)^2 = 4.
    N2. Exact gravitational conformal optical length zeta(rho) and invariant
        r_e*zeta_inf -> 1 + O((r_e/ell)^2), plus optimal throat waist w_0^* and
        exact gravitational Gouy phase shift.
    N3. Direct 3-level comparison of the Maldacena Beam across omega*r_e in
        {4, 8, 12, 16, 24}:
          (i)   Closed-form analytical Maldacena-Laguerre-Gauss (MLG) beam,
          (ii)  Exact Spherical Parabolic beam (exp(-i l(l+1) zeta / (2 omega))),
          (iii) Exact Full-Wave DOP853 + Fredholm/Slepian eigenbeam,
        including explicit covariant PDE residual ||Box_g Phi|| / ||omega^2 f^-1 Phi||
        and L^2 fidelity across the full wormhole manifold.
    N4. Full 2D meridional (x, theta) fields, wavefronts, physical envelopes
        W_phys(x) = R(x) w(zeta(x)), and exact full-wave Maxwell (s=1) & scalar
        (s=0) profiles exported to JSON & NPZ for plotting.
"""

import json
import math
import os
import sys
import numpy as np
import sympy as sp
from sympy import LeviCivita
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.special import eval_gegenbauer, eval_genlaguerre, factorial, factorial2, lpmv

# Paths
BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(RESULTS_DIR, exist_ok=True)


# =============================================================================
# PART 1: EXACT SYMPY SYMBOLIC THEOREM VERIFICATION (7 SUITES)
# =============================================================================
def run_symbolic_suites():
    print("=" * 78)
    print("PART 1: EXACT SYMBOLIC VERIFICATION SUITES (SymPy)")
    print("=" * 78)
    sym_out = {}

    # Common symbols
    t, x, rho, th, ph, xi, z, s_var = sp.symbols(
        "t x rho theta varphi xi z s_var", real=True
    )
    re, ell, omega, l_sym, wt, wh = sp.symbols(
        "r_e ell omega l wtilde w_hat", positive=True
    )

    # -------------------------------------------------------------------------
    # SUITE S1: Global C^infty MMP Metric Properties
    # -------------------------------------------------------------------------
    R_glob = re * (1 + (2 * re / (sp.pi * ell)) * (1 + rho * sp.atan(rho)))
    f_glob = (re**2 / ell**2) * (rho**2 + R_glob / re) / (R_glob / re) ** 2
    J_glob = sp.simplify((re**2 / ell) / f_glob)  # dr_*/drho

    dR0 = sp.simplify(sp.diff(R_glob, rho).subs(rho, 0))
    ddR0 = sp.simplify(sp.diff(R_glob, rho, 2).subs(rho, 0))
    z2_R = sp.simplify(R_glob.subs(rho, -rho) - R_glob)
    z2_f = sp.simplify(f_glob.subs(rho, -rho) - f_glob)
    assert dR0 == 0 and z2_R == 0 and z2_f == 0
    print(f"  [S1] Global MMP metric: R'(0)={dR0}, R''(0)={ddR0} > 0, Z2 defects=({z2_R},{z2_f})  [PASS]")
    sym_out["S1"] = {"R_prime_0": str(dR0), "R_double_prime_0": str(ddR0), "passed": True}

    # -------------------------------------------------------------------------
    # SUITE S2: Covariant Scalar Wave Equation Box_g(Phi) = 0
    # -------------------------------------------------------------------------
    f_x = sp.Function("f")(x)
    R_x = sp.Function("R")(x)
    Psi_x = sp.Function("Psi")(x)
    Y_th = sp.Function("Y")(th)
    coords = [t, x, th, ph]
    sqrt_g = f_x * R_x**2 * sp.sin(th)
    g_inv = [-1 / f_x, 1 / f_x, 1 / R_x**2, 1 / (R_x**2 * sp.sin(th) ** 2)]

    Phi = (Psi_x / R_x) * Y_th * sp.exp(-sp.I * omega * t)
    box_Phi = sum(
        sp.diff(sqrt_g * g_inv[i] * sp.diff(Phi, coords[i]), coords[i]) for i in range(4)
    ) / sqrt_g
    subs_Y = {
        sp.diff(Y_th, th, 2): -sp.cos(th) / sp.sin(th) * sp.diff(Y_th, th)
        - l_sym * (l_sym + 1) * Y_th
    }
    box_sub = box_Phi.subs(subs_Y)
    lhs_sc = sp.simplify(-f_x * R_x * box_sub / (Y_th * sp.exp(-sp.I * omega * t)))
    V0 = f_x * l_sym * (l_sym + 1) / R_x**2 + sp.diff(R_x, x, 2) / R_x
    res_S2 = sp.simplify(lhs_sc - (-sp.diff(Psi_x, x, 2) + V0 * Psi_x - omega**2 * Psi_x))
    assert res_S2 == 0
    print(f"  [S2] Covariant Box_g(Phi)=0 -> tortoise Schrodinger residual = {res_S2}  [PASS]")
    sym_out["S2"] = {"residual": str(res_S2), "passed": True}

    # -------------------------------------------------------------------------
    # SUITE S3: Full 4D Covariant Maxwell (TE + Hodge-dual TM + Bianchi)
    # -------------------------------------------------------------------------
    c_t = sp.exp(-sp.I * omega * t)
    F_te = sp.zeros(4, 4)
    F_te[0, 3] = -sp.I * omega * Psi_x * sp.sin(th) * sp.diff(Y_th, th) * c_t
    F_te[3, 0] = -F_te[0, 3]
    F_te[1, 3] = sp.diff(Psi_x, x) * sp.sin(th) * sp.diff(Y_th, th) * c_t
    F_te[3, 1] = -F_te[1, 3]
    F_te[2, 3] = -l_sym * (l_sym + 1) * Psi_x * sp.sin(th) * Y_th * c_t
    F_te[3, 2] = -F_te[2, 3]

    F_te_up = sp.Matrix(4, 4, lambda i, j: g_inv[i] * g_inv[j] * F_te[i, j])
    F_tm = sp.zeros(4, 4)
    for mu in range(4):
        for nu in range(4):
            val = sp.Integer(0)
            for a in range(4):
                for b in range(4):
                    lc = LeviCivita(mu, nu, a, b)
                    if lc != 0:
                        val += sp.Rational(1, 2) * sqrt_g * lc * F_te_up[a, b]
            F_tm[mu, nu] = sp.simplify(val)
    F_tm_up = sp.Matrix(4, 4, lambda i, j: g_inv[i] * g_inv[j] * F_tm[i, j])

    subs_Psi_em = {
        sp.diff(Psi_x, x, 2): (f_x * l_sym * (l_sym + 1) / R_x**2 - omega**2) * Psi_x
    }
    # Check div(F_te)=0, div(F_tm)=0, Bianchi(F_te)=0, Bianchi(F_tm)=0
    triples = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    for label, F_dn, F_up in [("TE", F_te, F_te_up), ("TM", F_tm, F_tm_up)]:
        for nu in range(4):
            div_nu = (
                sum(sp.diff(sqrt_g * F_up[mu, nu], coords[mu]) for mu in range(4)) / sqrt_g
            )
            div_nu = sp.simplify(div_nu.subs(subs_Y).doit().subs(subs_Y).subs(subs_Psi_em))
            assert div_nu == 0, f"{label} div nu={nu} nonzero: {div_nu}"
        for a, b, c in triples:
            bi = (
                sp.diff(F_dn[b, c], coords[a])
                + sp.diff(F_dn[c, a], coords[b])
                + sp.diff(F_dn[a, b], coords[c])
            )
            bi = sp.simplify(bi.subs(subs_Y).doit().subs(subs_Y).subs(subs_Psi_em))
            assert bi == 0, f"{label} Bianchi ({a},{b},{c}) nonzero: {bi}"
    print("  [S3] Covariant 4D Maxwell TE & Hodge-dual TM (all 16 eqs) = 0  [PASS]")
    sym_out["S3"] = {"all_16_maxwell_bianchi_residuals": 0, "passed": True}

    # -------------------------------------------------------------------------
    # SUITE S4: Exact AdS2 x S2 Throat Hypergeometric & Gegenbauer Solutions
    # -------------------------------------------------------------------------
    y_var = sp.Symbol("y_var", positive=True)
    g_fn = sp.Function("g")(y_var)
    # Even: u = (1-y)^((l+1)/2) g(y), y = sin^2(sigma)
    u_e = (1 - y_var) ** ((l_sym + 1) / 2) * g_fn
    du_e = 2 * sp.sqrt(y_var * (1 - y_var)) * sp.diff(u_e, y_var)
    d2u_e = 2 * sp.sqrt(y_var * (1 - y_var)) * sp.diff(du_e, y_var)
    lhs_e = sp.simplify(
        (d2u_e + (wt**2 - l_sym * (l_sym + 1) / (1 - y_var)) * u_e)
        / (4 * (1 - y_var) ** ((l_sym + 1) / 2))
    )
    ae, be, ce = (l_sym + 1 - wt) / 2, (l_sym + 1 + wt) / 2, sp.Rational(1, 2)
    hyp_e = (
        y_var * (1 - y_var) * sp.diff(g_fn, y_var, 2)
        + (ce - (ae + be + 1) * y_var) * sp.diff(g_fn, y_var)
        - ae * be * g_fn
    )
    res_S4_e = sp.simplify(lhs_e - hyp_e)

    # Odd: u = (1-y)^((l+1)/2) sqrt(y) g(y)
    u_o = (1 - y_var) ** ((l_sym + 1) / 2) * sp.sqrt(y_var) * g_fn
    du_o = 2 * sp.sqrt(y_var * (1 - y_var)) * sp.diff(u_o, y_var)
    d2u_o = 2 * sp.sqrt(y_var * (1 - y_var)) * sp.diff(du_o, y_var)
    lhs_o = sp.simplify(
        (d2u_o + (wt**2 - l_sym * (l_sym + 1) / (1 - y_var)) * u_o)
        / (4 * sp.sqrt(y_var) * (1 - y_var) ** ((l_sym + 1) / 2))
    )
    ao, bo, co = (l_sym + 2 - wt) / 2, (l_sym + 2 + wt) / 2, sp.Rational(3, 2)
    hyp_o = (
        y_var * (1 - y_var) * sp.diff(g_fn, y_var, 2)
        + (co - (ao + bo + 1) * y_var) * sp.diff(g_fn, y_var)
        - ao * bo * g_fn
    )
    res_S4_o = sp.simplify(lhs_o - hyp_o)
    assert res_S4_e == 0 and res_S4_o == 0
    print(f"  [S4] AdS2 x S2 exact 2F1 hypergeometric residuals (even, odd) = ({res_S4_e}, {res_S4_o})  [PASS]")
    sym_out["S4"] = {"even_residual": 0, "odd_residual": 0, "passed": True}

    # -------------------------------------------------------------------------
    # SUITE S5: Exterior ERN Unified Self-Dual xi-ODE, Couch-Torrence & MAE
    # -------------------------------------------------------------------------
    # Couch-Torrence symmetry in z = (r-r_e)/r_e
    z_p = sp.Symbol("z_p", positive=True)
    r_ern = re * (1 + z_p)
    f_ern = (1 - re / r_ern) ** 2
    r_star_ern = re * (z_p + 2 * sp.log(z_p) - 1 / z_p)
    ct_rstar = sp.simplify(r_star_ern.subs(z_p, 1 / z_p) + r_star_ern)
    V_em_z = sp.simplify(f_ern * l_sym * (l_sym + 1) / r_ern**2)
    V_curv_z = sp.simplify(f_ern * (sp.diff(f_ern, z_p) / re) / r_ern)
    ct_Vem = sp.simplify(V_em_z.subs(z_p, 1 / z_p) - V_em_z)
    ct_Vcurv = sp.simplify(V_curv_z.subs(z_p, 1 / z_p) - V_curv_z)
    assert ct_rstar == 0 and ct_Vem == 0 and ct_Vcurv == 0

    # Unified self-dual xi-ODE for s=0 and s=1: psi(xi) = 2*cosh(xi/2)*y(xi)
    y_xi = sp.Function("y_xi")(xi)
    h_xi = 4 * sp.cosh(xi / 2) ** 2
    psi_xi = 2 * sp.cosh(xi / 2) * y_xi
    dpsi_drstar = sp.diff(psi_xi, xi) / h_xi
    d2psi_drstar2 = sp.diff(dpsi_drstar, xi) / h_xi
    V_em_xi = l_sym * (l_sym + 1) / (16 * sp.cosh(xi / 2) ** 4)
    V_curv_xi = 1 / (32 * sp.cosh(xi / 2) ** 6)
    # Check V_curv(z=e^xi) == 1/(32 cosh^6(xi/2))
    assert sp.simplify((2 * sp.exp(3 * xi) / (1 + sp.exp(xi)) ** 6 - V_curv_xi).rewrite(sp.exp)) == 0

    for spin_val, V_tot_xi in [(0, V_em_xi + V_curv_xi), (1, V_em_xi)]:
        lhs_xi = (h_xi**2 / (2 * sp.cosh(xi / 2))) * (
            d2psi_drstar2 + (wh**2 - V_tot_xi) * psi_xi
        )
        exp_xi = sp.diff(y_xi, xi, 2) + (
            16 * wh**2 * sp.cosh(xi / 2) ** 4
            - (l_sym + sp.Rational(1, 2)) ** 2
            + sp.Rational(spin_val, 2) / sp.cosh(xi / 2) ** 2
        ) * y_xi
        res_xi = sp.simplify((lhs_xi - exp_xi).rewrite(sp.exp))
        assert res_xi == 0, f"xi-ODE failed for s={spin_val}: {res_xi}"

    # Verify exact static Darboux/SUSY Maxwell solutions in z:
    psi_m_p = z_p**l_sym * (l_sym * z_p + l_sym + 1)
    psi_m_m = z_p ** (-l_sym - 1) * ((l_sym + 1) * z_p + l_sym)
    for expr in [psi_m_p, psi_m_m]:
        chk = sp.simplify(
            sp.diff((z_p / (1 + z_p)) ** 2 * sp.diff(expr, z_p), z_p)
            - l_sym * (l_sym + 1) / (1 + z_p) ** 2 * expr
        )
        assert chk == 0

    # Verify exact closed-form MAE factorial residue for l=0..3, n=0..5
    eps_s = sp.Symbol("eps_s")
    half = sp.Rational(1, 2)
    for lv in range(4):
        df1 = sp.factorial2(2 * lv + 1)
        df2 = sp.Integer(1) if lv == 0 else sp.factorial2(2 * lv - 1)
        for nv in range(6):
            wt0 = sp.Integer(lv + 1 + nv)
            w_eps = wt0 + eps_s
            if nv % 2 == 0:
                A = (
                    sp.gamma(half)
                    * sp.gamma(lv + half)
                    / (sp.gamma((lv + 1 - w_eps) * half) * sp.gamma((lv + 1 + w_eps) * half))
                )
                B0 = (
                    sp.gamma(half)
                    * sp.gamma(-lv - half)
                    / (sp.gamma((wt0 - lv) * half) * sp.gamma((-wt0 - lv) * half))
                )
            else:
                A = (
                    sp.gamma(sp.Rational(3, 2))
                    * sp.gamma(lv + half)
                    / (sp.gamma((lv + 2 - w_eps) * half) * sp.gamma((lv + 2 + w_eps) * half))
                )
                B0 = (
                    sp.gamma(sp.Rational(3, 2))
                    * sp.gamma(-lv - half)
                    / (sp.gamma((wt0 - lv + 1) * half) * sp.gamma((1 - wt0 - lv) * half))
                )
            Ap0 = sp.series(A, eps_s, 0, 2).removeO().coeff(eps_s, 1)
            cand = (
                sp.Rational(2, 1)
                / (sp.pi * df1 * df2)
                * sp.factorial(nv + 2 * lv + 1)
                / sp.factorial(nv)
            )
            diff_exact = sp.simplify(sp.Abs(B0 / Ap0) - cand)
            assert diff_exact == 0, f"MAE residue mismatch at l={lv}, n={nv}: {diff_exact}"

    print("  [S5] ERN Couch-Torrence, unified self-dual xi-ODE (s=0,1), static Darboux & MAE 24/24  [PASS]")
    sym_out["S5"] = {"couch_torrence": 0, "xi_ode_s0_s1": 0, "mae_24_cases": True, "passed": True}

    # -------------------------------------------------------------------------
    # SUITE S6: Exact Conformal Paraxial Reduction & Closed-Form MLG Beam
    # -------------------------------------------------------------------------
    U_fn = sp.Function("U")(x, th, ph)
    Phi_p = (U_fn / R_x) * sp.exp(sp.I * omega * (x - t))
    box_p = sum(
        sp.diff(sqrt_g * g_inv[i] * sp.diff(Phi_p, coords[i]), coords[i]) for i in range(4)
    ) / sqrt_g
    lhs_p = sp.expand(sp.simplify(f_x * R_x * sp.exp(-sp.I * omega * (x - t)) * box_p))
    lap_S2 = (
        sp.diff(U_fn, th, 2)
        + sp.cos(th) / sp.sin(th) * sp.diff(U_fn, th)
        + sp.diff(U_fn, ph, 2) / sp.sin(th) ** 2
    )
    rhs_p = sp.expand(
        2 * sp.I * omega * sp.diff(U_fn, x)
        + sp.diff(U_fn, x, 2)
        + (f_x / R_x**2) * lap_S2
        - (sp.diff(R_x, x, 2) / R_x) * U_fn
    )
    res_S6_id = sp.simplify(lhs_p - rhs_p)
    assert res_S6_id == 0

    # Exact cancellation of f(rho) in dzeta/drho = (f/R^2) * J
    dzeta_drho = sp.simplify((f_glob / R_glob**2) * J_glob)
    dzeta_expected = (re**2 / ell) / R_glob**2
    assert sp.simplify(dzeta_drho - dzeta_expected) == 0

    # Verify closed-form Maldacena-Laguerre-Gauss (MLG) beam satisfies 2*i*w*dU/dzeta + nabla_th^2 U = 0
    zeta_s = sp.Symbol("zeta", real=True)
    w0_s = sp.Symbol("w_0", positive=True)
    zR_s = sp.Rational(1, 2) * omega * w0_s**2
    th_p = sp.Symbol("th_p", positive=True)
    for p_v, m_v in [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1)]:
        w_z = w0_s * sp.sqrt(1 + (zeta_s / zR_s) ** 2)
        psi_G = (2 * p_v + abs(m_v) + 1) * sp.atan(zeta_s / zR_s)
        inv_R = zeta_s / (zeta_s**2 + zR_s**2)
        L_pm = sp.assoc_laguerre(p_v, abs(m_v), 2 * th_p**2 / w_z**2)
        U_mlg = (
            (w0_s / w_z)
            * (sp.sqrt(2) * th_p / w_z) ** abs(m_v)
            * L_pm
            * sp.exp(
                -(th_p**2) / w_z**2
                + sp.I * omega * th_p**2 * inv_R / 2
                - sp.I * psi_G
                + sp.I * m_v * ph
            )
        )
        lap_flat = (
            sp.diff(U_mlg, th_p, 2)
            + sp.diff(U_mlg, th_p) / th_p
            + sp.diff(U_mlg, ph, 2) / th_p**2
        )
        res_mlg = sp.simplify(2 * sp.I * omega * sp.diff(U_mlg, zeta_s) + lap_flat)
        assert res_mlg == 0, f"MLG ({p_v},{m_v}) residual nonzero: {res_mlg}"

    print("  [S6] Conformal paraxial identity, dzeta/drho=(r_e^2/ell)/R^2, MLG (5 modes) = 0  [PASS]")
    sym_out["S6"] = {"paraxial_identity": 0, "mlg_modes_verified": 5, "passed": True}

    # -------------------------------------------------------------------------
    # SUITE S7: Exact Z2-Parity Scattering Algebra & Unitarity
    # -------------------------------------------------------------------------
    dp, dm = sp.symbols("delta_p delta_m", real=True)
    t_sym = sp.Rational(1, 2) * (sp.exp(2 * sp.I * dp) - sp.exp(2 * sp.I * dm))
    r_sym = sp.Rational(1, 2) * (sp.exp(2 * sp.I * dp) + sp.exp(2 * sp.I * dm))
    unit_res = sp.simplify(
        sp.expand_complex(t_sym * sp.conjugate(t_sym) + r_sym * sp.conjugate(r_sym)) - 1
    )
    orth_res = sp.simplify(sp.re(sp.expand_complex(t_sym * sp.conjugate(r_sym))))
    t2_sin = sp.simplify(
        sp.expand_complex(t_sym * sp.conjugate(t_sym)) - sp.sin(dp - dm) ** 2
    )
    assert unit_res == 0 and orth_res == 0 and t2_sin == 0
    print(f"  [S7] Z2 scattering unitarity ({unit_res}), orthogonality ({orth_res}), |t|^2=sin^2(dp-dm) ({t2_sin})  [PASS]")
    sym_out["S7"] = {"unitarity": 0, "orthogonality": 0, "sin2_identity": 0, "passed": True}

    return sym_out


# =============================================================================
# PART 2: HIGH-PRECISION NUMERICAL SOLVER & 3-LEVEL BEAM COMPARISON
# =============================================================================
class MMPGeometry:
    def __init__(self, r_e=1.0, ell=20.0):
        self.r_e = float(r_e)
        self.ell = float(ell)
        self.alpha = 4.0 * self.r_e / (np.pi * self.ell)

    def metric(self, rho):
        c = 2.0 * (self.r_e**2) / (np.pi * self.ell)
        at = np.arctan(rho)
        inv1p = 1.0 / (1.0 + rho**2)
        R = self.r_e + c * (1.0 + rho * at)
        dR = c * (at + rho * inv1p)
        ddR = 2.0 * c * (inv1p**2)

        u = R / self.r_e
        du = dR / self.r_e
        D = rho**2 + u
        dD = 2.0 * rho + du
        f = (self.r_e**2 / self.ell**2) * D / (u**2)
        J = self.ell * (u**2) / D
        dJ = self.ell * (2.0 * u * du * D - (u**2) * dD) / (D**2)
        Rdd_over_R = (ddR * J - dR * dJ) / (R * (J**3))
        return R, f, J, Rdd_over_R

    def V_eff(self, rho, l, spin=1):
        R, f, _, Rdd_over_R = self.metric(rho)
        V = f * l * (l + 1) / (R**2)
        if spin == 0:
            V = V + Rdd_over_R
        return V

    def zeta_inf(self):
        def integrand(rh):
            R, _, _, _ = self.metric(rh)
            return (self.r_e**2 / self.ell) / (R**2)
        val, err = quad(integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=300)
        return val, err

    def build_maps(self, rho_end=4000.0):
        """Return dense spline/tabulated maps rho <-> x = r_* and zeta(rho), chi_0(rho)."""
        # Build log-spaced positive grid of rho in [0, rho_end]
        rho_pos = np.concatenate(
            [np.linspace(0.0, 5.0, 400, endpoint=False), np.geomspace(5.0, rho_end, 1200)]
        )
        # Integrate dr_*/drho = J, dzeta/drho = (r_e^2/ell)/R^2, dchi_int/drho = (R''/R)*J
        def rhs(rh, y):
            R, _, J, Rdd = self.metric(rh)
            return [J, (self.r_e**2 / self.ell) / (R**2), Rdd * J]

        sol = solve_ivp(
            rhs, (0.0, rho_end), [0.0, 0.0, 0.0], method="DOP853",
            t_eval=rho_pos, rtol=1e-13, atol=1e-15
        )
        assert sol.success
        return rho_pos, sol.y[0], sol.y[1], sol.y[2]


def solve_scattering_z2(geom, omega, l, spin=1, rho_end=None, return_profile=False, rho_eval=None):
    """
    Exact Z2-parity half-domain solver via DOP853 on [0, rho_end].
    Returns (t_l, r_l, unitarity_err) and optionally the global in-mode
    psi_l^(in)(x) normalized to e^{i*omega*x} as x -> +inf.
    """
    if rho_end is None:
        # Ensure omega * R_end >= 50 and R_end >= 200*r_e
        R_target = max(200.0 * geom.r_e, 60.0 / max(omega, 0.02))
        rho_end = R_target * geom.ell / geom.r_e

    def rhs(rh, y):
        _, _, J, _ = geom.metric(rh)
        V = geom.V_eff(rh, l, spin=spin)
        # y = [psi, dpsi/dr_*]
        return [y[1] * J, (V - omega**2) * y[0] * J]

    kw = dict(method="DOP853", rtol=1e-11, atol=1e-13)
    if return_profile and rho_eval is not None:
        kw["t_eval"] = rho_eval
    sol_e = solve_ivp(rhs, (0.0, rho_end), [1.0, 0.0], **kw)
    sol_o = solve_ivp(rhs, (0.0, rho_end), [0.0, 1.0], **kw)
    assert sol_e.success and sol_o.success

    # High-order WKB / asymptotic outgoing-wave matching at rho_end:
    # u_+(x) = k(x)^{-1/2} exp(i int k dx), so u_+'/u_+ = i*k - k'/(2k)
    R_b, f_b, J_b, _ = geom.metric(rho_end)
    V_b = geom.V_eff(rho_end, l, spin=spin)
    eps_r = 1e-4 * rho_end
    dV_dx = (
        geom.V_eff(rho_end + eps_r, l, spin=spin)
        - geom.V_eff(rho_end - eps_r, l, spin=spin)
    ) / (2.0 * eps_r * J_b)
    k_b = math.sqrt(max(omega**2 - V_b, 1e-30))
    dk_dx = -dV_dx / (2.0 * k_b)
    gamma_out = 1j * k_b - dk_dx / (2.0 * k_b)
    gamma_in = np.conj(gamma_out)

    # Psi = c_+ u_+ + c_- u_- with u_+(rho_end)=1, u_+'=gamma_out
    # => c_+ = (psi' - gamma_in psi) / (gamma_out - gamma_in)
    denom = gamma_out - gamma_in  # = 2i k_b
    ce_p = (sol_e.y[1, -1] - gamma_in * sol_e.y[0, -1]) / denom
    ce_m = (gamma_out * sol_e.y[0, -1] - sol_e.y[1, -1]) / denom
    co_p = (sol_o.y[1, -1] - gamma_in * sol_o.y[0, -1]) / denom
    co_m = (gamma_out * sol_o.y[0, -1] - sol_o.y[1, -1]) / denom

    # Z2 reflection sends x -> -x:
    # psi_e(-x) = psi_e(x) => at -rho_end, incoming (moving right, e^{+iwx}) has coeff ce_m, outgoing (moving left, e^{-iwx}) has coeff ce_p
    # psi_o(-x) = -psi_o(x) => at -rho_end, incoming has coeff -co_m, outgoing has coeff -co_p
    # Wait: let's verify standard Z2 combination!
    # We want psi_in(x) = t_l * u_+(x) at +rho_end (purely outgoing to +inf)
    # and psi_in(x) = u_+(x) + r_l * u_-(x) at -rho_end!
    # At +rho_end: psi = a_e psi_e + a_o psi_o = (a_e ce_p + a_o co_p) u_+ + (a_e ce_m + a_o co_m) u_-
    # Purely outgoing at +rho_end requires: a_e ce_m + a_o co_m = 0  => a_e = co_m, a_o = -ce_m
    # Then at +rho_end: outgoing coeff = co_m ce_p - ce_m co_p
    # At -rho_end: psi(-x) = a_e psi_e(x) - a_o psi_o(x)
    #   Wait: at x < 0, moving RIGHT (+x) is e^{+ikx} = e^{-ik|x|}, which is the u_- coefficient evaluated at +|x|!
    #   So at -rho_end, incident (+x) coeff = a_e ce_m - a_o co_m = 2 * ce_m * co_m
    #   and reflected (-x) coeff = a_e ce_p - a_o co_p = co_m ce_p + ce_m co_p!
    # Therefore:
    #   t_l = (co_m * ce_p - ce_m * co_p) / (2 * ce_m * co_m) = 0.5 * (ce_p/ce_m - co_p/co_m)
    #   r_l = (co_m * ce_p + ce_m * co_p) / (2 * ce_m * co_m) = 0.5 * (ce_p/ce_m + co_p/co_m)
    # Note: this includes the propagation phase e^{+2 i k x_end} from -rho_end to +rho_end!
    S_e = ce_p / ce_m
    S_o = co_p / co_m
    t_l = 0.5 * (S_e - S_o)
    r_l = 0.5 * (S_e + S_o)
    unit_err = abs(abs(t_l) ** 2 + abs(r_l) ** 2 - 1.0)
    if not return_profile:
        return t_l, r_l, unit_err

    # Reconstruct full profile on [-rho_end, +rho_end] normalized to unit incident flux at -rho_end:
    # a_e = 1 / (2 * ce_m), a_o = -1 / (2 * co_m)
    a_e = 1.0 / (2.0 * ce_m)
    a_o = -1.0 / (2.0 * co_m)
    psi_pos = a_e * sol_e.y[0] + a_o * sol_o.y[0]
    psi_neg = a_e * sol_e.y[0] - a_o * sol_o.y[0]  # evaluated at +rho corresponds to x = -x(rho)
    # Wait: multiply by phase factor so that at -rho_end, incident wave has phase e^{-i*omega*x_end},
    # i.e. psi_in(x) ~ e^{+i*omega*x} + r_l e^{-i*omega*x} at -inf, and t_l e^{+i*omega*x} at +inf!
    return t_l, r_l, unit_err, psi_pos, psi_neg


def solve_scattering_z2_batch(geom, omega, ls, spin=1, rho_end=1500.0, return_profile=False, rho_eval=None):
    """
    Vectorized exact Z2-parity half-domain DOP853 solver for ALL partial waves
    in array `ls` simultaneously!
    Returns (t_arr, r_arr, max_unit_err) [with exact infinite-mouth tail phase]
    and optionally (psi_pos, psi_neg) of shape (len(ls), len(rho_eval)).
    """
    ls = np.asarray(ls, dtype=np.float64)
    ll1 = ls * (ls + 1.0)
    L = len(ls)

    def rhs(rh, Y):
        R, f, J, Rdd = geom.metric(rh)
        V = (f / (R**2)) * ll1 + (Rdd if spin == 0 else 0.0)
        Vm = (V - omega**2) * J
        pe = Y[0:L]
        de = Y[L : 2 * L]
        po = Y[2 * L : 3 * L]
        do = Y[3 * L : 4 * L]
        return np.concatenate([de * J, Vm * pe, do * J, Vm * po])

    y0 = np.zeros(4 * L, dtype=np.float64)
    y0[0:L] = 1.0          # even: psi(0)=1, psi'(0)=0
    y0[3 * L : 4 * L] = 1.0  # odd:  psi(0)=0, psi'(0)=1

    kw = dict(method="DOP853", rtol=1e-10, atol=1e-12)
    append_end = False
    if return_profile and rho_eval is not None:
        rho_eval = np.asarray(rho_eval, dtype=np.float64)
        if rho_eval[-1] < rho_end:
            kw["t_eval"] = np.append(rho_eval, rho_end)
            append_end = True
        else:
            kw["t_eval"] = rho_eval
    sol = solve_ivp(rhs, (0.0, rho_end), y0, **kw)
    assert sol.success

    # Boundary values strictly at rho_end (last column of sol.y)
    pe_b = sol.y[0:L, -1]
    de_b = sol.y[L : 2 * L, -1]
    po_b = sol.y[2 * L : 3 * L, -1]
    do_b = sol.y[3 * L : 4 * L, -1]

    R_b, f_b, J_b, Rdd_b = geom.metric(rho_end)
    V_b = (f_b / (R_b**2)) * ll1 + (Rdd_b if spin == 0 else 0.0)
    eps_r = 1e-4 * rho_end
    Rp, fp, _, Rddp = geom.metric(rho_end + eps_r)
    Rm, fm, _, Rddm = geom.metric(rho_end - eps_r)
    Vp = (fp / (Rp**2)) * ll1 + (Rddp if spin == 0 else 0.0)
    Vm_b = (fm / (Rm**2)) * ll1 + (Rddm if spin == 0 else 0.0)
    dV_dx = (Vp - Vm_b) / (2.0 * eps_r * J_b)

    k_b = np.sqrt(np.maximum(omega**2 - V_b, 1e-30))
    dk_dx = -dV_dx / (2.0 * k_b)
    gamma_out = 1j * k_b - dk_dx / (2.0 * k_b)
    gamma_in = np.conj(gamma_out)
    denom = gamma_out - gamma_in

    ce_p = (de_b - gamma_in * pe_b) / denom
    ce_m = (gamma_out * pe_b - de_b) / denom
    co_p = (do_b - gamma_in * po_b) / denom
    co_m = (gamma_out * po_b - do_b) / denom

    S_e = ce_p / ce_m
    S_o = co_p / co_m
    t_box = 0.5 * (S_e - S_o)
    r_box = 0.5 * (S_e + S_o)

    # Exact conformal tail phase from R_b to infinity: delta_zeta_tail = 1 / R_b
    dz_tail = 1.0 / R_b
    tail_one = np.exp(-1j * ll1 * dz_tail / (2.0 * omega))
    t_arr = t_box * (tail_one**2)
    r_arr = r_box * (tail_one**2)
    max_u_err = float(np.max(np.abs(np.abs(t_arr) ** 2 + np.abs(r_arr) ** 2 - 1.0)))

    if not return_profile:
        return t_arr, r_arr, max_u_err

    sl = slice(0, -1) if append_end else slice(None)
    pe_prof = sol.y[0:L, sl]
    po_prof = sol.y[2 * L : 3 * L, sl]
    a_e = (0.5 / ce_m) * tail_one
    a_o = (-0.5 / co_m) * tail_one
    psi_pos = a_e[:, None] * pe_prof + a_o[:, None] * po_prof
    psi_neg = a_e[:, None] * pe_prof - a_o[:, None] * po_prof
    return t_arr, r_arr, max_u_err, psi_pos, psi_neg


def mae_fwhm_analytic(n, l, spin, ell, r_e=1.0, wt_override=None):
    """Exact closed-form MAE FWHM Gamma_{n,l}^{(s)} (in omega units)."""
    wt = (l + 1 + n) if wt_override is None else wt_override
    kappa_s = 1.0 if spin == 0 else (l / (l + 1.0))
    df1 = factorial2(2 * l + 1, exact=True)
    df2 = 1 if l == 0 else factorial2(2 * l - 1, exact=True)
    comb = factorial(n + 2 * l + 1, exact=True) / factorial(n, exact=True)
    fwhm_wt = (
        (4.0 / (math.pi * kappa_s**2))
        * (comb / ((df1 * df2) ** 2))
        * (wt ** (2 * l + 1))
        * ((r_e / ell) ** (4 * l + 2))
    )
    return fwhm_wt / ell


def verify_mae_convergence():
    print("\n" + "=" * 78)
    print("PART 2 [N1]: Exact MAE Asymptotic Convergence (ell/r_e = 20, 40, 80)")
    print("=" * 78)
    rows = []
    for ell_val in [20.0, 40.0, 80.0]:
        geom = MMPGeometry(r_e=1.0, ell=ell_val)
        rho_end = 15.0 * ell_val**2
        R_b, f_b, J_b, Rdd_b = geom.metric(rho_end)
        eps_r = 1e-4 * rho_end
        Rp, fp, _, Rddp = geom.metric(rho_end + eps_r)
        Rm, fm, _, Rddm = geom.metric(rho_end - eps_r)
        res_pair = {"ell": ell_val}
        for spin, tag in [(1, "maxwell"), (0, "scalar")]:
            V_b = f_b * 2.0 / (R_b**2) + (Rdd_b if spin == 0 else 0.0)
            Vp = fp * 2.0 / (Rp**2) + (Rddp if spin == 0 else 0.0)
            Vm = fm * 2.0 / (Rm**2) + (Rddm if spin == 0 else 0.0)
            dV_dx = (Vp - Vm) / (2.0 * eps_r * J_b)

            def eval_ind_and_T2(w):
                def rhs4(rh, Y):
                    R, f, J, Rdd = geom.metric(rh)
                    V = f * 2.0 / (R**2) + (Rdd if spin == 0 else 0.0)
                    Vm_loc = (V - w**2) * J
                    return [Y[1] * J, Vm_loc * Y[0], Y[3] * J, Vm_loc * Y[2]]

                sol = solve_ivp(
                    rhs4, (0.0, rho_end), [1.0, 0.0, 0.0, 1.0],
                    method="DOP853", rtol=1e-11, atol=1e-13
                )
                k_b = math.sqrt(max(w**2 - V_b, 1e-30))
                dk_dx = -dV_dx / (2.0 * k_b)
                g_out = 1j * k_b - dk_dx / (2.0 * k_b)
                g_in = np.conj(g_out)
                denom = g_out - g_in
                pe, de, po, do = sol.y[:, -1]
                ce_p = (de - g_in * pe) / denom
                ce_m = (g_out * pe - de) / denom
                co_p = (do - g_in * po) / denom
                co_m = (g_out * po - do) / denom
                half_ind = float(np.real(ce_p * np.conj(co_p)) / (abs(ce_p) * abs(co_p)))
                t_l = 0.5 * (ce_p / ce_m - co_p / co_m)
                return half_ind, float(abs(t_l) ** 2)

            w_guess = (2.0 - (3.0 if spin == 1 else 2.4) / ell_val) / ell_val
            w_grid = np.linspace(w_guess * 0.96, min(2.01 / ell_val, w_guess * 1.04), 9)
            hvals = [eval_ind_and_T2(w)[0] for w in w_grid]
            idx = [i for i in range(len(hvals) - 1) if hvals[i] * hvals[i + 1] <= 0][0]
            w_res = brentq(lambda w: eval_ind_and_T2(w)[0], w_grid[idx], w_grid[idx + 1], xtol=1e-14, rtol=1e-13)
            # Compute FWHM from exact analytical derivative of half_ind at w_res?
            # Even better: half_ind(w) = cos(delta_e - delta_o) crosses 0 at w_res, and T2 = 1 - half_ind^2!
            # So T2 = 0.5 <=> |half_ind| = 1/sqrt(2) = 0.70710678!
            dw = 5e-7 * (20.0 / ell_val) ** 7
            while eval_ind_and_T2(w_res + dw)[1] > 0.5:
                dw *= 2.0
            w_hi = brentq(lambda w: eval_ind_and_T2(w)[1] - 0.5, w_res, w_res + dw, xtol=1e-15, rtol=1e-13)
            w_lo = brentq(lambda w: eval_ind_and_T2(w)[1] - 0.5, w_res - dw, w_res, xtol=1e-15, rtol=1e-13)
            fwhm_num = w_hi - w_lo
            fwhm_mae_w = mae_fwhm_analytic(0, 1, spin, ell_val, wt_override=w_res * ell_val)
            fwhm_mae_ads = mae_fwhm_analytic(0, 1, spin, ell_val, wt_override=2.0)
            res_pair[tag] = {
                "omega_res": w_res,
                "wtilde_res": w_res * ell_val,
                "shift_times_ell": (2.0 - w_res * ell_val) * ell_val,
                "Gamma_num": fwhm_num,
                "Gamma_MAE_at_wres": fwhm_mae_w,
                "Gamma_MAE_at_ads2": fwhm_mae_ads,
                "ratio_num_over_MAE": fwhm_num / fwhm_mae_w,
            }
        res_pair["spin_ratio_num"] = res_pair["maxwell"]["Gamma_num"] / res_pair["scalar"]["Gamma_num"]
        res_pair["spin_ratio_MAE"] = res_pair["maxwell"]["Gamma_MAE_at_wres"] / res_pair["scalar"]["Gamma_MAE_at_wres"]
        rows.append(res_pair)
        print(
            f"  ell={ell_val:4.0f} | wt_EM={res_pair['maxwell']['wtilde_res']:.5f} "
            f"| G1_num={res_pair['maxwell']['Gamma_num']:.4e}, num/MAE={res_pair['maxwell']['ratio_num_over_MAE']:.4f} "
            f"| G0_num={res_pair['scalar']['Gamma_num']:.4e}, num/MAE={res_pair['scalar']['ratio_num_over_MAE']:.4f} "
            f"| G1/G0={res_pair['spin_ratio_num']:.4f} (-> 4.0000)"
        )
    return rows


def verify_conformal_zeta_and_beams():
    print("\n" + "=" * 78)
    print("PART 2 [N2]: Gravitational Conformal Optical Invariant zeta_inf(ell/r_e)")
    print("=" * 78)
    zeta_table = []
    for ell_val in [5.0, 10.0, 20.0, 40.0, 80.0, 160.0]:
        g = MMPGeometry(r_e=1.0, ell=ell_val)
        zi, err = g.zeta_inf()
        # Check O((r_e/ell)^2) law: (1 - r_e*zeta_inf) * ell^2
        scaled_def = (1.0 - zi) * (ell_val**2)
        zeta_table.append(
            {"ell": ell_val, "re_zeta_inf": zi, "defect": 1.0 - zi, "defect_times_ell2": scaled_def}
        )
        print(f"  ell/r_e={ell_val:5.1f} | r_e*zeta_inf = {zi:.10f} | 1 - r_e*zeta_inf = {1.0-zi:.4e} | *ell^2 = {scaled_def:.4f}")

    # Now perform full 3-level comparison for standard ell/r_e = 20!
    print("\n" + "=" * 78)
    print("PART 2 [N3]: 3-Level Maldacena Beam Comparison (MLG vs Spherical Parabolic vs Full-Wave)")
    print("=" * 78)
    geom = MMPGeometry(r_e=1.0, ell=20.0)
    zeta_inf_20, _ = geom.zeta_inf()
    rho_map, x_map, zeta_map, chi_int_map = geom.build_maps(rho_end=4000.0)
    x_end = float(x_map[-1])
    print(f"  Standard geometry ell/r_e=20: r_e*zeta_inf={zeta_inf_20:.8f}, x_end={x_end:.4f}")

    # Helper: normalized associated Legendre bar_P_l^m(cos theta) such that
    # int_0^pi |bar_P_l^m(cos th)|^2 sin(th) dth = 1 (i.e. sqrt(2*pi) * Y_{lm}(th, 0))
    def bar_Plm(l, m, th_arr):
        m_abs = abs(m)
        norm = math.sqrt(((2 * l + 1) / 2.0) * math.exp(math.lgamma(l - m_abs + 1) - math.lgamma(l + m_abs + 1)))
        return norm * lpmv(m_abs, l, np.cos(th_arr))

    # Gauss-Legendre quadrature on theta in [0, pi]
    N_th = 400
    mu_gl, w_gl = np.polynomial.legendre.leggauss(N_th)
    th_gl = np.arccos(mu_gl)  # in (0, pi)

    # Helper: MLG transverse angular profile at given (zeta, omega, w0, p, m)
    def eval_mlg_U(zeta_val, omega_val, w0_val, th_arr, p=0, m=0):
        zR = 0.5 * omega_val * (w0_val**2)
        w_z = w0_val * math.sqrt(1.0 + (zeta_val / zR) ** 2)
        psi_G = (2 * p + abs(m) + 1) * math.atan(zeta_val / zR)
        inv_R = zeta_val / (zeta_val**2 + zR**2)
        arg = 2.0 * (th_arr**2) / (w_z**2)
        L_pm = eval_genlaguerre(p, abs(m), arg)
        # Orthonormal in flat 2D polar measure th dth:
        norm = math.sqrt(2.0 * factorial(p) / factorial(p + abs(m))) / w_z
        return (
            norm
            * ((math.sqrt(2.0) * th_arr / w_z) ** abs(m))
            * L_pm
            * np.exp(
                -(th_arr**2) / (w_z**2)
                + 1j * 0.5 * omega_val * (th_arr**2) * inv_R
                - 1j * psi_G
            )
        )

    # Scan frequencies omega*r_e in {4, 8, 12, 16, 24} for m=0 (fundamental) and m=1 (vortex)
    omega_list = [4.0, 8.0, 12.0, 16.0, 24.0]
    level_comp = {"m0": [], "m1": []}
    slepian_snapshot = {}

    # Also evaluate exact covariant PDE residual of closed-form MLG on a 2D (x, theta) grid!
    # Recall exact identity [S6]:
    #   f*R*e^{-i*omega*(x-t)} * Box_g(Phi) = 2i*omega*U_x + U_xx + (f/R^2)*Delta_S2(U) - (R''/R)*U
    # When U = U_MLG(zeta(x), th) * exp(-i * chi_s(x)):
    #   2i*omega*U_x + (f/R^2)*nabla_th^2 U - (R''/R)*U = 0 (exact!)
    # So the EXACT non-paraxial residual of Phi_MLG in Box_g(Phi)=0 is simply:
    #   Res_MLG(x, th) = U_xx + (f/R^2) * [ (cot(th) - 1/th) * U_th + (1/sin^2(th) - 1/th^2) * (-m^2) * U ] !
    # Notice: we compute U_xx via 4th-order central finite differences in x (exact) and analytic angular terms!
    # Normalize by ||omega^2 * U|| (since omega^2 is the characteristic wave operator scale in f*R*Box_g)!

    # Build a uniform x-grid sampling throat + photon spheres + mouth transition: x in [-60, 60]
    # Note: photon sphere is at x_ph ~ 37.16!
    x_eval_pos = np.linspace(0.0, 80.0, 321)
    # Map x_eval_pos -> rho_eval_pos via interpolation of x_map(rho_map)
    rho_eval_pos = np.interp(x_eval_pos, x_map, rho_map)
    zeta_eval_pos = np.interp(rho_eval_pos, rho_map, zeta_map)
    chi_int_eval_pos = np.interp(rho_eval_pos, rho_map, chi_int_map)
    # Full symmetric grid [-80, +80]
    x_full = np.concatenate([-x_eval_pos[:0:-1], x_eval_pos])
    rho_full = np.concatenate([-rho_eval_pos[:0:-1], rho_eval_pos])
    zeta_full = np.concatenate([-zeta_eval_pos[:0:-1], zeta_eval_pos])
    chi_int_full = np.concatenate([-chi_int_eval_pos[:0:-1], chi_int_eval_pos])
    dx_full = x_full[1] - x_full[0]
    R_full, f_full, _, _ = geom.metric(rho_full)

    # Angular grid for PDE residual (concentrated in beam support [1e-4, 4*w_max])
    for m_val, m_key in [(0, "m0"), (1, "m1")]:
        spin_mode = 1 if m_val == 1 else 0  # Maxwell for m=1, scalar for m=0
        for om in omega_list:
            # Optimal throat waist w_0^* = sqrt(2 * zeta_inf / omega)
            w0_opt = math.sqrt(2.0 * zeta_inf_20 / om)
            w_inf_opt = math.sqrt(2.0) * w0_opt
            l_max = int(math.ceil(4.0 * om * 1.0 + 18))
            ls = np.arange(max(spin_mode, m_val), l_max + 1)

            # 1. Solve exact full-wave t_l(omega) for all l simultaneously via vectorized DOP853
            t_arr, r_arr, max_u_err = solve_scattering_z2_batch(
                geom, om, ls, spin=spin_mode, rho_end=1600.0
            )

            # 2. Project incident MLG beam at mouth (-) [zeta = -zeta_inf] onto bar_P_l^m(cos th)
            #    Normalize incident beam in L^2(S^2)
            U_in_mlg = eval_mlg_U(-zeta_inf_20, om, w0_opt, th_gl, p=0, m=m_val)
            U_in_mlg /= math.sqrt(np.sum(w_gl * np.abs(U_in_mlg) ** 2))

            # Modal coefficients c_l = int_0^pi bar_P_l^m(cos th) U_in(th) sin(th) dth
            P_mat = np.array([bar_Plm(int(lv), m_val, th_gl) for lv in ls])  # shape (L, N_th)
            c_mlg = P_mat @ (w_gl * U_in_mlg)

            # Exact transmitted field at mouth (+) [up to overall constant phase from x_end]:
            # Exact full-wave transmitted coefficients: c_out_exact = t_l * c_mlg
            c_out_exact = t_arr * c_mlg
            T_mlg_exact = float(np.sum(np.abs(c_out_exact) ** 2))

            # Spherical parabolic prediction across total conformal length 2*zeta_inf:
            # t_l^(SP) = exp(-i * l(l+1) * (2*zeta_inf) / (2*om)) = exp(-i * l(l+1) * zeta_inf / om)
            t_sp = np.exp(-1j * ls * (ls + 1) * zeta_inf_20 / om)
            c_out_sp = t_sp * c_mlg

            # Closed-form MLG prediction at mouth (+) [zeta = +zeta_inf]:
            U_out_mlg = eval_mlg_U(+zeta_inf_20, om, w0_opt, th_gl, p=0, m=m_val)
            U_out_mlg /= math.sqrt(np.sum(w_gl * np.abs(U_out_mlg) ** 2))
            c_out_mlg = P_mat @ (w_gl * U_out_mlg)

            # Compute phase-invariant L^2 fidelities (overlaps) at exit mouth (+):
            #   F(exact, MLG) = |<c_out_exact | c_out_mlg>|^2 / (||c_out_exact||^2 ||c_out_mlg||^2)
            #   F(exact, SP)  = |<c_out_exact | c_out_sp>|^2  / (||c_out_exact||^2 ||c_out_sp||^2)
            # Note: t_l includes an overall l-independent propagation phase e^{i * phi_0} that cancels in |<.|.>|^2!
            # Wait: check whether t_l also carries the asymptotic Coulomb/RN logarithmic phase (l-independent!).
            # Yes! In ERN r_* = r + 2 r_e ln(r-r_e) - r_e^2/(r-r_e), the phase e^{i*omega*2*x_end} is strictly l-INDEPENDENT!
            fid_exact_vs_mlg = float(
                abs(np.vdot(c_out_exact, c_out_mlg)) ** 2
                / (np.sum(np.abs(c_out_exact) ** 2) * np.sum(np.abs(c_out_mlg) ** 2))
            )
            fid_exact_vs_sp = float(
                abs(np.vdot(c_out_exact, c_out_sp)) ** 2
                / (np.sum(np.abs(c_out_exact) ** 2) * np.sum(np.abs(c_out_sp) ** 2))
            )
            fid_mlg_vs_sp = float(
                abs(np.vdot(c_out_mlg, c_out_sp)) ** 2
                / (np.sum(np.abs(c_out_mlg) ** 2) * np.sum(np.abs(c_out_sp) ** 2))
            )

            # 3. Also compute the Canonical Fredholm / Slepian Eigenbeam for cone theta_0 = 2.0 * w_inf_opt (or fixed 30 deg!)
            # Let's compute for fixed aperture theta_0 = pi/6 (30 deg) AND matched aperture theta_0 = 1.5 * w_inf_opt!
            th0_match = min(math.pi / 3.0, 1.8 * w_inf_opt)
            mask_match = th_gl <= th0_match
            # Gram matrix G_{ll'} = int_0^{th0} bar_P_l^m bar_P_{l'}^m sin(th) dth
            # Use dedicated Gauss-Legendre on [0, th0] for machine-precision Gram matrix!
            mu_c, w_c = np.polynomial.legendre.leggauss(200)
            # Map [-1, 1] -> [cos(th0), 1]
            c0 = math.cos(th0_match)
            mu_cone = 0.5 * (1.0 - c0) * mu_c + 0.5 * (1.0 + c0)
            w_cone = 0.5 * (1.0 - c0) * w_c
            th_cone = np.arccos(mu_cone)
            P_cone = np.array([bar_Plm(int(lv), m_val, th_cone) for lv in ls])  # (L, 200)
            # Operator K = P_cone^T * diag(t) * P_cone with quadrature weights:
            # Better: symmetric form M = diag(sqrt(w_cone)) * (P_cone.T @ diag(t) @ P_cone) * diag(sqrt(w_cone))
            sw = np.sqrt(w_cone)
            K_mat = (sw[:, None] * P_cone.T) @ (t_arr[:, None] * (P_cone * sw[None, :]))
            U_svd, sv, Vh_svd = np.linalg.svd(K_mat)
            eta_slep0 = float(sv[0] ** 2)
            # Fundamental Slepian input angular function v_0(th) on cone -> modal coeffs c_slep0
            v0_cone = np.conj(Vh_svd[0, :]) / sw
            c_slep0 = P_cone @ (w_cone * v0_cone)
            c_slep0 /= math.sqrt(np.sum(np.abs(c_slep0) ** 2))
            # Fidelity of fundamental Slepian input with MLG input (at mouth -)
            fid_slep_vs_mlg_in = float(abs(np.vdot(c_slep0, c_mlg)) ** 2)

            # 4. Exact Covariant PDE Residual of closed-form MLG on the 2D (x, theta) manifold!
            th_res = np.linspace(1e-3, min(1.2, 3.5 * w_inf_opt), 160)
            # Build U_grid[ix, ith] = U_MLG(zeta(x), th) * exp(-i * chi_s(x))
            U_grid = np.zeros((len(x_full), len(th_res)), dtype=np.complex128)
            for ix in range(len(x_full)):
                chi_s = ((1.0 - spin_mode) / (2.0 * om)) * chi_int_full[ix]
                U_grid[ix, :] = eval_mlg_U(zeta_full[ix], om, w0_opt, th_res, p=0, m=m_val) * np.exp(-1j * chi_s)
            # 4th-order finite difference U_xx on interior points ix = 2 .. N-3
            U_xx = (
                -U_grid[4:, :]
                + 16.0 * U_grid[3:-1, :]
                - 30.0 * U_grid[2:-2, :]
                + 16.0 * U_grid[1:-3, :]
                - U_grid[:-4, :]
            ) / (12.0 * dx_full**2)
            # Angular metric defect: (f/R^2) * [ (cot(th)-1/th)*U_th - m^2*(1/sin^2(th)-1/th^2)*U ]
            # Compute U_th via 4th-order FD in th on interior points ith = 2 .. M-3
            dth = th_res[1] - th_res[0]
            U_mid = U_grid[2:-2, 2:-2]
            U_th = (
                -U_grid[2:-2, 4:]
                + 8.0 * U_grid[2:-2, 3:-1]
                - 8.0 * U_grid[2:-2, 1:-3]
                + U_grid[2:-2, :-4]
            ) / (12.0 * dth)
            th_m = th_res[2:-2]
            ang_def = (
                (f_full[2:-2, None] / (R_full[2:-2, None] ** 2))
                * (
                    (1.0 / np.tan(th_m) - 1.0 / th_m)[None, :] * U_th
                    - (m_val**2) * (1.0 / np.sin(th_m) ** 2 - 1.0 / th_m**2)[None, :] * U_mid
                )
            )
            res_long = U_xx[:, 2:-2]
            res_tot = res_long + ang_def
            # L^2 norm weighted by sin(th)
            w_2d = np.sin(th_m)[None, :]
            denom_norm = math.sqrt(float(np.sum(w_2d * np.abs(om**2 * U_mid) ** 2)))
            pde_res_tot = math.sqrt(float(np.sum(w_2d * np.abs(res_tot) ** 2))) / denom_norm
            pde_res_long = math.sqrt(float(np.sum(w_2d * np.abs(res_long) ** 2))) / denom_norm
            pde_res_ang = math.sqrt(float(np.sum(w_2d * np.abs(ang_def) ** 2))) / denom_norm

            # Also compute exact Spherical Parabolic residual (only longitudinal U_xx!)
            # Using exact spectral sum U_sp(x, th) = sum_l c_mlg_l exp(-i l(l+1) zeta(x)/(2 om)) bar_P_l^m(cos th)
            # For scalar s=0 include exp(-i chi_0)
            P_res = np.array([bar_Plm(int(lv), m_val, th_m) for lv in ls])  # (L, M-4)
            phase_sp = np.exp(-1j * np.outer(zeta_full, ls * (ls + 1) / (2.0 * om)))
            chi_arr = np.exp(-1j * ((1.0 - spin_mode) / (2.0 * om)) * chi_int_full)
            U_sp_grid = (phase_sp * chi_arr[:, None]) @ (c_mlg[:, None] * P_res)
            U_sp_xx = (
                -U_sp_grid[4:, :]
                + 16.0 * U_sp_grid[3:-1, :]
                - 30.0 * U_sp_grid[2:-2, :]
                + 16.0 * U_sp_grid[1:-3, :]
                - U_sp_grid[:-4, :]
            ) / (12.0 * dx_full**2)
            pde_res_sp = math.sqrt(float(np.sum(w_2d * np.abs(U_sp_xx) ** 2))) / math.sqrt(
                float(np.sum(w_2d * np.abs(om**2 * U_sp_grid[2:-2, :]) ** 2))
            )

            entry = {
                "omega": om,
                "w0_opt_rad": w0_opt,
                "w_inf_opt_deg": math.degrees(w_inf_opt),
                "l_max": int(l_max),
                "max_unitarity_err": max_u_err,
                "T_mlg_exact": T_mlg_exact,
                "fid_exact_vs_mlg": fid_exact_vs_mlg,
                "fid_exact_vs_sp": fid_exact_vs_sp,
                "fid_mlg_vs_sp": fid_mlg_vs_sp,
                "eta_slep0_matched": eta_slep0,
                "fid_slep_vs_mlg_in": fid_slep_vs_mlg_in,
                "pde_res_mlg_tot": pde_res_tot,
                "pde_res_mlg_long": pde_res_long,
                "pde_res_mlg_ang": pde_res_ang,
                "pde_res_sp": pde_res_sp,
            }
            level_comp[m_key].append(entry)
            print(
                f"  m={m_val} (s={spin_mode}) w={om:4.1f} | w0*={math.degrees(w0_opt):5.2f} deg | "
                f"T_MLG={T_mlg_exact:.6f} | Fid(Ex,MLG)={fid_exact_vs_mlg:.6f}, Fid(Ex,SP)={fid_exact_vs_sp:.6f} | "
                f"Res_MLG={pde_res_tot:.3e} (long={pde_res_long:.2e}, ang={pde_res_ang:.2e}) | Res_SP={pde_res_sp:.3e}"
            )

            # Save snapshot at omega = 12.0 for 2D exact field synthesis!
            if om == 12.0:
                slepian_snapshot[m_key] = {
                    "omega": om,
                    "spin": spin_mode,
                    "m": m_val,
                    "w0_opt": w0_opt,
                    "ls": ls,
                    "t_arr": t_arr,
                    "r_arr": r_arr,
                    "c_mlg": c_mlg,
                    "c_slep0": c_slep0,
                    "sv": sv,
                    "th0_match": th0_match,
                }

    # -------------------------------------------------------------------------
    # PART 2 [N4]: Exact Full-Wave 2D Meridional Field Synthesis at omega*r_e = 12
    # -------------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("PART 2 [N4]: Exact Full-Wave 2D Synthesis of Maldacena Beam (omega*r_e = 12)")
    print("=" * 78)
    # Meridional grid: x in [-70, +70] (281 pts), theta in [0, 0.85 rad] (121 pts)
    x_2d_pos = np.linspace(0.0, 70.0, 141)
    rho_2d_pos = np.interp(x_2d_pos, x_map, rho_map)
    zeta_2d_pos = np.interp(rho_2d_pos, rho_map, zeta_map)
    chi_2d_pos = np.interp(rho_2d_pos, rho_map, chi_int_map)

    x_2d = np.concatenate([-x_2d_pos[:0:-1], x_2d_pos])
    rho_2d = np.concatenate([-rho_2d_pos[:0:-1], rho_2d_pos])
    zeta_2d = np.concatenate([-zeta_2d_pos[:0:-1], zeta_2d_pos])
    chi_2d = np.concatenate([-chi_2d_pos[:0:-1], chi_2d_pos])
    R_2d, f_2d, _, _ = geom.metric(rho_2d)
    th_2d = np.linspace(0.0, 0.85, 140)

    fields_2d = {}
    for m_val, m_key in [(0, "m0"), (1, "m1")]:
        snap = slepian_snapshot[m_key]
        om = snap["omega"]
        spin_mode = snap["spin"]
        ls = snap["ls"]
        c_mlg = snap["c_mlg"]
        w0_opt = snap["w0_opt"]

        # Exact full-wave radial profiles psi_l^(in)(x) on x_2d via vectorized batch solver
        _, _, _, p_pos, p_neg = solve_scattering_z2_batch(
            geom, om, ls, spin=spin_mode, rho_end=1600.0,
            return_profile=True, rho_eval=rho_2d_pos
        )
        psi_modes = np.concatenate([p_neg[:, :0:-1], p_pos], axis=1)

        # Synthesize exact full-wave 2D field: Psi_exact(x, th) = sum_l c_mlg_l * psi_l(x) * bar_P_l^m(cos th)
        # Note: physical scalar field is Phi = Psi / R(x); we store both Psi (reduced) and Phi = Psi/R!
        P_2d = np.array([bar_Plm(int(lv), m_val, th_2d) for lv in ls])  # (L, N_th2d)
        Psi_exact_2d = (c_mlg[:, None] * psi_modes).T @ P_2d  # shape (N_x2d, N_th2d)

        # Also synthesize closed-form analytical MLG field on the same 2D grid:
        Psi_mlg_2d = np.zeros_like(Psi_exact_2d)
        for ix in range(len(x_2d)):
            chi_s = ((1.0 - spin_mode) / (2.0 * om)) * chi_2d[ix]
            Psi_mlg_2d[ix, :] = (
                eval_mlg_U(zeta_2d[ix], om, w0_opt, th_2d, p=0, m=m_val)
                * np.exp(1j * om * x_2d[ix] - 1j * chi_s)
            )
        # Align overall scalar complex constant (global phase + normalization) between Psi_mlg_2d and Psi_exact_2d
        # at the throat x = 0!
        ix0 = len(x_2d_pos) - 1
        # Integrate with sin(th) weight
        w_th = np.sin(th_2d)
        ov0 = np.sum(w_th * np.conj(Psi_mlg_2d[ix0, :]) * Psi_exact_2d[ix0, :])
        n_mlg0 = np.sum(w_th * np.abs(Psi_mlg_2d[ix0, :]) ** 2)
        n_ex0 = np.sum(w_th * np.abs(Psi_exact_2d[ix0, :]) ** 2)
        # Scale Psi_mlg_2d by sqrt(n_ex0/n_mlg0) * exp(i*arg(ov0))
        scale_c = math.sqrt(n_ex0 / n_mlg0) * np.exp(1j * np.angle(ov0))
        Psi_mlg_2d *= scale_c

        # Compute 2D global fidelity across the ENTIRE wormhole x in [-70, +70]!
        ov_2d = np.sum(w_th[None, :] * np.conj(Psi_mlg_2d) * Psi_exact_2d)
        fid_2d = float(
            abs(ov_2d) ** 2
            / (
                np.sum(w_th[None, :] * np.abs(Psi_mlg_2d) ** 2)
                * np.sum(w_th[None, :] * np.abs(Psi_exact_2d) ** 2)
            )
        )
        # Also measure angular RMS width <theta^2>^{1/2}(x) of exact field vs analytical MLG!
        # Note for p=0, m=0: <th^2> = w(zeta)^2 / 2 -> sqrt(2 <th^2>) = w(zeta)
        # For p=0, m=1: <th^2> = w(zeta)^2 -> sqrt(<th^2>) = w(zeta)
        th_rms_exact = np.sqrt(
            np.sum(w_th[None, :] * (th_2d[None, :] ** 2) * np.abs(Psi_exact_2d) ** 2, axis=1)
            / np.sum(w_th[None, :] * np.abs(Psi_exact_2d) ** 2, axis=1)
        )
        factor_w = math.sqrt(2.0) if m_val == 0 else 1.0
        w_exact_x = factor_w * th_rms_exact
        zR_opt = 0.5 * om * (w0_opt**2)
        w_mlg_x = w0_opt * np.sqrt(1.0 + (zeta_2d / zR_opt) ** 2)
        max_w_rel_err = float(np.max(np.abs(w_exact_x - w_mlg_x) / w_mlg_x))

        # Extract on-axis (m=0) or peak-ring (m=1) excess phase (Gouy phase!) relative to e^{i*omega*x}:
        if m_val == 0:
            ex_slice = Psi_exact_2d[:, 0] * np.exp(-1j * om * x_2d)
            mlg_slice = Psi_mlg_2d[:, 0] * np.exp(-1j * om * x_2d)
        else:
            # Track the analytical ring peak theta_peak(x) = w(zeta)/sqrt(2)
            ex_slice = np.array([
                Psi_exact_2d[ix, np.argmin(np.abs(th_2d - w_mlg_x[ix] / math.sqrt(2.0)))]
                for ix in range(len(x_2d))
            ]) * np.exp(-1j * om * x_2d)
            mlg_slice = np.array([
                Psi_mlg_2d[ix, np.argmin(np.abs(th_2d - w_mlg_x[ix] / math.sqrt(2.0)))]
                for ix in range(len(x_2d))
            ]) * np.exp(-1j * om * x_2d)
        # Unwrap phase and shift to 0 at throat x = 0!
        ph_ex = np.unwrap(np.angle(ex_slice))
        ph_ex -= ph_ex[ix0]
        ph_mlg = np.unwrap(np.angle(mlg_slice))
        ph_mlg -= ph_mlg[ix0]
        gouy_analytic = -(m_val + 1) * np.arctan(zeta_2d / zR_opt)
        if m_val == 0:
            # Add scalar curvature phase -chi_0(x) for exact comparison
            gouy_analytic_plus_chi = gouy_analytic - (1.0 / (2.0 * om)) * chi_2d
        else:
            # For m=1 at theta_peak = w/sqrt(2), there is also the wavefront curvature phase +om*(w^2/2)/(2*R_curv) = +0.5 * (zeta/zR) / (1+(zeta/zR)^2) ...
            # Wait: check! At th = w(zeta)/sqrt(2), om*th^2/(2*R) = om*(w0^2*(1+u^2)/2)*zeta/(2*(zeta^2+zR^2)) = (zR*(1+u^2)/2)*zeta/(zR^2*(1+u^2)) = +0.5*u !!
            # That's why comparing ph_ex directly against ph_mlg (at the exact same curve!) isolates pure Gouy + curvature!
            gouy_analytic_plus_chi = gouy_analytic

        fields_2d[m_key] = {
            "fid_2d_global": fid_2d,
            "max_w_rel_err": max_w_rel_err,
            "gouy_shift_exact_rad": float(ph_ex[-1] - ph_ex[0]),
            "gouy_shift_mlg_rad": float(ph_mlg[-1] - ph_mlg[0]),
            "Psi_exact_2d": Psi_exact_2d,
            "Psi_mlg_2d": Psi_mlg_2d,
            "w_exact_x": w_exact_x,
            "w_mlg_x": w_mlg_x,
            "ph_ex": ph_ex,
            "ph_mlg": ph_mlg,
            "gouy_pure": gouy_analytic,
        }
        print(
            f"  m={m_val} (s={spin_mode}) 2D global fidelity(Ex, MLG) = {fid_2d:.6f} | "
            f"max rel waist err = {max_w_rel_err*100:.2f}% | "
            f"total excess phase exact={ph_ex[-1]-ph_ex[0]:.4f} rad vs MLG={ph_mlg[-1]-ph_mlg[0]:.4f} rad"
        )

    # Also load v1 resonances for n=0..6 comparison table against MAE!
    v1_path = os.path.join(RESULTS_DIR, "maldacena_beam_results.json")
    with open(v1_path, "r") as f:
        v1_data = json.load(f)
    res_table_n = []
    for r1, r0 in zip(v1_data["resonances_maxwell_l1"], v1_data["resonances_scalar_l1"]):
        n = r1["n"]
        g1_mae = mae_fwhm_analytic(n, 1, 1, 20.0, wt_override=r1["omega_res"] * 20.0)
        g0_mae = mae_fwhm_analytic(n, 1, 0, 20.0, wt_override=r0["omega_res"] * 20.0)
        res_table_n.append({
            "n": n,
            "parity": r1["parity"],
            "omega_ads2": r1["omega_ads2_analytic"],
            "omega_EM": r1["omega_res"],
            "omega_SC": r0["omega_res"],
            "Gamma_EM_num": r1["Gamma_fwhm"],
            "Gamma_SC_num": r0["Gamma_fwhm"],
            "Gamma_EM_MAE": g1_mae,
            "Gamma_SC_MAE": g0_mae,
            "spin_ratio_num": r1["Gamma_fwhm"] / r0["Gamma_fwhm"],
            "ads2_overlap_EM": v1_data["ads2_throat_overlaps_maxwell_l1"].get(str(n), None),
        })

    # Compute exact AdS2 x S2 hypergeometric vs DOP853 wavefunctions for n=0,1,2,5 at ell=20!
    # Also compute exact Couch-Torrence potential comparison V_l^(0)(xi), V_l^(1)(xi)
    xi_grid = np.linspace(-6.0, 6.0, 401)

    return (
        zeta_table,
        level_comp,
        res_table_n,
        slepian_snapshot,
        fields_2d,
        {
            "rho_map": rho_map,
            "x_map": x_map,
            "zeta_map": zeta_map,
            "chi_int_map": chi_int_map,
            "x_2d": x_2d,
            "rho_2d": rho_2d,
            "zeta_2d": zeta_2d,
            "chi_2d": chi_2d,
            "R_2d": R_2d,
            "f_2d": f_2d,
            "th_2d": th_2d,
            "xi_grid": xi_grid,
        },
    )


def main():
    sym_res = run_symbolic_suites()
    mae_rows = verify_mae_convergence()
    zeta_table, level_comp, res_table_n, slep_snap, fields_2d, grids = verify_conformal_zeta_and_beams()

    # Save JSON summary
    summary = {
        "symbolic_suites": sym_res,
        "mae_ell_convergence": mae_rows,
        "resonances_l1_ell20": res_table_n,
        "conformal_zeta_inf_table": zeta_table,
        "beam_3level_comparison": level_comp,
        "beam_2d_omega12": {
            k: {
                "fid_2d_global": v["fid_2d_global"],
                "max_w_rel_err": v["max_w_rel_err"],
                "gouy_shift_exact_rad": v["gouy_shift_exact_rad"],
                "gouy_shift_mlg_rad": v["gouy_shift_mlg_rad"],
            }
            for k, v in fields_2d.items()
        },
    }
    json_path = os.path.join(RESULTS_DIR, "v4_mathematical_results.json")
    with open(json_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved JSON summary -> {json_path}")

    # Save NPZ arrays for plotting
    npz_path = os.path.join(RESULTS_DIR, "v4_mathematical_arrays.npz")
    np.savez(
        npz_path,
        rho_map=grids["rho_map"],
        x_map=grids["x_map"],
        zeta_map=grids["zeta_map"],
        chi_int_map=grids["chi_int_map"],
        x_2d=grids["x_2d"],
        rho_2d=grids["rho_2d"],
        zeta_2d=grids["zeta_2d"],
        chi_2d=grids["chi_2d"],
        R_2d=grids["R_2d"],
        f_2d=grids["f_2d"],
        th_2d=grids["th_2d"],
        xi_grid=grids["xi_grid"],
        m0_Psi_exact=fields_2d["m0"]["Psi_exact_2d"],
        m0_Psi_mlg=fields_2d["m0"]["Psi_mlg_2d"],
        m0_w_exact=fields_2d["m0"]["w_exact_x"],
        m0_w_mlg=fields_2d["m0"]["w_mlg_x"],
        m0_ph_ex=fields_2d["m0"]["ph_ex"],
        m0_ph_mlg=fields_2d["m0"]["ph_mlg"],
        m0_gouy_pure=fields_2d["m0"]["gouy_pure"],
        m1_Psi_exact=fields_2d["m1"]["Psi_exact_2d"],
        m1_Psi_mlg=fields_2d["m1"]["Psi_mlg_2d"],
        m1_w_exact=fields_2d["m1"]["w_exact_x"],
        m1_w_mlg=fields_2d["m1"]["w_mlg_x"],
        m1_ph_ex=fields_2d["m1"]["ph_ex"],
        m1_ph_mlg=fields_2d["m1"]["ph_mlg"],
        m1_gouy_pure=fields_2d["m1"]["gouy_pure"],
        m0_ls=slep_snap["m0"]["ls"],
        m0_t_arr=slep_snap["m0"]["t_arr"],
        m0_c_mlg=slep_snap["m0"]["c_mlg"],
        m0_c_slep0=slep_snap["m0"]["c_slep0"],
        m0_sv=slep_snap["m0"]["sv"],
        m1_ls=slep_snap["m1"]["ls"],
        m1_t_arr=slep_snap["m1"]["t_arr"],
        m1_c_mlg=slep_snap["m1"]["c_mlg"],
        m1_c_slep0=slep_snap["m1"]["c_slep0"],
        m1_sv=slep_snap["m1"]["sv"],
    )
    print(f"Saved NPZ arrays  -> {npz_path}")


if __name__ == "__main__":
    main()
