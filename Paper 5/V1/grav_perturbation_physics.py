"""
grav_perturbation_physics.py
============================
Exact covariant Lorentz-reciprocity coupled-mode physics for step-index
ring-core fibers (RCFs) and single-mode fibers (SMFs) in:
  1. Weak transverse-traceless (TT) gravitational waves (k = 0, +/-1, +/-2)
  2. Indirect bulk photoelasticity + moving-boundary core-ellipticity strains
  3. Stationary curved spacetimes (GRAVITES redshift, inter-modal dispersion,
     Sagnac shift, orbital Rytov / Berry phase)
  4. Fundamental silica Wanser thermo-optic noise & GRAVITES quantum OAM
     interferometry (including PVB launch & dual-frame crosstalk filtering)

Author: Sebastian Ayala (Paper 5 V1 — APS Physical Review A)
"""

from __future__ import annotations
import numpy as np
from scipy.integrate import quad
from scipy.special import jv, kv, jvp, kvp, ive, iv
from scipy.optimize import brentq
from typing import Dict, Tuple, List

from rcf_vector_solver import VectorMode, eval_fields_rcf, make_mirror_mode

# Physical constants (SI)
C_LIGHT = 299792458.0
G_EARTH = 9.80665
R_EARTH = 6.371e6
OMEGA_EARTH = 7.2921159e-5
K_BOLTZ = 1.380649e-23

# Fused silica photoelastic & thermal constants at 1550 nm
P11_SILICA = 0.121
P12_SILICA = 0.270
P44_SILICA = 0.5 * (P11_SILICA - P12_SILICA)  # -0.0745
KAPPA_TH_SILICA = 1.37       # W / (m K)
D_TH_SILICA = 0.82e-6        # m^2 / s
DNDT_EFF_SILICA = 1.06e-5    # K^-1 (dn/dT + n*alpha_L)


def _integrate_3region(fn, r1: float, r2: float, r_max: float, limit: int = 180) -> complex:
    """Piecewise Gauss-Kronrod quadrature across the 3 dielectric regions."""
    re1 = quad(lambda r: float(np.real(fn(r))), 1e-12, r1, limit=limit)[0]
    re2 = quad(lambda r: float(np.real(fn(r))), r1, r2, limit=limit)[0]
    re3 = quad(lambda r: float(np.real(fn(r))), r2, r_max, limit=limit)[0]
    im1 = quad(lambda r: float(np.imag(fn(r))), 1e-12, r1, limit=limit)[0]
    im2 = quad(lambda r: float(np.imag(fn(r))), r1, r2, limit=limit)[0]
    im3 = quad(lambda r: float(np.imag(fn(r))), r2, r_max, limit=limit)[0]
    return complex(re1 + re2 + re3, im1 + im2 + im3)


def gw_c1_phase_coeff(mode: VectorMode) -> float:
    """
    Exact diagonal GW phase-shift parameter c1(mu) via covariant Lorentz reciprocity:
      delta_beta_GW = (1/2) * c1(mu) * A_zz * k0,  with A_zz = h_+ sin^2(theta).

    Exact formula (verified to 5 significant digits against Mieling 2021 Table 2):
      c1 = int [ 0.5*n^2(|Er|^2+|Ephi|^2) + 0.5*(|Hr|^2+|Hphi|^2) - n^2|Ez|^2 - |Hz|^2 ] r dr
    (for power-normalized modes with P_int = 1).
    """
    q = mode.k0 * np.sqrt(mode.neff**2 - mode.n2**2)
    r_max = mode.r2 + 12.0 / q

    def integrand(r: float) -> float:
        Er, Ephi, Ez, Hr, Hphi, Hz, n = eval_fields_rcf(r, mode)
        trans = 0.5 * (n**2 * (abs(Er)**2 + abs(Ephi)**2) + (abs(Hr)**2 + abs(Hphi)**2))
        longi = -(n**2 * abs(Ez)**2 + abs(Hz)**2)
        return (trans + longi) * r

    val = _integrate_3region(integrand, mode.r1, mode.r2, r_max)
    return float(np.real(val))


def gw_coupling_k2(mode_mu: VectorMode, mode_nu: VectorMode) -> complex:
    """
    Exact dimensionless quadrupole (k = +/-2) GW mode-coupling coefficient C^(2)_{mu,nu}
    for m_mu - m_nu = k in {+2, -2}:
      kappa^{GW,(+/-2)}_{mu,nu} = q_{+/-2} * k0 * C^(2)_{mu,nu},
    where q_{+/-2} = (A_xx - A_yy)/2 -/+ i A_xy = (1/2)h_+(1+cos^2 theta) -/+ i h_x cos(theta).

    For degenerate mirror doublets (m_nu = +1, m_mu = -1, i.e., HE11 and EH11),
    Mieling's c2 parameter equals |C^(2)_{-1,+1}| / Delta^2.
    """
    dm = mode_mu.m - mode_nu.m
    if dm not in (+2, -2):
        return 0.0j
    sgn = +1.0 if dm == +2 else -1.0  # T^(+/-2) = [[1, +/-i], [+/-i, -1]]
    q_min = min(
        mode_mu.k0 * np.sqrt(mode_mu.neff**2 - mode_mu.n2**2),
        mode_nu.k0 * np.sqrt(mode_nu.neff**2 - mode_nu.n2**2),
    )
    r_max = mode_mu.r2 + 12.0 / q_min

    def integrand(r: float) -> complex:
        Erm, Epm, _, Hrm, Hpm, _, n = eval_fields_rcf(r, mode_mu)
        Ern, Epn, _, Hrn, Hpn, _, _ = eval_fields_rcf(r, mode_nu)
        # u^dagger . T^(sgn) . v = ur* vr - up* vp + i*sgn*(ur* vp + up* vr)
        qE = np.conj(Erm) * Ern - np.conj(Epm) * Epn + 1j * sgn * (np.conj(Erm) * Epn + np.conj(Epm) * Ern)
        qH = np.conj(Hrm) * Hrn - np.conj(Hpm) * Hpn + 1j * sgn * (np.conj(Hrm) * Hpn + np.conj(Hpm) * Hrn)
        return -0.25 * (n**2 * qE + qH) * r

    return _integrate_3region(integrand, mode_mu.r1, mode_mu.r2, r_max)


def gw_coupling_k1(mode_mu: VectorMode, mode_nu: VectorMode) -> complex:
    """
    Exact dimensionless oblique-incidence (k = +/-1) GW mode-coupling coefficient C^(1)_{mu,nu}
    for m_mu - m_nu = k in {+1, -1}:
      kappa^{GW,(+/-1)}_{mu,nu} = v_{+/-1} * k0 * C^(1)_{mu,nu},
    where v_{+/-1} = A_xz -/+ i A_yz = -(h_+ cos(theta) -/+ i h_x) sin(theta).
    """
    dm = mode_mu.m - mode_nu.m
    if dm not in (+1, -1):
        return 0.0j
    sgn = +1.0 if dm == +1 else -1.0
    q_min = min(
        mode_mu.k0 * np.sqrt(mode_mu.neff**2 - mode_mu.n2**2),
        mode_nu.k0 * np.sqrt(mode_nu.neff**2 - mode_nu.n2**2),
    )
    r_max = mode_mu.r2 + 12.0 / q_min

    def integrand(r: float) -> complex:
        Erm, Epm, Ezm, Hrm, Hpm, Hzm, n = eval_fields_rcf(r, mode_mu)
        Ern, Epn, Ezn, Hrn, Hpn, Hzn, _ = eval_fields_rcf(r, mode_nu)
        # Matrix [[0, 0, 1], [0, 0, +/-i], [1, +/-i, 0]]
        qE = (np.conj(Erm) * Ezn + np.conj(Ezm) * Ern) + 1j * sgn * (np.conj(Epm) * Ezn + np.conj(Ezm) * Epn)
        qH = (np.conj(Hrm) * Hzn + np.conj(Hzm) * Hrn) + 1j * sgn * (np.conj(Hpm) * Hzn + np.conj(Hzm) * Hpn)
        return -0.25 * (n**2 * qE + qH) * r

    return _integrate_3region(integrand, mode_mu.r1, mode_mu.r2, r_max)


def elasto_coupling_k2(mode_mu: VectorMode, mode_nu: VectorMode) -> Tuple[complex, complex]:
    """
    Exact dimensionless quadrupole (k = +/-2) coupling coefficients for pure shear/elliptical
    transverse strain eps_xx = +eps_2, eps_yy = -eps_2, eps_zz = 0:
      kappa^{elasto}_{mu,nu} = eps_2 * k0 * (C_PE + C_geom).

    Returns (C_PE, C_geom):
      1. C_PE:   Bulk photoelastic anisotropy delta_eps_ij = -eps0 * n^4 * (p11 - p12) * eps_ij
                 (no magnetic perturbation => breaks EM duality at O(1)!)
      2. C_geom: Exact moving-boundary core-ellipticity integral (Johnson et al., PRE 65, 066611, 2002)
                 for r_a(phi) = r_a [1 + eps_2 cos(2 phi)] at both interfaces r1 and r2.
    """
    dm = mode_mu.m - mode_nu.m
    if dm not in (+2, -2):
        return 0.0j, 0.0j
    sgn = +1.0 if dm == +2 else -1.0
    q_min = min(
        mode_mu.k0 * np.sqrt(mode_mu.neff**2 - mode_mu.n2**2),
        mode_nu.k0 * np.sqrt(mode_nu.neff**2 - mode_nu.n2**2),
    )
    r_max = mode_mu.r2 + 12.0 / q_min

    # 1. Bulk photoelasticity: delta_D = -n^4 (p11 - p12) eps . E  (with eps_xx=+1, eps_yy=-1)
    # Note: for eps_xx = +1, eps_yy = -1, azimuthal k=+/-2 matrix is identical to (1/2) T^(+/-2)!
    def pe_integrand(r: float) -> complex:
        Erm, Epm, _, _, _, _, n = eval_fields_rcf(r, mode_mu)
        Ern, Epn, _, _, _, _, _ = eval_fields_rcf(r, mode_nu)
        qE = np.conj(Erm) * Ern - np.conj(Epm) * Epn + 1j * sgn * (np.conj(Erm) * Epn + np.conj(Epm) * Ern)
        return -0.25 * (n**4 * (P11_SILICA - P12_SILICA)) * qE * r

    C_PE = _integrate_3region(pe_integrand, mode_mu.r1, mode_mu.r2, r_max)

    # 2. Moving-boundary ellipticity at r1 and r2:
    # dr_a(phi) = r_a * eps_2 * cos(2 phi) = (r_a * eps_2 / 2) * (e^{2i phi} + e^{-2i phi})
    # Johnson et al. (2002) Eq. (9):
    #   delta_beta = (k0 / (4 P_0)) * int dphi dr_a(phi) r_a [ (eps_in - eps_out)(E_phi* E_phi + E_z* E_z)
    #                                                        - (eps_in^-1 - eps_out^-1)(D_r* D_r) ]
    # With P_0 = pi * P_int (P_int=1) and azimuthal integral over e^{+/-2i phi} giving 2*pi * (1/2):
    #   C_geom = (1 / 4) * sum_{a in {1,2}} r_a^2 [ d_eps_a (E_phi* E_phi + E_z* E_z) - d_inveps_a (D_r* D_r) ]
    n1, n2 = mode_mu.n1, mode_mu.n2
    C_geom = 0.0j
    for r_if, eps_in, eps_out in [(mode_mu.r1, n2**2, n1**2), (mode_mu.r2, n1**2, n2**2)]:
        # Evaluate just inside core side (E_phi, E_z, D_r = n^2 E_r are all strictly continuous across r_if!)
        r_eval = r_if * (1.0 + 1e-9) if r_if == mode_mu.r1 else r_if * (1.0 - 1e-9)
        Erm, Epm, Ezm, _, _, _, nm = eval_fields_rcf(r_eval, mode_mu)
        Ern, Epn, Ezn, _, _, _, nn = eval_fields_rcf(r_eval, mode_nu)
        Drm = (nm**2) * Erm
        Drn = (nn**2) * Ern
        d_eps = eps_in - eps_out
        d_inveps = (1.0 / eps_in) - (1.0 / eps_out)
        term = d_eps * (np.conj(Epm) * Epn + np.conj(Ezm) * Ezn) - d_inveps * (np.conj(Drm) * Drn)
        C_geom += 0.25 * (r_if**2) * term

    return C_PE, C_geom


def pvb_vector_coupling(mode: VectorMode, R_pvb: float = 7.5e-6, w_pvb: float = 1.72e-6) -> float:
    """
    Exact power coupling efficiency eta_PVB(mode) of a unit-normalized circularly polarized
    physical Perfect Vortex Beam (Ayala Papers I & II) into an exact full-vector RCF mode:
      psi_{l,R}(r,phi) = N^{-1} exp(i l phi) exp(-(r^2+R^2)/w^2) I_{|l|}(2 R r / w^2) e_s.
    """
    l = mode.l_dom
    s = mode.s_dom if mode.s_dom != 0 else +1  # for TE/TM, circular PVB couples 50% (spin-orbit projection)
    al = abs(l)
    q = mode.k0 * np.sqrt(mode.neff**2 - mode.n2**2)
    r_max = mode.r2 + 12.0 / q

    # Unit-L2 norm of radial PVB profile f_pvb(r) = exp(-(r-R)^2/w^2) * ive(|l|, 2 R r / w^2)
    # Split integration across [0, r1], [r1, r2], [r2, r_max] so narrow ring near R=7.5um is always resolved
    def f_pvb(r: float) -> float:
        return float(np.exp(-((r - R_pvb) ** 2) / (w_pvb**2)) * ive(al, 2.0 * R_pvb * r / (w_pvb**2)))

    r_pvb_hi = max(mode.r2, R_pvb + 10.0 * w_pvb)
    norm_pvb_sq = (
        quad(lambda r: (f_pvb(r) ** 2) * r, 0.0, mode.r1, limit=200)[0]
        + quad(lambda r: (f_pvb(r) ** 2) * r, mode.r1, mode.r2, limit=200)[0]
        + quad(lambda r: (f_pvb(r) ** 2) * r, mode.r2, r_pvb_hi, limit=200)[0]
    )

    # Mode transverse E-field energy norm and overlap with circular component e_s
    def e_tot_sq(r: float) -> float:
        Er, Ephi, *_ = eval_fields_rcf(r, mode)
        return (abs(Er) ** 2 + abs(Ephi) ** 2) * r

    e_norm_sq = (
        quad(e_tot_sq, 1e-12, mode.r1, limit=150)[0]
        + quad(e_tot_sq, mode.r1, mode.r2, limit=150)[0]
        + quad(e_tot_sq, mode.r2, r_max, limit=150)[0]
    )

    def ov_integrand(r: float) -> complex:
        Er, Ephi, *_ = eval_fields_rcf(r, mode)
        # Circular component aligned with e_s: E_+ = (Er - i Ephi)/sqrt(2), E_- = (Er + i Ephi)/sqrt(2)
        Es = (Er - 1j * Ephi) / np.sqrt(2.0) if s == +1 else (Er + 1j * Ephi) / np.sqrt(2.0)
        return np.conj(Es) * f_pvb(r) * r

    ov = _integrate_3region(ov_integrand, mode.r1, mode.r2, r_max)
    return float((abs(ov) ** 2) / (norm_pvb_sq * e_norm_sq))


def wanser_thermo_optic_asd(L_m: float, lam: float = 1.55e-6, T_K: float = 300.0,
                            f_hz: float = 100.0, w_eff: float = 1.72e-6,
                            a_clad: float = 62.5e-6, annular_area_factor: float = 1.0) -> float:
    """
    Fundamental Wanser (1992) silica thermo-optic phase noise ASD sqrt(S_phi(f)) [rad / sqrt(Hz)].
    For an RCF, the larger annular effective mode area A_eff_RCF vs SMF reduces k_max_eff
    (or equivalently scales thermal variance inversely with mode overlap footprint).
    """
    k_max = 2.0 / (w_eff * np.sqrt(annular_area_factor))
    k_min = 2.405 / a_clad
    omega = 2.0 * np.pi * f_hz
    S_phi = (
        (np.pi * K_BOLTZ * (T_K**2) * L_m / (KAPPA_TH_SILICA * (lam**2)))
        * (DNDT_EFF_SILICA**2)
        * np.log((k_max**4 + (omega / D_TH_SILICA) ** 2) / (k_min**4 + (omega / D_TH_SILICA) ** 2))
    )
    return float(np.sqrt(S_phi))


def effective_mode_area(mode: VectorMode) -> float:
    """Exact optical effective mode area A_eff = (int |E_t|^2 d^2r)^2 / (int |E_t|^4 d^2r) [m^2]."""
    q = mode.k0 * np.sqrt(mode.neff**2 - mode.n2**2)
    r_max = mode.r2 + 12.0 / q
    def i2(r):
        Er, Ephi, *_ = eval_fields_rcf(r, mode)
        return (abs(Er)**2 + abs(Ephi)**2) * r
    def i4(r):
        Er, Ephi, *_ = eval_fields_rcf(r, mode)
        return ((abs(Er)**2 + abs(Ephi)**2)**2) * r
    I2 = 2.0 * np.pi * (quad(i2, 1e-12, mode.r1, limit=120)[0] + quad(i2, mode.r1, mode.r2, limit=120)[0] + quad(i2, mode.r2, r_max, limit=120)[0])
    I4 = 2.0 * np.pi * (quad(i4, 1e-12, mode.r1, limit=120)[0] + quad(i4, mode.r1, mode.r2, limit=120)[0] + quad(i4, mode.r2, r_max, limit=120)[0])
    return float((I2**2) / I4)


def mieling_smf_benchmark(n1: float, n2: float, rho: float = 4.1e-6, lam: float = 1.55e-6) -> Dict[str, float]:
    """
    Independent 2-region SMF verification against Mieling (2021, CQG 38, 155006, Table 2).
    """
    k0 = 2.0 * np.pi / lam
    Delta = (n1 - n2) / n1

    def disp(neff):
        U = k0 * rho * np.sqrt(n1**2 - neff**2)
        W = k0 * rho * np.sqrt(neff**2 - n2**2)
        Jm = jvp(1, U) / (U * jv(1, U))
        Km = kvp(1, W) / (W * kv(1, W))
        return (Jm + Km) * (n1**2 * Jm + n2**2 * Km) - (neff * (1.0 / U**2 + 1.0 / W**2)) ** 2

    neff = brentq(disp, n2 + 1e-6, n1 - 1e-6, xtol=1e-14)
    beta = k0 * neff
    U = k0 * rho * np.sqrt(n1**2 - neff**2)
    W = k0 * rho * np.sqrt(neff**2 - n2**2)
    Jm = jvp(1, U) / (U * jv(1, U))
    Km = kvp(1, W) / (W * kv(1, W))
    s = neff * (1.0 / U**2 + 1.0 / W**2) / (Jm + Km)
    p, q = U / rho, W / rho

    # Group index
    dk = k0 * 1e-6
    def ne_at(kk):
        def d_k(ne):
            Uk = kk * rho * np.sqrt(n1**2 - ne**2)
            Wk = kk * rho * np.sqrt(ne**2 - n2**2)
            return (jvp(1, Uk) / (Uk * jv(1, Uk)) + kvp(1, Wk) / (Wk * kv(1, Wk))) * (
                n1**2 * jvp(1, Uk) / (Uk * jv(1, Uk)) + n2**2 * kvp(1, Wk) / (Wk * kv(1, Wk))
            ) - (ne * (1.0 / Uk**2 + 1.0 / Wk**2)) ** 2
        return brentq(d_k, n2 + 1e-6, n1 - 1e-6, xtol=1e-14)

    ng = ((k0 + dk) * ne_at(k0 + dk) - (k0 - dk) * ne_at(k0 - dk)) / (2 * dk)

    def ft(r, ms):
        mm, ss = ms, s * ms
        if r <= rho:
            f, fp, kap2, n = jv(1, p * r) / jv(1, U), p * jvp(1, p * r) / jv(1, U), p**2, n1
        else:
            f, fp, kap2, n = kv(1, q * r) / kv(1, W), q * kvp(1, q * r) / kv(1, W), -q**2, n2
        Ez, Hz = f + 0j, 1j * ss * f
        Er = (1j / kap2) * (beta * fp + 1j * mm * k0 * Hz / r)
        Ephi = (1j / kap2) * (1j * mm * beta * Ez / r - k0 * (1j * ss * fp))
        Hr = (1j / kap2) * (beta * (1j * ss * fp) - 1j * mm * k0 * n**2 * Ez / r)
        Hphi = (1j / kap2) * (1j * mm * beta * Hz / r + k0 * n**2 * fp)
        return Er, Ephi, Ez, Hr, Hphi, Hz, n

    Pt = (
        quad(lambda r: np.real(ft(r, 1)[0] * np.conj(ft(r, 1)[4]) - ft(r, 1)[1] * np.conj(ft(r, 1)[3])) * r, 1e-12, rho, limit=200)[0]
        + quad(lambda r: np.real(ft(r, 1)[0] * np.conj(ft(r, 1)[4]) - ft(r, 1)[1] * np.conj(ft(r, 1)[3])) * r, rho, 30 * rho, limit=200)[0]
    )

    def c1_i(r):
        Er, Ephi, Ez, Hr, Hphi, Hz, n = ft(r, 1)
        return (0.5 * (n**2 * (abs(Er) ** 2 + abs(Ephi) ** 2) + (abs(Hr) ** 2 + abs(Hphi) ** 2)) - (n**2 * abs(Ez) ** 2 + abs(Hz) ** 2)) * r

    def c2_i(r):
        Erp, Epp, _, Hrp, Hpp, _, n = ft(r, 1)
        Erm, Epm, _, Hrm, Hpm, _, _ = ft(r, -1)
        qf = lambda ur, up, vr, vp: 0.5 * (np.conj(ur) * vr - np.conj(up) * vp - 1j * np.conj(ur) * vp - 1j * np.conj(up) * vr)
        return np.real(-(n**2 * qf(Erm, Epm, Erp, Epp) + qf(Hrm, Hpm, Hrp, Hpp))) * r

    def pe_i(r):
        Erp, Epp, *_ = ft(r, 1)
        Erm, Epm, *_ = ft(r, -1)
        n = n1 if r <= rho else n2
        qf = lambda ur, up, vr, vp: 0.5 * (np.conj(ur) * vr - np.conj(up) * vp - 1j * np.conj(ur) * vp - 1j * np.conj(up) * vr)
        return np.real(-(n**4 * (P11_SILICA - P12_SILICA) * qf(Erm, Epm, Erp, Epp))) * r

    c1 = (quad(c1_i, 1e-12, rho, limit=200)[0] + quad(c1_i, rho, 30 * rho, limit=200)[0]) / Pt
    c2 = abs(quad(c2_i, 1e-12, rho, limit=200)[0] + quad(c2_i, rho, 30 * rho, limit=200)[0]) / (2.0 * Pt * Delta**2)
    C_pe = abs(quad(pe_i, 1e-12, rho, limit=200)[0] + quad(pe_i, rho, 30 * rho, limit=200)[0]) / (2.0 * Pt)
    # Moving boundary at r = rho
    Erp, Epp, Ezp, *_ = ft(rho * (1.0 - 1e-9), 1)
    Erm, Epm, Ezm, *_ = ft(rho * (1.0 - 1e-9), -1)
    d_eps = n1**2 - n2**2
    d_inveps = 1.0 / n1**2 - 1.0 / n2**2
    C_geom = abs(0.25 * (rho**2) * (d_eps * (np.conj(Epm) * Epp + np.conj(Ezm) * Ezp) - d_inveps * (n1**4 * np.conj(Erm) * Erp)) / Pt)

    return {
        "neff": float(neff),
        "ng": float(ng),
        "Delta": float(Delta),
        "c1": float(c1),
        "c2": float(c2),
        "C2_gw": float(c2 * Delta**2),
        "C_pe": float(C_pe),
        "C_geom": float(C_geom),
    }
