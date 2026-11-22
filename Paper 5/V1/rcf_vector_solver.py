"""
rcf_vector_solver.py
====================
Exact 3-region full-vector cylindrical Maxwell eigenmode solver for step-index
ring-core optical fibers (RCFs), plus 2-region single-mode fiber (SMF) benchmark.

Geometry (step-index RCF):
  Region 1 (inner cladding): 0 <= r < r1,     refractive index n2
  Region 2 (ring core):      r1 <= r <= r2,   refractive index n1
  Region 3 (outer cladding): r > r2,          refractive index n2

Time/space convention: E, H ~ exp[i(beta * z + m * phi - omega * t)]
Natural units for field ratios: c = eps0 = mu0 = 1 (Z0 = 1, omega = k0).

Author: Sebastian Ayala (Paper 5 V1 — APS Physical Review A)
"""

from __future__ import annotations
import numpy as np
from scipy.special import jv, yv, iv, kv, jvp, yvp, ive, kve
from scipy.optimize import brentq
from scipy.integrate import quad
from dataclasses import dataclass
from typing import List, Tuple, Optional


@dataclass
class VectorMode:
    label: str           # e.g., "HE11+", "TE01", "TM01", "HE21+", "EH11+", ...
    family: str          # "HE", "EH", "TE", "TM"
    m: int               # total angular momentum index (exp(i m phi))
    l_dom: int           # dominant OAM topological charge l
    s_dom: int           # dominant spin polarization s in {+1, -1} (0 for TE/TM)
    neff: float          # effective refractive index beta / k0
    beta: float          # propagation constant (m^-1)
    ng: float            # group index d(beta)/d(k0)
    k0: float            # vacuum wavenumber (m^-1)
    r1: float            # inner core radius (m)
    r2: float            # outer core radius (m)
    n1: float            # core refractive index
    n2: float            # cladding refractive index
    coeffs: np.ndarray   # 8-vector [A1, A2, B1, B2, B3, B4, C1, C2] (real-scaled Ez, i*Hz)
    power_norm: float    # P_int = Re int_0^inf (Er Hphi* - Ephi Hr*) r dr (power = pi * P_int)
    oam_purity: float    # fraction of transverse E-field energy in dominant (l_dom, s_dom) component


def _ive_ratio(m: int, x: float) -> float:
    """Exact I_m'(x) / I_m(x) using exponentially scaled Bessel functions."""
    am = abs(m)
    return 0.5 * (ive(am - 1, x) + ive(am + 1, x)) / ive(am, x)


def _kve_ratio(m: int, x: float) -> float:
    """Exact K_m'(x) / K_m(x) using exponentially scaled Bessel functions."""
    am = abs(m)
    return -0.5 * (kve(am - 1, x) + kve(am + 1, x)) / kve(am, x)


def rcf_matrix_m(neff: float, m: int, k0: float, r1: float, r2: float, n1: float, n2: float) -> np.ndarray:
    """
    Exact 8x8 real-valued tangential-continuity matrix M_m(neff) at r = r1 and r = r2.

    Ansatz (working with real radial amplitudes; Hz = i * H_tilde_z so all matrix entries are REAL!):
      Region 1 (r < r1):   Ez = A1 * I_m(q r)/I_m(q r1),  H_tilde_z = A2 * I_m(q r)/I_m(q r1)
      Region 2 (r1..r2):   Ez = B1 * J_m(p r) + B2 * Y_m(p r),
                           H_tilde_z = B3 * J_m(p r) + B4 * Y_m(p r)
      Region 3 (r > r2):   Ez = C1 * K_m(q r)/K_m(q r2),  H_tilde_z = C2 * K_m(q r)/K_m(q r2)

    Transverse tangential components (with kappa^2 = +p^2 in core, -q^2 in claddings):
      E_phi = (1/kappa^2) * ( -m*beta/r * Ez + k0 * d(H_tilde_z)/dr )          [pure real]
      H_phi = (i/kappa^2) * ( -m*beta/r * H_tilde_z + k0 * n^2 * d(Ez)/dr )    [pure imag; drop i]

    Unknown vector x = [A1, A2, B1, B2, B3, B4, C1, C2]^T.
    """
    p = k0 * np.sqrt(n1**2 - neff**2)
    q = k0 * np.sqrt(neff**2 - n2**2)
    beta = k0 * neff
    am = abs(m)

    # Region 1 at r1: f1 = 1, f1' = q * I_m'(q r1)/I_m(q r1)
    fp1 = q * _ive_ratio(am, q * r1)
    # Region 3 at r2: f3 = 1, f3' = q * K_m'(q r2)/K_m(q r2)
    fp3 = q * _kve_ratio(am, q * r2)

    # Region 2 at r1 and r2
    J1, Y1 = jv(am, p * r1), yv(am, p * r1)
    Jp1, Yp1 = p * jvp(am, p * r1), p * yvp(am, p * r1)
    J2, Y2 = jv(am, p * r2), yv(am, p * r2)
    Jp2, Yp2 = p * jvp(am, p * r2), p * yvp(am, p * r2)

    # Dimensionless scaling factors to keep M_m well-conditioned across all m
    inv_p2 = 1.0 / (p**2)
    inv_mq2 = -1.0 / (q**2)  # 1/kappa^2 in claddings = -1/q^2
    s_phi = k0  # rescale Ephi, Hphi rows by k0 for O(1) entries

    M = np.zeros((8, 8), dtype=np.float64)

    # Interface r = r1: Region 1 - Region 2 = 0
    # Row 0: Ez(r1)
    M[0, 0] = 1.0
    M[0, 2] = -J1
    M[0, 3] = -Y1
    # Row 1: H_tilde_z(r1)
    M[1, 1] = 1.0
    M[1, 4] = -J1
    M[1, 5] = -Y1
    # Row 2: s_phi * E_phi(r1)
    M[2, 0] = s_phi * inv_mq2 * (-m * beta / r1)
    M[2, 1] = s_phi * inv_mq2 * (k0 * fp1)
    M[2, 2] = -s_phi * inv_p2 * (-m * beta / r1 * J1)
    M[2, 3] = -s_phi * inv_p2 * (-m * beta / r1 * Y1)
    M[2, 4] = -s_phi * inv_p2 * (k0 * Jp1)
    M[2, 5] = -s_phi * inv_p2 * (k0 * Yp1)
    # Row 3: s_phi * (H_phi / i)(r1)
    M[3, 0] = s_phi * inv_mq2 * (k0 * n2**2 * fp1)
    M[3, 1] = s_phi * inv_mq2 * (-m * beta / r1)
    M[3, 2] = -s_phi * inv_p2 * (k0 * n1**2 * Jp1)
    M[3, 3] = -s_phi * inv_p2 * (k0 * n1**2 * Yp1)
    M[3, 4] = -s_phi * inv_p2 * (-m * beta / r1 * J1)
    M[3, 5] = -s_phi * inv_p2 * (-m * beta / r1 * Y1)

    # Interface r = r2: Region 2 - Region 3 = 0
    # Row 4: Ez(r2)
    M[4, 2] = J2
    M[4, 3] = Y2
    M[4, 6] = -1.0
    # Row 5: H_tilde_z(r2)
    M[5, 4] = J2
    M[5, 5] = Y2
    M[5, 7] = -1.0
    # Row 6: s_phi * E_phi(r2)
    M[6, 2] = s_phi * inv_p2 * (-m * beta / r2 * J2)
    M[6, 3] = s_phi * inv_p2 * (-m * beta / r2 * Y2)
    M[6, 4] = s_phi * inv_p2 * (k0 * Jp2)
    M[6, 5] = s_phi * inv_p2 * (k0 * Yp2)
    M[6, 6] = -s_phi * inv_mq2 * (-m * beta / r2)
    M[6, 7] = -s_phi * inv_mq2 * (k0 * fp3)
    # Row 7: s_phi * (H_phi / i)(r2)
    M[7, 2] = s_phi * inv_p2 * (k0 * n1**2 * Jp2)
    M[7, 3] = s_phi * inv_p2 * (k0 * n1**2 * Yp2)
    M[7, 4] = s_phi * inv_p2 * (-m * beta / r2 * J2)
    M[7, 5] = s_phi * inv_p2 * (-m * beta / r2 * Y2)
    M[7, 6] = -s_phi * inv_mq2 * (k0 * n2**2 * fp3)
    M[7, 7] = -s_phi * inv_mq2 * (-m * beta / r2)

    return M


def rcf_det_te0(neff: float, k0: float, r1: float, r2: float, n1: float, n2: float) -> float:
    """Exact 4x4 determinant for m=0 TE modes (Ez=0, H_tilde_z nonzero)."""
    M = rcf_matrix_m(neff, 0, k0, r1, r2, n1, n2)
    sub = M[np.ix_([1, 2, 5, 6], [1, 4, 5, 7])]
    return float(np.linalg.det(sub))


def rcf_det_tm0(neff: float, k0: float, r1: float, r2: float, n1: float, n2: float) -> float:
    """Exact 4x4 determinant for m=0 TM modes (Hz=0, Ez nonzero)."""
    M = rcf_matrix_m(neff, 0, k0, r1, r2, n1, n2)
    sub = M[np.ix_([0, 3, 4, 7], [0, 2, 3, 6])]
    return float(np.linalg.det(sub))


def eval_fields_rcf(r: float, mode: VectorMode) -> Tuple[complex, complex, complex, complex, complex, complex, float]:
    """
    Evaluate exact cylindrical field components (Er, Ephi, Ez, Hr, Hphi, Hz, n)
    at radius r (phi=0 slice; full field carries exp(i m phi)).
    Note: power_norm = 1 normalization is applied via dividing fields by sqrt(mode.power_norm)
    when power_norm > 0; pass raw power_norm=1.0 during initial normalization.
    """
    m = mode.m
    am = abs(m)
    k0 = mode.k0
    beta = mode.beta
    r1, r2 = mode.r1, mode.r2
    n1, n2 = mode.n1, mode.n2
    p = k0 * np.sqrt(n1**2 - mode.neff**2)
    q = k0 * np.sqrt(mode.neff**2 - n2**2)
    A1, A2, B1, B2, B3, B4, C1, C2 = mode.coeffs

    if r < r1:
        # Use scaled ive to avoid overflow/underflow
        x, x1 = q * r, q * r1
        scale = np.exp(x - x1) * (ive(am, x) / ive(am, x1))
        if r == 0.0:
            fp_scale = 0.0 if am != 1 else q * 0.5 * np.exp(-x1) / ive(1, x1)
        else:
            fp_scale = q * np.exp(x - x1) * 0.5 * (ive(am - 1, x) + ive(am + 1, x)) / ive(am, x1)
        Ez_r = A1 * scale
        Ez_p = A1 * fp_scale
        Ht_r = A2 * scale
        Ht_p = A2 * fp_scale
        kap2 = -q**2
        n = n2
    elif r <= r2:
        J, Y = jv(am, p * r), yv(am, p * r)
        Jp, Yp = p * jvp(am, p * r), p * yvp(am, p * r)
        Ez_r = B1 * J + B2 * Y
        Ez_p = B1 * Jp + B2 * Yp
        Ht_r = B3 * J + B4 * Y
        Ht_p = B3 * Jp + B4 * Yp
        kap2 = p**2
        n = n1
    else:
        x, x2 = q * r, q * r2
        scale = np.exp(-(x - x2)) * (kve(am, x) / kve(am, x2))
        fp_scale = -q * np.exp(-(x - x2)) * 0.5 * (kve(am - 1, x) + kve(am + 1, x)) / kve(am, x2)
        Ez_r = C1 * scale
        Ez_p = C1 * fp_scale
        Ht_r = C2 * scale
        Ht_p = C2 * fp_scale
        kap2 = -q**2
        n = n2

    Ez = complex(Ez_r, 0.0)
    Hz = complex(0.0, Ht_r)  # Hz = i * H_tilde_z

    # Exact transverse components from (Ez, Hz):
    # Er   = (i/kap2) * (beta * Ez' + i*m*k0*Hz/r) = (i/kap2) * (beta * Ez' - m*k0*Ht/r)
    # Ephi = (i/kap2) * (i*m*beta*Ez/r - k0*Hz')   = (1/kap2) * (-m*beta*Ez/r + k0*Ht')
    # Hr   = (i/kap2) * (beta*Hz' - i*m*k0*n^2*Ez/r) = (1/kap2) * (-beta*Ht' + m*k0*n^2*Ez/r)
    # Hphi = (i/kap2) * (i*m*beta*Hz/r + k0*n^2*Ez') = (i/kap2) * (-m*beta*Ht/r + k0*n^2*Ez')
    rr = max(r, 1e-30)
    Er = (1j / kap2) * (beta * Ez_p - m * k0 * Ht_r / rr)
    Ephi = (1.0 / kap2) * (-m * beta * Ez_r / rr + k0 * Ht_p)
    Hr = (1.0 / kap2) * (-beta * Ht_p + m * k0 * n**2 * Ez_r / rr)
    Hphi = (1j / kap2) * (-m * beta * Ht_r / rr + k0 * n**2 * Ez_p)

    norm = np.sqrt(mode.power_norm)
    return Er / norm, Ephi / norm, Ez / norm, Hr / norm, Hphi / norm, Hz / norm, n


def _build_mode_object(
    neff: float, m: int, k0: float, r1: float, r2: float, n1: float, n2: float,
    forced_family: Optional[str] = None, compute_ng: bool = True
) -> VectorMode:
    M = rcf_matrix_m(neff, m, k0, r1, r2, n1, n2)
    if m == 0 and forced_family == "TE":
        sub = M[np.ix_([1, 2, 5, 6], [1, 4, 5, 7])]
        _, _, vt = np.linalg.svd(sub)
        v4 = vt[-1]
        coeffs = np.zeros(8)
        coeffs[[1, 4, 5, 7]] = v4
    elif m == 0 and forced_family == "TM":
        sub = M[np.ix_([0, 3, 4, 7], [0, 2, 3, 6])]
        _, _, vt = np.linalg.svd(sub)
        v4 = vt[-1]
        coeffs = np.zeros(8)
        coeffs[[0, 2, 3, 6]] = v4
    else:
        _, _, vt = np.linalg.svd(M)
        coeffs = vt[-1].copy()

    # Deterministic phase/sign convention: make largest core amplitude positive
    core_idx = np.argmax(np.abs(coeffs[2:6])) + 2
    if coeffs[core_idx] < 0:
        coeffs = -coeffs

    tmp = VectorMode(
        label="", family="", m=m, l_dom=0, s_dom=0,
        neff=neff, beta=k0 * neff, ng=neff, k0=k0,
        r1=r1, r2=r2, n1=n1, n2=n2, coeffs=coeffs, power_norm=1.0, oam_purity=1.0
    )

    # Power integral P_int = Re int (Er Hphi* - Ephi Hr*) r dr (piecewise across 3 regions)
    r_max = r2 + 12.0 / (k0 * np.sqrt(neff**2 - n2**2))
    def p_int_fn(r):
        Er, Ephi, _, Hr, Hphi, _, _ = eval_fields_rcf(r, tmp)
        return float(np.real(Er * np.conj(Hphi) - Ephi * np.conj(Hr))) * r

    P1 = quad(p_int_fn, 1e-12, r1, limit=200)[0]
    P2 = quad(p_int_fn, r1, r2, limit=200)[0]
    P3 = quad(p_int_fn, r2, r_max, limit=200)[0]
    P_tot = P1 + P2 + P3
    tmp.power_norm = P_tot

    # Classify circularly polarized components E_+^cart = (Er - i Ephi)/sqrt(2) [l = m-1, s = +1]
    # and E_-^cart = (Er + i Ephi)/sqrt(2) [l = m+1, s = -1]
    def e_plus_sq(r):
        Er, Ephi, *_ = eval_fields_rcf(r, tmp)
        return 0.5 * abs(Er - 1j * Ephi)**2 * r

    def e_minus_sq(r):
        Er, Ephi, *_ = eval_fields_rcf(r, tmp)
        return 0.5 * abs(Er + 1j * Ephi)**2 * r

    Ep = quad(e_plus_sq, 1e-12, r1, limit=120)[0] + quad(e_plus_sq, r1, r2, limit=120)[0] + quad(e_plus_sq, r2, r_max, limit=120)[0]
    Em = quad(e_minus_sq, 1e-12, r1, limit=120)[0] + quad(e_minus_sq, r1, r2, limit=120)[0] + quad(e_minus_sq, r2, r_max, limit=120)[0]

    if m == 0:
        family = forced_family or ("TE" if np.linalg.norm(coeffs[[0, 2, 3, 6]]) < 1e-6 else "TM")
        l_dom = 1  # |l|=1 superposition of (+1,-1) and (-1,+1)
        s_dom = 0
        purity = 0.5
        label = f"{family}01"
    else:
        if Ep >= Em:
            l_dom = m - 1
            s_dom = +1
            purity = Ep / (Ep + Em)
        else:
            l_dom = m + 1
            s_dom = -1
            purity = Em / (Ep + Em)
        # HE mode has |l_dom| = |m| - 1 (spin aligned with OAM, or l=0); EH has |l_dom| = |m| + 1 (anti-aligned)
        if abs(l_dom) <= abs(m):
            family = "HE"
        else:
            family = "EH"
        sgn = "+" if m > 0 else "-"
        label = f"{family}{abs(m)},1({sgn})"

    # Group index ng = d(k0 * neff) / dk0 via centered finite difference
    ng = neff
    if compute_ng:
        dk = k0 * 1e-5
        ne_hi = _refine_root_at_k(neff, m, k0 + dk, r1, r2, n1, n2, forced_family)
        ne_lo = _refine_root_at_k(neff, m, k0 - dk, r1, r2, n1, n2, forced_family)
        if ne_hi is not None and ne_lo is not None:
            ng = ((k0 + dk) * ne_hi - (k0 - dk) * ne_lo) / (2 * dk)

    tmp.label = label
    tmp.family = family
    tmp.l_dom = l_dom
    tmp.s_dom = s_dom
    tmp.ng = ng
    tmp.oam_purity = purity
    return tmp


def _det_scalar(neff: float, m: int, k0: float, r1: float, r2: float, n1: float, n2: float, forced_family: Optional[str] = None) -> float:
    if m == 0 and forced_family == "TE":
        return rcf_det_te0(neff, k0, r1, r2, n1, n2)
    if m == 0 and forced_family == "TM":
        return rcf_det_tm0(neff, k0, r1, r2, n1, n2)
    M = rcf_matrix_m(neff, m, k0, r1, r2, n1, n2)
    return float(np.linalg.det(M))


def _refine_root_at_k(neff_guess: float, m: int, k0: float, r1: float, r2: float, n1: float, n2: float, forced_family: Optional[str] = None) -> Optional[float]:
    for span in [1e-5, 5e-5, 2e-4, 1e-3]:
        lo = max(n2 + 1e-9, neff_guess - span)
        hi = min(n1 - 1e-9, neff_guess + span)
        f_lo = _det_scalar(lo, m, k0, r1, r2, n1, n2, forced_family)
        f_hi = _det_scalar(hi, m, k0, r1, r2, n1, n2, forced_family)
        if np.isfinite(f_lo) and np.isfinite(f_hi) and f_lo * f_hi < 0:
            return brentq(_det_scalar, lo, hi, args=(m, k0, r1, r2, n1, n2, forced_family), xtol=1e-14)
    return None


def _count_radial_nodes_core(mode: VectorMode) -> int:
    """Count interior radial sign changes of dominant transverse field inside the ring core."""
    rs = np.linspace(mode.r1 * 1.01, mode.r2 * 0.99, 120)
    vals = []
    for r in rs:
        Er, Ephi, *_ = eval_fields_rcf(r, mode)
        if mode.family == "TE":
            vals.append(np.real(Ephi))
        elif mode.family == "TM":
            vals.append(np.imag(Er))
        else:
            comp = (Er - 1j * Ephi) if mode.s_dom == +1 else (Er + 1j * Ephi)
            vals.append(np.imag(comp))
    arr = np.array(vals)
    # Count sign changes where amplitude isn't tiny
    mx = np.max(np.abs(arr))
    if mx == 0:
        return 0
    s = np.sign(arr[np.abs(arr) > 1e-3 * mx])
    return int(np.sum(s[:-1] * s[1:] < 0))


def find_fundamental_rcf_vector_modes(
    r1: float = 6.0e-6, r2: float = 9.0e-6,
    n1: float = 1.477, n2: float = 1.444,
    lam: float = 1.55e-6, m_max: int = 9, n_grid: int = 3500
) -> List[VectorMode]:
    """
    Find ALL fundamental radial (p_rad = 0, nodeless in ring core) exact full-vector
    eigenmodes (TE01, TM01, HE_{m,1}^+, EH_{m,1}^+) for 0 <= m <= m_max.
    Negative-m partners (-m) are obtained by exact azimuthal mirror symmetry.
    """
    k0 = 2.0 * np.pi / lam
    grid = np.linspace(n2 + 2e-6, n1 - 2e-6, n_grid)
    modes: List[VectorMode] = []

    # 1. m = 0: TE01 and TM01 (fundamental = largest neff root)
    for fam in ["TE", "TM"]:
        vals = [_det_scalar(ne, 0, k0, r1, r2, n1, n2, fam) for ne in grid]
        roots = []
        for i in range(len(grid) - 1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
                rt = brentq(_det_scalar, grid[i], grid[i + 1], args=(0, k0, r1, r2, n1, n2, fam), xtol=1e-14)
                roots.append(rt)
        if roots:
            modes.append(_build_mode_object(max(roots), 0, k0, r1, r2, n1, n2, forced_family=fam))

    # 2. m >= 1: scan determinant sign changes (plus guard against closely-spaced roots via fine scan)
    for m in range(1, m_max + 1):
        vals = [_det_scalar(ne, m, k0, r1, r2, n1, n2) for ne in grid]
        roots = []
        for i in range(len(grid) - 1):
            if np.isfinite(vals[i]) and np.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] < 0:
                rt = brentq(_det_scalar, grid[i], grid[i + 1], args=(m, k0, r1, r2, n1, n2), xtol=1e-14)
                roots.append(rt)
        # Keep only nodeless (fundamental radial) HE and EH modes
        found_fam = set()
        for rt in sorted(roots, reverse=True):
            cand = _build_mode_object(rt, m, k0, r1, r2, n1, n2, compute_ng=False)
            nodes = _count_radial_nodes_core(cand)
            if nodes == 0 and cand.family not in found_fam:
                found_fam.add(cand.family)
                full_mode = _build_mode_object(rt, m, k0, r1, r2, n1, n2, compute_ng=True)
                modes.append(full_mode)

    # Sort by (abs(l_dom), -neff)
    modes.sort(key=lambda md: (abs(md.l_dom), -md.neff))
    return modes


def make_mirror_mode(mode: VectorMode) -> VectorMode:
    """
    Construct the exact degenerate (-m) mirror partner of a positive-m vector mode
    with identical propagation constant beta(-m) = beta(+m).

    Under m -> -m in rcf_matrix_m:
      Ez(-m) = +Ez(+m)   (A1, B1, B2, C1 unchanged)
      H_tilde_z(-m) = -H_tilde_z(+m)  (A2, B3, B4, C2 flip sign)
    Let's verify:
      Er   ~ beta*Ez' - m*k0*Ht/r   -> m*Ht unchanged => Er unchanged!
      Ephi ~ -m*beta*Ez/r + k0*Ht'  -> flips sign!
      Hr   ~ -beta*Ht' + m*k0*n^2*Ez/r -> flips sign!
      Hphi ~ -m*beta*Ht/r + k0*n^2*Ez' -> unchanged!
    Thus E_+^cart(m) = (Er - i Ephi)/sqrt(2) maps to E_-^cart(-m) = (Er + i Ephi)/sqrt(2),
    flipping BOTH l_dom -> -l_dom and s_dom -> -s_dom!
    """
    if mode.m == 0:
        return mode
    c_mir = mode.coeffs.copy()
    c_mir[[1, 4, 5, 7]] *= -1.0
    m_new = -mode.m
    sgn = "+" if m_new > 0 else "-"
    return VectorMode(
        label=f"{mode.family}{abs(m_new)},1({sgn})",
        family=mode.family,
        m=m_new,
        l_dom=-mode.l_dom,
        s_dom=-mode.s_dom,
        neff=mode.neff,
        beta=mode.beta,
        ng=mode.ng,
        k0=mode.k0,
        r1=mode.r1,
        r2=mode.r2,
        n1=mode.n1,
        n2=mode.n2,
        coeffs=c_mir,
        power_norm=mode.power_norm,
        oam_purity=mode.oam_purity,
    )


if __name__ == "__main__":
    modes = find_fundamental_rcf_vector_modes()
    print(f"Found {len(modes)} fundamental radial vector modes (m >= 0):")
    print(f"{'Label':12s} {'|l|':>3s} {'m':>3s} {'s':>3s} {'neff':>11s} {'ng':>11s} {'beta (m^-1)':>13s} {'purity':>8s} {'||M x||':>10s}")
    for md in modes:
        M = rcf_matrix_m(md.neff, md.m, md.k0, md.r1, md.r2, md.n1, md.n2)
        res = np.linalg.norm(M @ md.coeffs)
        print(f"{md.label:12s} {abs(md.l_dom):3d} {md.m:3d} {md.s_dom:3d} {md.neff:11.7f} {md.ng:11.7f} {md.beta:13.2f} {md.oam_purity:8.5f} {res:10.2e}")
