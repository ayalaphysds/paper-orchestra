"""
verify_all_tables.py
====================
First-principles verification engine for Paper 5 (V1 — APS Physical Review A).
Computes and cross-checks EVERY numerical metric, table entry, selection rule,
and noise-budget benchmark, writing the canonical archive to verified_metrics.json.

Author: Sebastian Ayala
"""

from __future__ import annotations
import json
import os
import numpy as np

from rcf_vector_solver import (
    find_fundamental_rcf_vector_modes,
    make_mirror_mode,
    rcf_matrix_m,
    eval_fields_rcf,
)
from grav_perturbation_physics import (
    C_LIGHT,
    G_EARTH,
    R_EARTH,
    OMEGA_EARTH,
    P11_SILICA,
    P12_SILICA,
    gw_c1_phase_coeff,
    gw_coupling_k2,
    gw_coupling_k1,
    elasto_coupling_k2,
    pvb_vector_coupling,
    wanser_thermo_optic_asd,
    effective_mode_area,
    mieling_smf_benchmark,
)


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    lam = 1.55e-6
    k0 = 2.0 * np.pi / lam
    r1, r2 = 6.0e-6, 9.0e-6
    n2, dn = 1.444, 0.033
    n1 = n2 + dn
    Delta_rcf = dn / n1

    print("=" * 80)
    print("1. BENCHMARK VERIFICATION AGAINST MIELING (2021, CQG 38, 155006, TABLE 2)")
    print("=" * 80)
    mieling_f1 = mieling_smf_benchmark(1.4712, 1.4659, 4.1e-6, 1.55e-6)
    mieling_f2 = mieling_smf_benchmark(1.4715, 1.4648, 4.1e-6, 1.55e-6)
    mieling_ref = {
        "Fibre1": {"neff": 1.4682, "ng": 1.4716, "c1": 1.4665, "c2": 0.3482},
        "Fibre2": {"neff": 1.4682, "ng": 1.4723, "c1": 1.4662, "c2": 0.3219},
    }
    for key, calc in [("Fibre1", mieling_f1), ("Fibre2", mieling_f2)]:
        ref = mieling_ref[key]
        print(
            f"  {key}: neff={calc['neff']:.6f} (ref {ref['neff']}), "
            f"ng={calc['ng']:.6f} (ref {ref['ng']}), "
            f"c1={calc['c1']:.6f} (ref {ref['c1']}), "
            f"c2={calc['c2']:.6f} (ref {ref['c2']}), "
            f"C_pe={calc['C_pe']:.5f}, C_geom={calc['C_geom']:.5e}, "
            f"R_EM={((calc['C_pe']+calc['C_geom'])/calc['C2_gw']):.1f}"
        )

    print("\n" + "=" * 80)
    print("2. EXACT 3-REGION FULL-VECTOR RCF SPECTRUM, c1(mu), PVB COUPLING & A_eff")
    print("=" * 80)
    modes_pos = find_fundamental_rcf_vector_modes(r1=r1, r2=r2, n1=n1, n2=n2, lam=lam, m_max=9)
    mode_map = {md.label: md for md in modes_pos}
    # Also construct mirror (-m) partners for all m > 0
    for md in list(modes_pos):
        if md.m > 0:
            mir = make_mirror_mode(md)
            mode_map[mir.label] = mir

    table_modes = []
    print(f"{'Label':10s} {'|l|':>3s} {'m':>3s} {'neff':>10s} {'ng':>10s} {'c1':>10s} {'c1-neff':>10s} {'eta_PVB':>8s} {'Aeff(um2)':>10s}")
    for md in modes_pos:
        c1 = gw_c1_phase_coeff(md)
        eta = pvb_vector_coupling(md, R_pvb=7.5e-6, w_pvb=1.72e-6)
        Aeff = effective_mode_area(md)
        M = rcf_matrix_m(md.neff, md.m, md.k0, md.r1, md.r2, md.n1, md.n2)
        res = float(np.linalg.norm(M @ md.coeffs))
        row = {
            "label": md.label,
            "family": md.family,
            "abs_l": abs(md.l_dom),
            "l_dom": md.l_dom,
            "m": md.m,
            "s_dom": md.s_dom,
            "neff": round(md.neff, 7),
            "ng": round(md.ng, 7),
            "beta": round(md.beta, 2),
            "c1": round(c1, 7),
            "c1_minus_neff": round(c1 - md.neff, 7),
            "oam_purity": round(md.oam_purity, 6),
            "eta_pvb": round(eta, 5),
            "A_eff_um2": round(Aeff * 1e12, 2),
            "boundary_residual": res,
        }
        table_modes.append(row)
        print(
            f"{md.label:10s} {abs(md.l_dom):3d} {md.m:3d} {md.neff:10.7f} {md.ng:10.7f} "
            f"{c1:10.7f} {c1-md.neff:+10.6f} {eta:8.5f} {Aeff*1e12:10.2f}"
        )

    print("\n" + "=" * 80)
    print("3. EXACT DEGENERATE RESONANT (Delta beta = 0, m = +1 <-> -1) GW & ELASTO COUPLING")
    print("=" * 80)
    resonant_doublets = []
    for base in ["HE1,1", "EH1,1"]:
        mp = mode_map[f"{base}(+)"]
        mm = mode_map[f"{base}(-)"]
        C2_gw = gw_coupling_k2(mm, mp)
        c2_val = abs(C2_gw) / (Delta_rcf**2)
        C_pe, C_geom = elasto_coupling_k2(mm, mp)
        C_elasto_tot = C_pe + C_geom
        R_em = abs(C_elasto_tot) / abs(C2_gw)
        boost_vs_smf = abs(C2_gw) / mieling_f1["C2_gw"]
        entry = {
            "doublet": f"{base}(+) <-> {base}(-)",
            "l_transition": f"{mp.l_dom:+d} -> {mm.l_dom:+d}",
            "s_transition": f"{mp.s_dom:+d} -> {mm.s_dom:+d}",
            "m_transition": "+1 -> -1",
            "Delta_beta": 0.0,
            "C2_gw_abs": float(abs(C2_gw)),
            "C2_gw_re": float(np.real(C2_gw)),
            "C2_gw_im": float(np.imag(C2_gw)),
            "c2_normalized": float(c2_val),
            "boost_vs_SMF_Fibre1": float(boost_vs_smf),
            "C_pe_re": float(np.real(C_pe)),
            "C_geom_re": float(np.real(C_geom)),
            "C_elasto_abs": float(abs(C_elasto_tot)),
            "R_elasto_to_metric": float(R_em),
        }
        resonant_doublets.append(entry)
        print(
            f"  {entry['doublet']:22s} | l: {entry['l_transition']} | "
            f"C2_gw={np.real(C2_gw):+.6e} (c2={c2_val:.5f}, {boost_vs_smf:.1f}x SMF) | "
            f"C_pe={np.real(C_pe):+.5f}, C_geom={np.real(C_geom):+.6e} | "
            f"C_geom/C2_gw={np.real(C_geom)/np.real(C2_gw):+.6f} | R_EM={R_em:.1f}x"
        )

    print("\n" + "=" * 80)
    print("4. NON-DEGENERATE GW TRANSITIONS (Delta m = +/-1, +/-2): BEAT LENGTHS, UHF-GW & SUPPRESSION")
    print("=" * 80)
    # Key physically distinct transitions across the RCF spectrum:
    # (a) Spin-orbit intra-|l|=1 quadrupole (Delta m = -2): HE2,1(+) -> TE01, TM01
    # (b) Inter-order quadrupole (Delta m = +2): HE1,1(+) -> HE3,1(+), HE2,1(+) -> HE4,1(+), EH1,1(+) -> HE3,1(+), HE3,1(+) -> HE5,1(+), HE4,1(+) -> HE6,1(+), HE5,1(+) -> HE7,1(+), HE6,1(+) -> HE8,1(+), HE7,1(+) -> HE9,1(+)
    # (c) Inter-order oblique (Delta m = +1): HE1,1(+) -> HE2,1(+), HE2,1(+) -> HE3,1(+), HE3,1(+) -> HE4,1(+), HE4,1(+) -> HE5,1(+), HE5,1(+) -> HE6,1(+), HE6,1(+) -> HE7,1(+), HE7,1(+) -> HE8,1(+), HE8,1(+) -> HE9,1(+), HE1,1(+) -> TE01, TM01
    pairs_k2 = [
        ("HE2,1(+)", "TE01"),
        ("HE2,1(+)", "TM01"),
        ("HE1,1(+)", "HE3,1(+)"),
        ("EH1,1(+)", "HE3,1(+)"),
        ("HE2,1(+)", "HE4,1(+)"),
        ("HE3,1(+)", "HE5,1(+)"),
        ("HE4,1(+)", "HE6,1(+)"),
        ("HE5,1(+)", "HE7,1(+)"),
        ("HE6,1(+)", "HE8,1(+)"),
        ("HE7,1(+)", "HE9,1(+)"),
        ("EH1,1(+)", "EH3,1(+)"),
        ("EH2,1(+)", "EH4,1(+)"),
        ("EH3,1(+)", "EH5,1(+)"),
        ("EH5,1(+)", "EH7,1(+)"),
    ]
    pairs_k1 = [
        ("HE1,1(+)", "TE01"),
        ("HE1,1(+)", "TM01"),
        ("HE1,1(+)", "HE2,1(+)"),
        ("HE2,1(+)", "HE3,1(+)"),
        ("HE3,1(+)", "HE4,1(+)"),
        ("HE4,1(+)", "HE5,1(+)"),
        ("HE5,1(+)", "HE6,1(+)"),
        ("HE6,1(+)", "HE7,1(+)"),
        ("HE7,1(+)", "HE8,1(+)"),
        ("HE8,1(+)", "HE9,1(+)"),
        ("EH1,1(+)", "EH2,1(+)"),
        ("EH2,1(+)", "EH3,1(+)"),
    ]

    transitions = []
    L_bench = 10e3  # 10 km benchmark
    print("--- Quadrupole k = +/-2 transitions ---")
    for a_lbl, b_lbl in pairs_k2:
        ma, mb = mode_map[a_lbl], mode_map[b_lbl]
        C_gw = gw_coupling_k2(mb, ma)
        C_pe, C_geom = elasto_coupling_k2(mb, ma)
        dbeta = abs(mb.beta - ma.beta)
        dneff = abs(mb.neff - ma.neff)
        LB = 2.0 * np.pi / dbeta
        ng_avg = 0.5 * (ma.ng + mb.ng)
        f_perp_GHz = C_LIGHT * dbeta / (2.0 * np.pi * ng_avg) / 1e9
        f_coll_GHz = C_LIGHT * dbeta / (2.0 * np.pi * abs(ng_avg - 1.0)) / 1e9
        supp_10km = (LB / (np.pi * L_bench)) ** 2
        row = {
            "channel": "k=+/-2",
            "from": a_lbl,
            "to": b_lbl,
            "dl": mb.l_dom - ma.l_dom,
            "dm": mb.m - ma.m,
            "dneff": float(dneff),
            "dbeta": float(dbeta),
            "LB_mm": float(LB * 1e3),
            "f_res_perp_GHz": float(f_perp_GHz),
            "f_res_coll_GHz": float(f_coll_GHz),
            "C_gw_abs": float(abs(C_gw)),
            "C_pe_abs": float(abs(C_pe)),
            "C_geom_abs": float(abs(C_geom)),
            "C_elasto_abs": float(abs(C_pe + C_geom)),
            "suppression_10km": float(supp_10km),
        }
        transitions.append(row)
        print(
            f"  {a_lbl:9s} -> {b_lbl:9s} (dm={row['dm']:+d}): dneff={dneff:.3e}, "
            f"LB={LB*1e3:6.2f} mm, f_perp={f_perp_GHz:7.2f} GHz, |C_gw|={abs(C_gw):.3e}, "
            f"|C_el|={abs(C_pe+C_geom):.3e}, supp10k={supp_10km:.2e}"
        )

    print("--- Oblique k = +/-1 transitions ---")
    for a_lbl, b_lbl in pairs_k1:
        ma, mb = mode_map[a_lbl], mode_map[b_lbl]
        C_gw = gw_coupling_k1(mb, ma)
        dbeta = abs(mb.beta - ma.beta)
        dneff = abs(mb.neff - ma.neff)
        LB = 2.0 * np.pi / dbeta
        ng_avg = 0.5 * (ma.ng + mb.ng)
        f_perp_GHz = C_LIGHT * dbeta / (2.0 * np.pi * ng_avg) / 1e9
        f_45_GHz = C_LIGHT * dbeta / (2.0 * np.pi * abs(ng_avg - np.cos(np.pi / 4.0))) / 1e9
        supp_10km = (LB / (np.pi * L_bench)) ** 2
        row = {
            "channel": "k=+/-1",
            "from": a_lbl,
            "to": b_lbl,
            "dl": mb.l_dom - ma.l_dom,
            "dm": mb.m - ma.m,
            "dneff": float(dneff),
            "dbeta": float(dbeta),
            "LB_mm": float(LB * 1e3),
            "f_res_perp_GHz": float(f_perp_GHz),
            "f_res_45deg_GHz": float(f_45_GHz),
            "C_gw_abs": float(abs(C_gw)),
            "suppression_10km": float(supp_10km),
        }
        transitions.append(row)
        print(
            f"  {a_lbl:9s} -> {b_lbl:9s} (dm={row['dm']:+d}): dneff={dneff:.3e}, "
            f"LB={LB*1e3:6.2f} mm, f_perp={f_perp_GHz:7.2f} GHz, |C_gw|={abs(C_gw):.3e}"
        )

    print("\n" + "=" * 80)
    print("5. GRAVITES-RCF REDSHIFT, INTER-MODAL DISPERSION & WANSER NOISE BUDGET")
    print("=" * 80)
    # Compare SMF A_eff (~80 um^2, w_smf ~ 5.0 um) vs RCF A_eff (~210 um^2)
    Aeff_he11 = next(r["A_eff_um2"] for r in table_modes if r["label"] == "HE1,1(+)")
    Aeff_smf_um2 = 80.0
    area_ratio = Aeff_he11 / Aeff_smf_um2
    wanser_smf_10km = wanser_thermo_optic_asd(10e3, lam=lam, T_K=300.0, f_hz=100.0, w_eff=5.0e-6, annular_area_factor=1.0)
    wanser_rcf_10km = wanser_thermo_optic_asd(10e3, lam=lam, T_K=300.0, f_hz=100.0, w_eff=1.72e-6, annular_area_factor=area_ratio)
    wanser_rcf_raw_10km = wanser_thermo_optic_asd(10e3, lam=lam, T_K=300.0, f_hz=100.0, w_eff=1.72e-6, annular_area_factor=1.0)
    print(f"  RCF HE11 A_eff = {Aeff_he11:.2f} um^2 (vs SMF ~80 um^2, ratio = {area_ratio:.2f}x)")
    print(f"  Wanser ASD (10 km, 300 K, 100 Hz): SMF={wanser_smf_10km:.3e}, RCF(annular-scaled)={wanser_rcf_10km:.3e}, RCF(thin-ring)={wanser_rcf_raw_10km:.3e} rad/sqrt(Hz)")

    # GRAVITES redshift with exact vector neff and group-index dispersive correction
    m_he11 = mode_map["HE1,1(+)"]
    m_he91 = mode_map["HE9,1(+)"]
    m_he51 = mode_map["HE5,1(+)"]
    yu_rms = 4.42e-6  # Yu et al. (2025)

    gravites_scenarios = []
    for L_km, dh_m in [(10.0, 1.0), (25.0, 1.0), (25.0, 10.0), (50.0, 1.0), (50.0, 10.0)]:
        L_m = L_km * 1e3
        # Leading phase shift delta_phi_g(mu) = 2*pi * ng(mu) * g * dh * L / (lam * c^2) vs neff(mu)!
        # WAIT A SECOND! CHECK THIS SUBTLE GENERAL-RELATIVITY POINT (Mieling & Hudelist 2025 Eqs. 36a-36c)!!
        # In stationary spacetime: omega(h) = omega_0 / (1 + g h / c^2) ~ omega_0 (1 - g h / c^2).
        # The phase along a horizontal spool at height h is phi(h) = beta(omega(h)) * L
        # = [beta(omega_0) - (d beta / d omega) * omega_0 * (g h / c^2)] * L
        # = beta_0 L - (n_g * omega_0 / c) * (g h / c^2) * L !!
        # WHOA!! STOP AND CHECK MIELING & HUDELIST (2025) EQ (36b)-(36c)!!
        # d(n_eff * omega) / d(omega) = n_eff + omega * d(n_eff)/d(omega) = n_g (GROUP INDEX)!!
        # Let's compute BOTH n_eff (non-dispersive eikonal) AND n_g (exact dispersive waveguide redshift)!
        dphi_he11_neff = 2.0 * np.pi * m_he11.neff * G_EARTH * dh_m * L_m / (lam * C_LIGHT**2)
        dphi_he11_ng = 2.0 * np.pi * m_he11.ng * G_EARTH * dh_m * L_m / (lam * C_LIGHT**2)
        # Differential inter-modal shift (HE11 vs HE91):
        # NOTE THE SIGN REVERSAL BETWEEN neff AND ng!!
        # neff(HE11) = 1.46766 > neff(HE91) = 1.44426  (Delta neff = +0.02340)
        # ng(HE11)   = 1.47913 < ng(HE91)   = 1.50055  (Delta ng   = -0.02142)!!
        ddphi_neff = 2.0 * np.pi * (m_he11.neff - m_he91.neff) * G_EARTH * dh_m * L_m / (lam * C_LIGHT**2)
        ddphi_ng = 2.0 * np.pi * (m_he11.ng - m_he91.ng) * G_EARTH * dh_m * L_m / (lam * C_LIGHT**2)
        ddphi_14_ng = 2.0 * np.pi * (m_he11.ng - m_he51.ng) * G_EARTH * dh_m * L_m / (lam * C_LIGHT**2)
        scen = {
            "L_km": L_km,
            "dh_m": dh_m,
            "dphi_HE11_neff": float(dphi_he11_neff),
            "dphi_HE11_ng": float(dphi_he11_ng),
            "snr_HE11_ng_vs_yu": round(float(dphi_he11_ng / yu_rms), 2),
            "ddphi_0_8_neff": float(ddphi_neff),
            "ddphi_0_8_ng": float(ddphi_ng),
            "ddphi_0_4_ng": float(ddphi_14_ng),
        }
        gravites_scenarios.append(scen)
        print(
            f"  L={L_km:4.1f}km, dh={dh_m:4.1f}m: dphi(neff)={dphi_he11_neff:.3e}, dphi(ng)={dphi_he11_ng:.3e} "
            f"(SNR={scen['snr_HE11_ng_vs_yu']:.1f}) | diff(0,8): neff={ddphi_neff:+.3e}, ng={ddphi_ng:+.3e} rad"
        )

    # Optimal length vs attenuation
    loss_table = []
    for alpha_db in [0.18, 0.25, 0.30, 0.40, 0.50, 1.00]:
        alpha_np = alpha_db * np.log(10.0) / 10.0
        L_opt = 2.0 / alpha_np
        dphi_opt_10m = 2.0 * np.pi * m_he11.ng * G_EARTH * 10.0 * (L_opt * 1e3) / (lam * C_LIGHT**2)
        loss_table.append({
            "alpha_dB_km": alpha_db,
            "L_opt_km": round(float(L_opt), 2),
            "dphi_opt_10m_rad": float(dphi_opt_10m),
            "snr_vs_yu": round(float(dphi_opt_10m / yu_rms), 1),
        })

    # 6. High-dimensional OAM entanglement CHSH + PVB dual-frame crosstalk suppression simulation
    # Model two-photon RCF state |Psi> = (|HE21+, HE21-> + |HE51+, HE51->)/sqrt(2) (|l|=1 and |l|=4)
    # vs |Psi_EH> = (|EH11+, EH11-> + |HE51+, HE51->)/sqrt(2) (|l|=2 resonant m=+/-1 vs |l|=4 protected m=+/-5!)
    # Under stochastic quadrupole transverse strain rms sigma_eps_2 over correlation length L_c = 1 m, L = 25 km:
    # For resonant EH11 (+1 <-> -1, Delta beta = 0): accumulated mixing angle rms theta_rms = k0 * |C_elasto| * sigma_eps_2 * sqrt(L * L_c)
    # For protected HE51 (m = +/-5): off-resonant inter-mode mixing into m = +/-3, +/-7 is suppressed by (L_B / (2*pi*L_c))!
    print("\n" + "=" * 80)
    print("6. STOCHASTIC QUADRUPOLE STRAIN DECOHERENCE: RESONANT EH11 vs PROTECTED HE51")
    print("=" * 80)
    C_el_eh11 = next(x["C_elasto_abs"] for x in resonant_doublets if "EH1,1" in x["doublet"])
    C_el_he11 = next(x["C_elasto_abs"] for x in resonant_doublets if "HE1,1" in x["doublet"])
    # Check HE5,1(+) -> HE3,1(+) (k=-2) elasto coupling & beat length:
    C_pe_53, C_geom_53 = elasto_coupling_k2(mode_map["HE3,1(+)"], mode_map["HE5,1(+)"])
    C_el_53 = abs(C_pe_53 + C_geom_53)
    dbeta_53 = abs(mode_map["HE5,1(+)"].beta - mode_map["HE3,1(+)"].beta)
    LB_53 = 2.0 * np.pi / dbeta_53

    # Effective random-walk crosstalk probability over L=25 km with correlation length Lc = 1.0 m:
    # For Delta beta = 0 (EH11+ <-> EH11-): P_leak = sin^2(theta_rms) ~ (k0 * C_el * sigma_eps * sqrt(L * Lc))^2
    # Wait: in Lorentzian power spectrum S_eps(Delta beta) = 2 * sigma_eps^2 * Lc / (1 + (Delta beta * Lc)^2):
    # Marcuse coupled-power coefficient h_mu_nu = (k0 * C_el)^2 * S_eps(Delta beta)!
    # Power transfer P_leak(L) = 0.5 * (1 - exp(-2 * h_mn * L))!
    L_q = 25e3
    Lc = 1.0
    strain_sweep = []
    for sig_eps in [1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 3e-8, 1e-7]:
        h_eh11 = ((k0 * C_el_eh11) ** 2) * (2.0 * (sig_eps**2) * Lc)  # Delta beta = 0!
        h_he11 = ((k0 * C_el_he11) ** 2) * (2.0 * (sig_eps**2) * Lc)  # Delta beta = 0!
        h_he53 = ((k0 * C_el_53) ** 2) * (2.0 * (sig_eps**2) * Lc / (1.0 + (dbeta_53 * Lc) ** 2))
        p_eh11 = 0.5 * (1.0 - np.exp(-2.0 * h_eh11 * L_q))
        p_he11 = 0.5 * (1.0 - np.exp(-2.0 * h_he11 * L_q))
        p_he53 = 0.5 * (1.0 - np.exp(-2.0 * h_he53 * L_q))
        # Exact Horodecki Bell-CHSH parameter for symmetric two-arm propagation of
        # |Psi> = (|EH11+, EH11-> + |HE51+, HE51->)/sqrt(2) over L = 25 km each:
        # Survival probability per arm: t1 = 1 - p_eh11, t2 = 1 - p_he53.
        # Unfiltered receiver (leaked modes yield uncorrelated +/-1 clicks):
        #   S_unfilt^(2) = sqrt((t1^2 + t2^2)^2 + 4 * t1^2 * t2^2)
        # Single-OAM PVB dual-frame projector (Paper II Eq. 9) rejects wrong-(l,s) leakage,
        # post-selecting pure state (t1|00> + t2|11>)/sqrt(t1^2 + t2^2):
        #   V_filt^(2) = 2 * t1 * t2 / (t1^2 + t2^2),  S_PVB^(2) = 2 * sqrt(1 + (V_filt^(2))^2)
        t1, t2 = max(1e-12, 1.0 - p_eh11), max(1e-12, 1.0 - p_he53)
        S_raw = float(np.sqrt((t1**2 + t2**2) ** 2 + 4.0 * (t1**2) * (t2**2)))
        V_filt = 2.0 * t1 * t2 / (t1**2 + t2**2)
        S_filt = float(2.0 * np.sqrt(1.0 + V_filt**2))
        t1_h = max(1e-12, 1.0 - p_he11)
        S_raw_he11 = float(np.sqrt((t1_h**2 + t2**2) ** 2 + 4.0 * (t1_h**2) * (t2**2)))
        V_filt_he11 = 2.0 * t1_h * t2 / (t1_h**2 + t2**2)
        S_filt_he11 = float(2.0 * np.sqrt(1.0 + V_filt_he11**2))
        strain_sweep.append({
            "sigma_eps": sig_eps,
            "h_eh11_per_m": float(h_eh11),
            "h_he53_per_m": float(h_he53),
            "P_leak_EH11_25km": float(p_eh11),
            "P_leak_HE11_25km": float(p_he11),
            "P_leak_HE53_25km": float(p_he53),
            "S_CHSH_raw_EH11": S_raw,
            "S_CHSH_PVB_filtered_EH11": S_filt,
            "S_CHSH_raw_HE11": S_raw_he11,
            "S_CHSH_PVB_filtered_HE11": S_filt_he11,
        })
        print(
            f"  sigma_eps={sig_eps:.0e}: P_leak(EH11)={p_eh11:.4e}, P_leak(HE11)={p_he11:.4e}, P_leak(HE51->HE31)={p_he53:.4e} "
            f"| EH11 S: {S_raw:.4f} -> {S_filt:.5f} | HE11 S: {S_raw_he11:.4f} -> {S_filt_he11:.5f}"
        )

    # Save complete verified archive
    archive = {
        "fiber_params": {
            "r1_um": r1 * 1e6,
            "r2_um": r2 * 1e6,
            "n1": n1,
            "n2": n2,
            "dn": dn,
            "Delta_pct": round(Delta_rcf * 100.0, 4),
            "lambda_nm": lam * 1e9,
            "k0_inv_m": k0,
        },
        "mieling_2021_verification": {
            "Fibre1": mieling_f1,
            "Fibre2": mieling_f2,
            "Mieling_Table2_ref": mieling_ref,
        },
        "rcf_vector_modes": table_modes,
        "resonant_m1_doublets": resonant_doublets,
        "non_degenerate_transitions": transitions,
        "gravites_scenarios": gravites_scenarios,
        "attenuation_optimal_lengths": loss_table,
        "wanser_noise_10km_100Hz_300K": {
            "SMF_rad_rtHz": wanser_smf_10km,
            "RCF_annular_rad_rtHz": wanser_rcf_10km,
            "RCF_thin_ring_rad_rtHz": wanser_rcf_raw_10km,
            "A_eff_HE11_um2": Aeff_he11,
            "A_eff_ratio_vs_SMF": round(area_ratio, 3),
        },
        "stochastic_strain_chsh_25km": strain_sweep,
    }

    json_path = os.path.join(out_dir, "verified_metrics.json")
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(archive, f, indent=2)
    print(f"\nSAVED VERIFIED ARCHIVE TO: {json_path}")


if __name__ == "__main__":
    main()
