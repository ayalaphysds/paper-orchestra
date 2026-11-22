"""
generate_figures.py
===================
Generates all four publication-grade vector PDF figures (APS Physical Review A
double-column revtex4-2 format) for Paper 5 V1 directly from verified_metrics.json
and the first-principles solvers.

Figures produced in Paper 5/V1/figures/:
  1. fig1_vector_rcf_spectrum.pdf
  2. fig2_gw_selection_diffeomorphism.pdf
  3. fig3_gravites_noise_budget.pdf
  4. fig4_quantum_strain_chsh.pdf

Author: Sebastian Ayala
"""

from __future__ import annotations
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from grav_perturbation_physics import (
    C_LIGHT,
    G_EARTH,
    wanser_thermo_optic_asd,
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

with open(os.path.join(BASE_DIR, "verified_metrics.json"), "r", encoding="utf-8") as f:
    DATA = json.load(f)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 9.0,
    "axes.labelsize": 9.8,
    "axes.titlesize": 10.0,
    "legend.fontsize": 7.6,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.65,
})


def make_fig1():
    modes = DATA["rcf_vector_modes"]
    he = sorted([m for m in modes if m["family"] == "HE"], key=lambda x: x["abs_l"])
    eh = sorted([m for m in modes if m["family"] == "EH"], key=lambda x: x["abs_l"])
    te = next(m for m in modes if m["label"] == "TE01")
    tm = next(m for m in modes if m["label"] == "TM01")

    l_he = np.array([m["abs_l"] for m in he])
    ne_he = np.array([m["neff"] for m in he])
    ng_he = np.array([m["ng"] for m in he])
    c1_he = np.array([m["c1"] for m in he])
    eta_he = np.array([m["eta_pvb"] for m in he])

    l_eh = np.array([m["abs_l"] for m in eh])
    ne_eh = np.array([m["neff"] for m in eh])
    ng_eh = np.array([m["ng"] for m in eh])
    eta_eh = np.array([m["eta_pvb"] for m in eh])

    # Spin-orbit splitting neff(HE) - neff(EH) for |l| = 2..8
    he_by_l = {m["abs_l"]: m for m in he}
    eh_by_l = {m["abs_l"]: m for m in eh}
    l_so = np.arange(2, 9)
    dn_so = np.array([(he_by_l[l]["neff"] - eh_by_l[l]["neff"]) * 1e5 for l in l_so])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), dpi=300)

    # Panel (a): neff (left) and ng (right)
    c_ne, c_ng = "#1B4F72", "#B03A2E"
    ax1_r = ax1.twinx()
    p1 = ax1.plot(l_he, ne_he, "o-", color=c_ne, ms=5.2, label=r"$n_{\mathrm{eff}}$ ($\mathrm{HE}_{|l|+1,1}$, left)")
    p2 = ax1.plot(l_eh, ne_eh, "s--", color="#2E86C1", ms=4.2, mfc="white", label=r"$n_{\mathrm{eff}}$ ($\mathrm{EH}_{|l|-1,1}$, left)")
    ax1.axhline(1.444, color="#7F8C8D", ls=":", lw=1.0)
    p3 = ax1_r.plot(l_he, ng_he, "^-", color=c_ng, ms=5.0, label=r"$n_g = c\partial\beta/\partial\omega$ ($\mathrm{HE}$, right)")
    p4 = ax1_r.plot(l_eh, ng_eh, "v:", color="#E67E22", ms=4.2, mfc="white", label=r"$n_g$ ($\mathrm{EH}$, right)")

    ax1.set_xlabel(r"Dominant OAM Order $|l|$")
    ax1.set_ylabel(r"Effective Phase Index $n_{\mathrm{eff}}(l,s)$", color=c_ne)
    ax1.tick_params(axis="y", labelcolor=c_ne)
    ax1.set_xticks(np.arange(0, 9))
    ax1.set_ylim(1.441, 1.4715)
    ax1.grid(True, ls=":", alpha=0.45)

    ax1_r.set_ylabel(r"Waveguide Group Index $n_g(l,s)$", color=c_ng)
    ax1_r.tick_params(axis="y", labelcolor=c_ng)
    ax1_r.set_ylim(1.476, 1.5045)

    lines = p1 + p2 + p3 + p4
    ax1.legend(lines, [ln.get_label() for ln in lines], loc="upper center", frameon=True, framealpha=0.95, fontsize=7.2)
    ax1.set_title(r"(a) Exact 3-Region Vector RCF Dispersion ($n_{\mathrm{eff}}$ vs. $n_g$)", fontweight="bold", pad=8)

    # Inset in Panel (a): Spin-orbit splitting sign inversion (placed on ax1_r in open mid-left space so zero lines cross it)
    ins1 = ax1_r.inset_axes([0.12, 0.28, 0.37, 0.33])
    bar_cols = ["#1E8449" if v > 0 else "#C0392B" for v in dn_so]
    ins1.bar(l_so, dn_so, width=0.58, color=bar_cols, edgecolor="black", lw=0.5, alpha=0.88)
    ins1.axhline(0, color="black", lw=0.7)
    ins1.set_xticks(l_so)
    ins1.tick_params(labelsize=6.4, pad=1.5)
    ins1.set_ylabel(r"$\Delta n_{\mathrm{eff}}^{\mathrm{SO}}\;(\times 10^{-5})$", fontsize=6.5, labelpad=1.5)
    ins1.set_xlabel(r"$|l|$ (SO flip $4{\to}5$)", fontsize=6.4, labelpad=1.5)
    ins1.set_ylim(-14.5, 4.0)
    ins1.set_facecolor("white")
    ins1.set_zorder(20)
    ins1.grid(True, axis="y", ls=":", alpha=0.4)

    # Panel (b): Vector PVB coupling eta_PVB (left) & GW longitudinal correction c1 - neff (right)
    c_eta, c_c1 = "#145A32", "#6C3483"
    ax2_r = ax2.twinx()
    q1 = ax2.plot(l_he, eta_he * 100, "o-", color=c_eta, ms=5.2, label=r"$\eta_{\mathrm{PVB}}$ ($\mathrm{HE}_{|l|+1,1}$, left)")
    q2 = ax2.plot(l_eh, eta_eh * 100, "s--", color="#27AE60", ms=4.5, mfc="white", label=r"$\eta_{\mathrm{PVB}}$ ($\mathrm{EH}_{|l|-1,1}$, left)")
    q3 = ax2.plot([1, 1], [te["eta_pvb"] * 100, tm["eta_pvb"] * 100], "D", color="#D35400", ms=5.2, label=r"$\mathrm{TE}_{01}/\mathrm{TM}_{01}$ ($\approx 49.6\%$)")
    q4 = ax2_r.plot(l_he, (c1_he - ne_he) * 1e3, "^-.", color=c_c1, ms=5.0, label=r"$c_1 - n_{\mathrm{eff}}$ [$\times 10^{-3}$] (right)")

    ax2.set_xlabel(r"Dominant OAM Order $|l|$")
    ax2.set_ylabel(r"Vector PVB Launch Efficiency $\eta_{\mathrm{PVB}}$ (%)", color=c_eta)
    ax2.tick_params(axis="y", labelcolor=c_eta)
    ax2.set_xticks(np.arange(0, 9))
    ax2.set_ylim(42, 104)
    ax2.grid(True, ls=":", alpha=0.45)

    ax2_r.set_ylabel(r"GW Longitudinal Correction $c_1 - n_{\mathrm{eff}}\;(\times 10^{-3})$", color=c_c1)
    ax2_r.tick_params(axis="y", labelcolor=c_c1)
    ax2_r.set_ylim(-32, 0)

    lines2 = q1 + q2 + q3 + q4
    ax2.legend(lines2, [ln.get_label() for ln in lines2], loc="lower left", frameon=True, framealpha=0.95, fontsize=7.3)
    ax2.set_title(r"(b) Full-Vector PVB Launch & GW Phase Parameter $c_1(\mu)$", fontweight="bold", pad=8)

    plt.tight_layout(pad=1.2)
    plt.savefig(os.path.join(FIG_DIR, "fig1_vector_rcf_spectrum.pdf"), bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    m1 = DATA["mieling_2021_verification"]["Fibre1"]
    res_d = DATA["resonant_m1_doublets"]
    he11 = next(x for x in res_d if "HE1,1" in x["doublet"])
    eh11 = next(x for x in res_d if "EH1,1" in x["doublet"])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4), dpi=300)

    # Panel (a): Grouped log-bar chart comparing |C2_gw|, |C_geom|/2 (exact diffeomorphism match!), and |C_pe|
    cats = ["SMF (Mieling)\n" + r"$\mathrm{HE}_{11}^\pm$ ($l{=}0$)",
            "RCF\n" + r"$\mathrm{HE}_{11}^\pm$ ($l{=}0$)",
            "RCF\n" + r"$\mathrm{EH}_{11}^\pm$ ($l{=}{\pm}2$)"]
    x = np.arange(len(cats))
    w = 0.25

    v_gw = [m1["C2_gw"], he11["C2_gw_abs"], eh11["C2_gw_abs"]]
    v_geom_half = [0.5 * m1["C_geom"], 0.5 * abs(he11["C_geom_re"]), 0.5 * abs(eh11["C_geom_re"])]
    v_pe = [m1["C_pe"], abs(he11["C_pe_re"]), abs(eh11["C_pe_re"])]

    b1 = ax1.bar(x - w, v_gw, width=w, color="#6C3483", edgecolor="black", lw=0.6, label=r"Direct TT-GW $|\mathcal{C}_{\mathrm{GW}}^{(2)}|$")
    b2 = ax1.bar(x, v_geom_half, width=w, color="#2E86C1", edgecolor="black", lw=0.6, hatch="//", label=r"Boundary $|\mathcal{C}_{\mathrm{geom}}|/2$ (exact match)")
    b3 = ax1.bar(x + w, v_pe, width=w, color="#D35400", edgecolor="black", lw=0.6, label=r"Bulk photoelastic $|\mathcal{C}_{\mathrm{PE}}|$")

    ax1.set_yscale("log")
    ax1.set_ylim(1e-6, 18.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=8.4)
    ax1.set_ylabel(r"Dimensionless Quadrupole Coupling $|\mathcal{C}^{(2)}|$")
    ax1.grid(True, axis="y", ls=":", alpha=0.45)

    # Value badges
    ax1.text(0 - w, v_gw[0] * 1.45, r"$4.5{\times}10^{-6}$", ha="center", va="bottom", fontsize=7.0, color="#4A235A", fontweight="bold")
    ax1.text(1 - w, v_gw[1] * 1.45, r"$73.0\times$ SMF", ha="center", va="bottom", fontsize=7.2, color="#4A235A", fontweight="bold")
    ax1.text(2 - w, v_gw[2] * 1.45, r"$92.4\times$ SMF", ha="center", va="bottom", fontsize=7.2, color="#4A235A", fontweight="bold")

    ax1.text(0 + w, v_pe[0] * 1.38, r"$\mathcal{R}_{\mathrm{EM}}{=}5.2{\times}10^4$", ha="center", va="bottom", fontsize=6.9, color="#A04000", fontweight="bold")
    ax1.text(1 + w, v_pe[1] * 1.38, r"$\mathcal{R}_{\mathrm{EM}}{=}717$", ha="center", va="bottom", fontsize=7.0, color="#A04000", fontweight="bold")
    ax1.text(2 + w, v_pe[2] * 1.45, r"$184\times$ lower!" + "\n" + r"($\mathcal{R}_{\mathrm{EM}}{=}5.1$)", ha="center", va="bottom", fontsize=7.0, color="#145A32", fontweight="bold")

    ax1.annotate(
        r"Exact diffeomorphism cancellation:" + "\n" + r"$\mathcal{C}_{\mathrm{GW}}^{(2)} - \frac{1}{2}\mathcal{C}_{\mathrm{geom}} = 0$ (7 digits)",
        xy=(1.0, v_geom_half[1]), xytext=(0.45, 2.2e-5),
        fontsize=7.0, color="#1B4F72",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EBF5FB", ec="#2E86C1", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#2E86C1", lw=0.9)
    )

    ax1.legend(loc="upper center", ncol=1, frameon=True, framealpha=0.95, fontsize=7.2)
    ax1.set_title(r"(a) Resonant $m{=}{\pm}1$ Doublets: Metric vs. Boundary & Photoelasticity", fontweight="bold", pad=8)

    # Panel (b): Non-degenerate UHF-GW phase-matching map |C_gw| vs f_res(perp)
    trans = DATA["non_degenerate_transitions"]
    k2_so = [t for t in trans if t["channel"] == "k=+/-2" and t["f_res_perp_GHz"] < 50]
    k2_inter = [t for t in trans if t["channel"] == "k=+/-2" and t["f_res_perp_GHz"] >= 50 and "HE" in t["from"] and "HE" in t["to"]]
    k1_inter = [t for t in trans if t["channel"] == "k=+/-1" and "HE" in t["from"] and "HE" in t["to"]]

    ax2.loglog([t["f_res_perp_GHz"] for t in k2_so], [t["C_gw_abs"] for t in k2_so], "D", color="#C0392B", ms=6.2,
               label=r"$k{=}{\pm}2$ spin-orbit ($\mathrm{EH}_{11}{\to}\mathrm{HE}_{31}$, $\mathrm{HE}_{21}{\to}\mathrm{TE}/\mathrm{TM}_{01}$)")
    ax2.loglog([t["f_res_perp_GHz"] for t in k2_inter], [t["C_gw_abs"] for t in k2_inter], "s-", color="#6C3483", ms=5.0,
               label=r"$k{=}{+}2$ inter-order ($\mathrm{HE}_{l+1,1}{\to}\mathrm{HE}_{l+3,1}$)")
    ax2.loglog([t["f_res_perp_GHz"] for t in k1_inter], [t["C_gw_abs"] for t in k1_inter], "o-", color="#1E8449", ms=5.0,
               label=r"$k{=}{+}1$ oblique ($\mathrm{HE}_{l+1,1}{\to}\mathrm{HE}_{l+2,1}$)")

    # Shade mechanical rigidity crossover f_mech ~ v_s / (2 r_2) ~ 0.33 GHz (well below 2.72 GHz!)
    ax2.axvspan(1.0, 2.0, color="#F2F3F4", alpha=0.6)
    ax2.axvline(0.33, color="#7F8C8D", ls="--", lw=1.0)

    # Label key spin-orbit points
    for t, dx, dy, txt in [
        (k2_so[2], 1.15, 0.55, r"$\mathrm{EH}_{11}{\to}\mathrm{HE}_{31}$ (2.72 GHz)"),
        (k2_so[0], 0.9, 1.45, r"$\mathrm{HE}_{21}{\to}\mathrm{TE}/\mathrm{TM}_{01}$" + "\n(14.1–16.8 GHz)"),
    ]:
        ax2.annotate(txt, xy=(t["f_res_perp_GHz"], t["C_gw_abs"]),
                     xytext=(t["f_res_perp_GHz"] * dx, t["C_gw_abs"] * dy),
                     fontsize=6.9, color="#7B241C",
                     arrowprops=dict(arrowstyle="->", color="#C0392B", lw=0.7))

    ax2.set_xlabel(r"Perpendicular-Incidence Phase-Matching Frequency $f_{\mathrm{res}}(\perp)$ (GHz)")
    ax2.set_ylabel(r"Dimensionless GW Coupling $|\mathcal{C}_{\mu\nu}^{\mathrm{GW}}|$")
    ax2.set_xlim(1.8, 2200)
    ax2.set_ylim(8e-5, 0.55)
    ax2.grid(True, which="major", ls=":", alpha=0.45)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=6.9)
    ax2.set_title(r"(b) Vector RCF UHF-GW Resonance Map ($f_{\mathrm{res}} \gg f_{\mathrm{mech}} \approx 0.33\,\mathrm{GHz}$)", fontweight="bold", pad=8)

    plt.tight_layout(pad=1.2)
    plt.savefig(os.path.join(FIG_DIR, "fig2_gw_selection_diffeomorphism.pdf"), bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    modes = DATA["rcf_vector_modes"]
    he = sorted([m for m in modes if m["family"] == "HE"], key=lambda x: x["abs_l"])
    he11 = he[0]
    he91 = he[-1]
    eh11 = next(x for x in DATA["resonant_m1_doublets"] if "EH1,1" in x["doublet"])

    lam = 1.55e-6
    k0 = 2.0 * np.pi / lam
    L_km = np.logspace(-1, 2, 300)
    L_m = L_km * 1e3

    # Panel (a) curves
    phi_red_10m = 2.0 * np.pi * he11["ng"] * G_EARTH * 10.0 * L_m / (lam * C_LIGHT**2)
    phi_red_1m = 2.0 * np.pi * he11["ng"] * G_EARTH * 1.0 * L_m / (lam * C_LIGHT**2)
    phi_diff_ng = 2.0 * np.pi * abs(he11["ng"] - he91["ng"]) * G_EARTH * 10.0 * L_m / (lam * C_LIGHT**2)
    phi_gw = 0.5 * he11["c1"] * 1e-21 * k0 * L_m
    amp_eh11_gw = eh11["C2_gw_abs"] * 1e-21 * k0 * L_m

    area_ratio = DATA["wanser_noise_10km_100Hz_300K"]["A_eff_ratio_vs_SMF"]
    wanser_rcf = np.array([wanser_thermo_optic_asd(Lm, lam=lam, T_K=300.0, f_hz=100.0, w_eff=1.72e-6, annular_area_factor=area_ratio) for Lm in L_m])
    yu_rms = 4.42e-6

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.6), dpi=300)

    ax1.loglog(L_km, phi_red_10m, "-", color="#1E8449", lw=2.0, label=r"Redshift $\Delta\phi_g(n_g)$ ($\Delta h{=}10\,\mathrm{m}$)")
    ax1.loglog(L_km, phi_red_1m, "--", color="#27AE60", lw=1.5, label=r"Redshift $\Delta\phi_g(n_g)$ ($\Delta h{=}1\,\mathrm{m}$)")
    ax1.loglog(L_km, phi_diff_ng, "-.", color="#2E86C1", lw=1.6, label=r"Dispersive $|\delta\Delta\phi_g(0,8)|$ ($\Delta h{=}10\,\mathrm{m}$)")
    ax1.loglog(L_km, wanser_rcf, "-", color="#34495E", lw=1.4, label=r"Wanser RCF floor ($300\,\mathrm{K}, 1\,\mathrm{Hz}$ BW)")
    ax1.axhline(yu_rms, color="#E67E22", ls="--", lw=1.5, label=r"Yu et al. (2025) RMS ($4.42\times 10^{-6}\,\mathrm{rad}$)")
    ax1.loglog(L_km, phi_gw, "-", color="#8E44AD", lw=1.8, label=r"GW phase $\delta\psi_{\mathrm{GW}}$ ($h{=}10^{-21}$)")
    ax1.loglog(L_km, amp_eh11_gw, ":", color="#C0392B", lw=1.8, label=r"GW $\mathrm{EH}_{11}^\pm$ amp. ($92.4\times$ SMF)")

    ax1.axvspan(17.4, 29.0, color="#D5F5E3", alpha=0.45, zorder=0)
    ax1.text(22.5, 4.5e-9, r"$L_{\mathrm{opt}}^{\mathrm{RCF}}$" + "\n(0.3–0.5\ndB/km)", ha="center", va="center",
             fontsize=7.2, color="#145A32", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#82E0AA", alpha=0.9, lw=0.6))

    phi_star = 2.0 * np.pi * he11["ng"] * G_EARTH * 10.0 * 25e3 / (lam * C_LIGHT**2)
    ax1.plot(25.0, phi_star, "*", color="#145A32", ms=11, zorder=6)
    ax1.annotate(
        r"GRAVITES-RCF Lab Regime" + "\n" + r"($L{=}25\,\mathrm{km}, \mathrm{SNR}{=}37.0$)",
        xy=(25.0, phi_star), xytext=(0.18, 5.5e-3),
        fontsize=7.4, color="#145A32", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.26", fc="#EAFAF1", ec="#1E8449", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#1E8449", lw=0.9, connectionstyle="arc3,rad=-0.12")
    )
    ax1.annotate(
        r"5–7 orders below thermal floor",
        xy=(3.0, 0.5 * he11["c1"] * 1e-21 * k0 * 3e3), xytext=(0.14, 1.8e-9),
        fontsize=7.2, color="#6C3483",
        bbox=dict(boxstyle="round,pad=0.22", fc="#F5EEF8", ec="#8E44AD", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#8E44AD", lw=0.9, connectionstyle="arc3,rad=0.12")
    )

    ax1.set_xlabel(r"Ring-Core Fiber Length $L$ (km)")
    ax1.set_ylabel(r"Phase Shift / Coupling Amplitude (rad)")
    ax1.set_xlim(0.1, 100)
    ax1.set_ylim(2e-17, 6e-2)
    ax1.grid(True, which="major", ls=":", alpha=0.45)
    ax1.set_title(r"(a) Gravitational Signal-vs.-Noise Landscape in Silica RCFs", fontweight="bold", pad=8)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.17), ncol=2, frameon=True, framealpha=0.96, fontsize=6.9, columnspacing=0.9)

    # Panel (b): Dispersive Sign-Inversion of Inter-Modal Gravitational Redshift (L=50 km, dh=10 m)
    ls = np.array([m["abs_l"] for m in he])
    L50 = 50e3
    dd_neff = np.array([2.0 * np.pi * (he11["neff"] - m["neff"]) * G_EARTH * 10.0 * L50 / (lam * C_LIGHT**2) for m in he]) * 1e6
    dd_ng = np.array([2.0 * np.pi * (he11["ng"] - m["ng"]) * G_EARTH * 10.0 * L50 / (lam * C_LIGHT**2) for m in he]) * 1e6

    ax2.plot(ls, dd_ng, "o-", color="#B03A2E", ms=5.5, lw=2.0, label=r"Exact dispersive GR ($\propto n_g(0) - n_g(l) < 0$)")
    ax2.plot(ls, dd_neff, "s--", color="#2E86C1", ms=5.0, lw=1.6, mfc="white", label=r"Naive non-dispersive ($\propto n_{\mathrm{eff}}(0) - n_{\mathrm{eff}}(l) > 0$)")
    ax2.axhline(0, color="black", lw=0.8)
    ax2.axhspan(-4.42, 4.42, facecolor="#FDEBD0", edgecolor="#E67E22", alpha=0.45, lw=0.6, zorder=0, label=r"Yu et al. (2025) $\pm 4.42\,\mu\mathrm{rad}$ RMS band")
    ax2.axhline(-4.42, color="#E67E22", ls=":", lw=1.1)
    ax2.axhline(+4.42, color="#E67E22", ls=":", lw=1.1)

    ax2.annotate(
        r"Complete sign inversion!" + "\n" + r"$\delta\Delta\phi_g(0,8) = -4.74\,\mu\mathrm{rad}$" + "\n" + r"(vs. naive $+5.18\,\mu\mathrm{rad}$)",
        xy=(8, dd_ng[-1]), xytext=(2.8, -5.2),
        fontsize=7.5, color="#922B21", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", fc="#FDEDEC", ec="#C0392B", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#C0392B", lw=0.9)
    )

    ax2.set_xlabel(r"OAM Order $l$ (referenced to $\mathrm{HE}_{11}^+$)")
    ax2.set_ylabel(r"Inter-Modal Gravitational Redshift $\delta\Delta\phi_g(0,l)$ ($\mu\mathrm{rad}$)")
    ax2.set_xticks(ls)
    ax2.set_ylim(-6.2, 6.2)
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.3)
    ax2.set_title(r"(b) Waveguide-Dispersive Sign Flip ($L{=}50\,\mathrm{km}$, $\Delta h{=}10\,\mathrm{m}$)", fontweight="bold", pad=8)

    plt.tight_layout(pad=1.2)
    plt.savefig(os.path.join(FIG_DIR, "fig3_gravites_noise_budget.pdf"), bbox_inches="tight")
    plt.close(fig)


def make_fig4():
    lam = 1.55e-6
    k0 = 2.0 * np.pi / lam
    res_d = DATA["resonant_m1_doublets"]
    C_el_he11 = next(x["C_elasto_abs"] for x in res_d if "HE1,1" in x["doublet"])
    C_el_eh11 = next(x["C_elasto_abs"] for x in res_d if "EH1,1" in x["doublet"])
    tr_53 = next(x for x in DATA["non_degenerate_transitions"] if x["from"] == "HE3,1(+)" and x["to"] == "HE5,1(+)")
    C_el_53 = tr_53["C_elasto_abs"]
    dbeta_53 = tr_53["dbeta"]

    L_q = 25e3
    Lc = 1.0
    sig = np.logspace(-10, -6.3, 250)

    def pleak(C_el, dbeta):
        h_mn = ((k0 * C_el) ** 2) * (2.0 * (sig**2) * Lc / (1.0 + (dbeta * Lc) ** 2))
        return 0.5 * (1.0 - np.exp(-2.0 * h_mn * L_q))

    p_he11 = pleak(C_el_he11, 0.0)
    p_eh11 = pleak(C_el_eh11, 0.0)
    p_he53 = pleak(C_el_53, dbeta_53)

    # Exact Horodecki Bell-CHSH for symmetric two-arm 25-km link:
    # |Psi> = (|EH11+, EH11-> + |HE51+, HE51->)/sqrt(2) vs (|HE11+, HE11-> + |HE51+, HE51->)/sqrt(2)
    t1 = np.maximum(1e-12, 1.0 - p_eh11)
    t2 = np.maximum(1e-12, 1.0 - p_he53)
    S_raw_eh = np.sqrt((t1**2 + t2**2) ** 2 + 4.0 * (t1**2) * (t2**2))
    V_filt_eh = 2.0 * t1 * t2 / (t1**2 + t2**2)
    S_filt_eh = 2.0 * np.sqrt(1.0 + V_filt_eh**2)

    t1_h = np.maximum(1e-12, 1.0 - p_he11)
    S_raw_he11 = np.sqrt((t1_h**2 + t2**2) ** 2 + 4.0 * (t1_h**2) * (t2**2))
    V_filt_he11 = 2.0 * t1_h * t2 / (t1_h**2 + t2**2)
    S_filt_he11 = 2.0 * np.sqrt(1.0 + V_filt_he11**2)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.25), dpi=300)

    # Panel (a): Leakage probability over 25 km
    ax1.loglog(sig, p_he11, "-", color="#C0392B", lw=1.9, label=r"Resonant $\mathrm{HE}_{11}^\pm$ ($m{=}{\pm}1$, $\Delta\beta{=}0$)")
    ax1.loglog(sig, p_eh11, "--", color="#D35400", lw=1.9, label=r"Resonant $\mathrm{EH}_{11}^\pm$ ($m{=}{\pm}1$, $184\times$ PE-suppressed)")
    ax1.loglog(sig, p_he53, "-.", color="#1E8449", lw=2.0, label=r"Protected $\mathrm{HE}_{51}^+{\to}\mathrm{HE}_{31}^+$ ($|l|{=}4$, $L_B{=}0.34\,\mathrm{mm}$)")

    # Geophysical strain markers
    for s_val, lbl, ypos in [(1e-10, "Microseisms", 1e-14), (1e-8, "Solid Earth\ntides", 2e-11), (1e-7, "Local seismic\nstrain", 2e-13)]:
        ax1.axvline(s_val, color="#7F8C8D", ls=":", lw=0.9)
        ax1.text(s_val * 1.12, ypos, lbl, fontsize=7.0, color="#34495E", va="bottom")

    ax1.annotate(
        r"$>8$ orders of magnitude" + "\ntopological suppression",
        xy=(1e-8, pleak(C_el_53, dbeta_53)[np.argmin(np.abs(sig - 1e-8))]),
        xytext=(3e-10, 4e-11),
        fontsize=7.3, color="#145A32", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EAFAF1", ec="#1E8449", lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#1E8449", lw=0.9)
    )

    ax1.set_xlabel(r"RMS Quadrupole Environmental Strain $\sigma_{\epsilon_2}$ ($L_c = 1\,\mathrm{m}$)")
    ax1.set_ylabel(r"25-km Mode-Coupling Leakage $P_{\mathrm{leak}}$")
    ax1.set_xlim(1e-10, 5e-7)
    ax1.set_ylim(1e-17, 1.0)
    ax1.grid(True, which="major", ls=":", alpha=0.45)
    ax1.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=7.2)
    ax1.set_title(r"(a) Stochastic Elasto-Gravitational Mode Leakage ($L{=}25\,\mathrm{km}$)", fontweight="bold", pad=8)

    # Panel (b): Bell-CHSH S parameter with and without PVB dual-frame filtering
    ax2.semilogx(sig, S_filt_eh, "-", color="#1E8449", lw=2.1, label=r"$\mathrm{EH}_{11}/\mathrm{HE}_{51}$ + PVB dual-frame filter")
    ax2.semilogx(sig, S_raw_eh, "--", color="#D35400", lw=1.7, label=r"$\mathrm{EH}_{11}/\mathrm{HE}_{51}$ unfiltered")
    ax2.semilogx(sig, S_filt_he11, "-.", color="#2E86C1", lw=1.6, label=r"$\mathrm{HE}_{11}/\mathrm{HE}_{51}$ + PVB dual-frame filter")
    ax2.semilogx(sig, S_raw_he11, ":", color="#C0392B", lw=1.8, label=r"$\mathrm{HE}_{11}/\mathrm{HE}_{51}$ unfiltered")

    ax2.axhline(2.0 * np.sqrt(2.0), color="#145A32", ls=":", lw=1.0, alpha=0.7)
    ax2.axhline(2.0, color="#7F8C8D", ls="--", lw=1.1, label=r"Classical Bell bound ($S = 2$)")
    ax2.text(1.2e-10, 2.845, r"Tsirelson bound $2\sqrt{2} \approx 2.828$", fontsize=7.1, color="#145A32")

    ax2.set_xlabel(r"RMS Quadrupole Environmental Strain $\sigma_{\epsilon_2}$ ($L = 25\,\mathrm{km}$/arm)")
    ax2.set_ylabel(r"Two-Arm Bell–CHSH Parameter $S^{(2)}$")
    ax2.set_xlim(1e-10, 5e-7)
    ax2.set_ylim(1.48, 2.94)
    ax2.grid(True, ls=":", alpha=0.45)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=7.1)
    ax2.set_title(r"(b) High-Dimensional OAM Entanglement Protection via PVB Dual Frame", fontweight="bold", pad=8)

    plt.tight_layout(pad=1.2)
    plt.savefig(os.path.join(FIG_DIR, "fig4_quantum_strain_chsh.pdf"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("ALL 4 PRA FIGURES GENERATED IN:", FIG_DIR)