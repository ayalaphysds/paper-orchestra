"""
03_generate_plots.py
====================
Generate publication-grade figures (PDF + 300-DPI PNG) for the "Haz de Maldacena"
project on the 4D Maldacena-Milekhin-Popov (2023) traversable wormhole.

Reads:
  results/maldacena_beam_arrays.npz
  results/maldacena_beam_results.json

Outputs (in figures/):
  1. fig1_geometry_and_potential.{pdf,png}
  2. fig2_transmission_resonances.{pdf,png}
  3. fig3_mode_amplitude_phase.{pdf,png}
  4. fig4_beam_2d_and_convergence.{pdf,png}
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes


def configure_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
        "mathtext.fontset": "cm",
        "font.size": 10.5,
        "axes.titlesize": 11.5,
        "axes.labelsize": 10.5,
        "legend.fontsize": 8.8,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "axes.linewidth": 0.9,
        "lines.linewidth": 1.6,
        "savefig.dpi": 300,
        "figure.dpi": 150,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
    })


def save_fig(fig, fig_dir, stem):
    pdf_path = os.path.join(fig_dir, f"{stem}.pdf")
    png_path = os.path.join(fig_dir, f"{stem}.png")
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"  Saved {stem}.pdf and {stem}.png")


def plot_fig1_geometry_and_potential(data, summary, fig_dir):
    r_star = data["r_star_g"]
    R = data["R_g"]
    f = data["f_g"]
    V_s0_l0 = data["V_s0_l0"]
    V_s0_l1 = data["V_s0_l1"]
    V_s1_l1 = data["V_s1_l1"]
    V_s1_l2 = data["V_s1_l2"]

    ell = summary["parameters"]["ell"]
    throat_half = 0.5 * np.pi * ell
    r_ph = summary["potential_features_l1_maxwell"]["r_star_photon_sphere"]
    V_peak = summary["potential_features_l1_maxwell"]["V_peak"]
    res_em = summary["resonances_maxwell_l1"]

    mask = np.abs(r_star) <= 75.0
    rs = r_star[mask]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.8))
    fig.subplots_adjust(wspace=0.31)

    # --- Panel (a): Global MMP Wormhole Geometry ---
    ax1.axvspan(-throat_half, throat_half, color="#f0e6c8", alpha=0.45,
                label=r"$\mathrm{AdS}_2\times S^2$ throat ($|r_*|\leq \pi\ell/2$)")
    ax1.plot(rs, R[mask], color="#1b3b6f", lw=2.0, label=r"Areal radius $R(r_*)/r_e$")
    ax1.axvline(-r_ph, color="#666666", ls=":", lw=1.1)
    ax1.axvline(r_ph, color="#666666", ls=":", lw=1.1, label=r"Photon spheres ($\pm r_{*,\mathrm{ph}}$)")
    ax1.set_xlabel(r"Tortoise coordinate $r_* / r_e$")
    ax1.set_ylabel(r"Areal radius $R(r_*) / r_e$", color="#1b3b6f")
    ax1.tick_params(axis="y", labelcolor="#1b3b6f")
    ax1.set_xlim(-75, 75)
    ax1.set_ylim(0.5, 4.8)
    ax1.set_title(r"(a) Global $C^\infty$ MMP Metric ($\ell/r_e = 20$)")

    ax1b = ax1.twinx()
    ax1b.grid(False)
    ax1b.plot(rs, f[mask], color="#b8292f", ls="--", lw=1.8, label=r"Lapse $f(r_*)$ ($f(0)>0$)")
    ax1b.set_ylabel(r"Metric lapse $f(r_*)$", color="#b8292f")
    ax1b.tick_params(axis="y", labelcolor="#b8292f")
    ax1b.set_ylim(-0.04, 0.72)

    ax1.text(-57, 4.35, "Mouth $(-)$", ha="center", fontsize=9.5, color="#333333", fontweight="bold")
    ax1.text(0, 4.35, "Throat", ha="center", fontsize=9.5, color="#7a5b10", fontweight="bold")
    ax1.text(57, 4.35, "Mouth $(+)$", ha="center", fontsize=9.5, color="#333333", fontweight="bold")
    R0_val = float(R[np.argmin(np.abs(r_star))])
    ax1.annotate(
        rf"Flare-out: $R(0)\approx {R0_val:.3f}\,r_e$, $f(0)>0$",
        xy=(0.0, R0_val),
        xytext=(-34.0, 2.15),
        fontsize=8.3,
        arrowprops=dict(arrowstyle="->", color="#1b3b6f", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.92),
    )

    h1, l1 = ax1.get_legend_handles_labels()
    h1b, l1b = ax1b.get_legend_handles_labels()
    ax1.legend(h1 + h1b, l1 + l1b, loc="lower center",
               bbox_to_anchor=(0.5, -0.34), ncol=2, frameon=True, framealpha=0.95)

    # --- Panel (b): Double-Barrier Effective Potential ---
    ax2.axvspan(-throat_half, throat_half, color="#f0e6c8", alpha=0.45)
    ax2.plot(rs, V_s1_l1[mask], color="#1b3b6f", lw=2.1, label=r"Maxwell ($s=1, l=1$): $f\,l(l+1)/R^2$")
    ax2.plot(rs, V_s0_l1[mask], color="#d95f02", ls="--", lw=1.7, label=r"Scalar ($s=0, l=1$): $+R''/R$")
    ax2.plot(rs, V_s0_l0[mask], color="#1b9e77", ls="-.", lw=1.5, label=r"Scalar ($s=0, l=0$): $R''/R$ only")
    ax2.plot(rs, V_s1_l2[mask] / 3.0, color="#7570b3", ls=":", lw=1.6, label=r"Maxwell ($s=1, l=2$) $\times\frac{1}{3}$")

    # Show all Fabry-Perot resonant levels trapped inside the l=1 Maxwell double barrier
    for r in res_em:
        w2 = r["omega_res"] ** 2
        if w2 < V_peak:
            # Find classical turning points inside the throat well
            inside = (np.abs(rs) < r_ph) & (V_s1_l1[mask] <= w2)
            if np.any(inside):
                x_tp = np.max(np.abs(rs[inside]))
                ax2.hlines(w2, -x_tp, x_tp, colors="#b8292f", linestyles="-", lw=1.05, alpha=0.88)
    ax2.plot([], [], color="#b8292f", lw=1.2, label=rf"Fabry–Pérot levels $\omega_n^2$ ($n=0\ldots {len(res_em)-1}$)")

    ax2.annotate(
        f"Double photon-sphere barrier\n$V_{{\\max}} \\approx {V_peak:.4f}$ ($\\omega_{{\\mathrm{{bar}}}}\\approx {np.sqrt(V_peak):.3f}$)",
        xy=(r_ph, V_peak),
        xytext=(-18.0, 0.145),
        fontsize=8.2,
        arrowprops=dict(arrowstyle="->", color="#1b3b6f", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.92),
    )

    ax2.set_xlabel(r"Tortoise coordinate $r_* / r_e$")
    ax2.set_ylabel(r"Effective potential $V_{\mathrm{eff}}^{(s,l)}(r_*)\; [r_e^{-2}]$")
    ax2.set_xlim(-75, 75)
    ax2.set_ylim(-0.006, 0.186)
    ax2.set_title(r"(b) Double-Barrier Effective Potential $V_{\mathrm{eff}}(r_*)$")
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, -0.34), ncol=2, frameon=True, framealpha=0.95)

    save_fig(fig, fig_dir, "fig1_geometry_and_potential")


def plot_fig2_transmission_resonances(data, summary, fig_dir):
    omegas = data["omegas_scan"]
    T_em = data["T_em_l1"]
    T_sc = data["T_sc_l1"]
    T_s0 = data["T_sc_l0"]

    omegas_gd = data["omegas_gd"]
    tau_disp_em = data["tau_disp_em"]
    tau_disp_sc = data["tau_disp_sc"]

    ell = summary["parameters"]["ell"]
    r_star_end = summary["parameters"]["r_star_end"]
    shapiro_flat = summary["group_delay_omega_0p55"]["shapiro_plus_flat_mouths"]
    w_bar = summary["potential_features_l1_maxwell"]["omega_barrier"]
    res_em = summary["resonances_maxwell_l1"]

    # Unwrapped excess throat phase on adaptive resonance-resolved frequency grid!
    phi_em_unw = np.unwrap(np.angle(T_em)) + omegas * (2.0 * r_star_end - shapiro_flat)
    phi_sc_unw = np.unwrap(np.angle(T_sc)) + omegas * (2.0 * r_star_end - shapiro_flat)
    phi_em_unw -= phi_em_unw[0]
    phi_sc_unw -= phi_sc_unw[0]

    # Excess throat group delay on uniform grid (plus peak markers at exact resonances)
    tau_throat_em = (2.0 * r_star_end - shapiro_flat) + tau_disp_em
    tau_throat_sc = (2.0 * r_star_end - shapiro_flat) + tau_disp_sc

    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10.4, 8.8), sharex=True,
                                        gridspec_kw={"height_ratios": [1.3, 1.0, 1.05], "hspace": 0.14})

    # --- Panel (a): Transmission Probability |T(omega)|^2 ---
    ax1.plot(omegas, np.abs(T_em) ** 2, color="#1b3b6f", lw=1.7, label=r"Maxwell ($s=1, l=1$)")
    ax1.plot(omegas, np.abs(T_sc) ** 2, color="#d95f02", ls="--", lw=1.35, alpha=0.9, label=r"Scalar ($s=0, l=1$)")
    ax1.plot(omegas, np.abs(T_s0) ** 2, color="#1b9e77", ls="-.", lw=1.3, alpha=0.85, label=r"Scalar ($s=0, l=0$)")
    ax1.axvline(w_bar, color="#444444", ls=":", lw=1.2, label=r"Photon-sphere barrier $\omega_{\mathrm{bar}}$")

    for r in res_em:
        w_r = r["omega_res"]
        w_a = r["omega_ads2_analytic"]
        ax1.plot(w_r, r["T_prob_peak"], "o", color="#b8292f", ms=4.5, zorder=5)
        ax1.axvline(w_a, color="#b8292f", ls=":", lw=0.75, alpha=0.5)
        y_off = 1.045 if r["n"] % 2 == 0 else 1.12
        ax1.text(w_r, y_off, f"$n={r['n']}$", ha="center", va="bottom", fontsize=7.9, color="#b8292f",
                 bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.82))
    ax1.plot([], [], "o", color="#b8292f", ms=4.5, label=r"Exact resonances ($|\mathcal{T}(\omega_n)|^2=1$)")
    ax1.plot([], [], ":", color="#b8292f", lw=0.9, label=r"Pure $\mathrm{AdS}_2$: $\omega_{n,1}=(n+2)/\ell$")

    ax1.set_ylabel(r"Transmission $|\mathcal{T}(\omega)|^2$")
    ax1.set_ylim(-0.04, 1.24)
    ax1.set_title(r"Complete Fabry–Pérot Spectrum, Unwrapped Phase, and Causal Throat Delay ($\ell/r_e = 20$)")
    ax1.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.95)

    # --- Panel (b): Unwrapped Excess Phase ---
    ax2.plot(omegas, phi_em_unw / np.pi, color="#1b3b6f", lw=1.8, label=r"Maxwell ($s=1, l=1$): $+\pi$ jump per resonance")
    ax2.plot(omegas, phi_sc_unw / np.pi, color="#d95f02", ls="--", lw=1.4, label=r"Scalar ($s=0, l=1$)")
    ax2.axvline(w_bar, color="#444444", ls=":", lw=1.2)
    ax2.set_ylabel(r"Excess phase $\Phi_{\mathrm{ex}}(\omega)/\pi$")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.95)

    # --- Panel (c): Causal Excess Throat Group Delay ---
    ax3.semilogy(omegas_gd, np.clip(tau_throat_em, 5.0, None), color="#1b3b6f", lw=1.6,
                 label=r"Maxwell ($s=1, l=1$) throat delay")
    ax3.semilogy(omegas_gd, np.clip(tau_throat_sc, 5.0, None), color="#d95f02", ls="--", lw=1.25, alpha=0.85,
                 label=r"Scalar ($s=0, l=1$) throat delay")
    # Also plot exact Wigner resonance trapping times 4/Gamma_n at resonant peaks (for visual completeness)
    w_res_arr = np.array([r["omega_res"] for r in res_em])
    tau_res_arr = np.array([4.0 / max(r["Gamma_fwhm"], 1e-12) for r in res_em])
    ax3.semilogy(w_res_arr, tau_res_arr, "o", color="#b8292f", ms=4.5, zorder=5,
                 label=r"Wigner trapping peak $4/\Gamma_n$ at $\omega_n$")
    ax3.axhline(np.pi * ell, color="#1b9e77", ls="-.", lw=1.4,
                label=rf"$\mathrm{{AdS}}_2$ throat light-crossing $\pi\ell \approx {np.pi*ell:.2f}\,r_e$")
    ax3.axvline(w_bar, color="#444444", ls=":", lw=1.2)
    ax3.set_xlabel(r"Frequency $\omega\, r_e$")
    ax3.set_ylabel(r"Throat delay $\Delta t_{\mathrm{throat}}(\omega)$")
    ax3.set_xlim(omegas[0], omegas[-1])
    ax3.set_ylim(8.0, max(np.max(tau_res_arr) * 4.5, 1e6))
    ax3.legend(loc="upper right", fontsize=8.3, frameon=True, framealpha=0.95)

    save_fig(fig, fig_dir, "fig2_transmission_resonances")


def plot_fig3_mode_amplitude_phase(data, summary, fig_dir):
    rs = data["r_star_mode"]
    Psi_res = data["Psi_res_hi"]
    J_res = data["J_res_hi"]
    Psi_ab = data["Psi_above"]
    J_ab = data["J_above"]
    x_th = data["x_th"]
    psi_num_real = data["psi_num_real"]
    psi_ads2 = data["psi_ads2"]

    ell = summary["parameters"]["ell"]
    throat_half = 0.5 * np.pi * ell
    res_em = summary["resonances_maxwell_l1"]
    hi_idx = summary["resonant_hi_index"]
    w_res_hi = res_em[hi_idx]["omega_res"]
    overlap_n2 = summary["ads2_throat_overlaps_maxwell_l1"]["2"]
    J_err_hi = summary["verification"]["resonant_hi_J_rel_err"]

    mask = np.abs(rs) <= 75.0
    r_m = rs[mask]

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.3))
    fig.subplots_adjust(wspace=0.29, hspace=0.33)
    (ax1, ax2), (ax3, ax4) = axes

    # --- Panel (a): Resonant Tunneling Mode (n=hi_idx) Amplitude & Re(Psi) ---
    ax1.axvspan(-throat_half, throat_half, color="#f0e6c8", alpha=0.45)
    ax1.plot(r_m, np.abs(Psi_res[mask]), color="#1b3b6f", lw=2.0, label=r"$|\Psi_{\mathrm{res}}(r_*)|$")
    ax1.plot(r_m, np.real(Psi_res[mask]), color="#d95f02", lw=1.2, alpha=0.85, label=r"$\mathrm{Re}\,\Psi_{\mathrm{res}}(r_*)$")
    ax1.axhline(1.0, color="#666666", ls=":", lw=1.0, label=r"Unit incident/transmitted amplitude")
    ax1.set_xlabel(r"Tortoise coordinate $r_* / r_e$")
    ax1.set_ylabel(r"Mode field $\Psi(r_*)$")
    ax1.set_xlim(-75, 75)
    ax1.set_ylim(-6.4, 8.2)
    ax1.set_title(rf"(a) Resonant Tunneling Mode ($s=1, l=1, n={hi_idx}$, $\omega={w_res_hi:.5f}$)")
    ax1.legend(loc="upper right", ncol=1, fontsize=8.3, frameon=True, framealpha=0.95)

    # --- Panel (b): Unwrapped Phase & Current Conservation ---
    phi_res = np.unwrap(np.angle(Psi_res[mask]))
    phi_ab = np.unwrap(np.angle(Psi_ab[mask]))
    phi_res -= phi_res[np.argmin(np.abs(r_m))]
    phi_ab -= phi_ab[np.argmin(np.abs(r_m))]

    ax2.axvspan(-throat_half, throat_half, color="#f0e6c8", alpha=0.45)
    ax2.plot(r_m, phi_res / np.pi, color="#1b3b6f", lw=1.9, label=rf"$\arg\Psi_{{n={hi_idx}}}/\pi$ (standing staircase)")
    ax2.plot(r_m, phi_ab / np.pi, color="#1b9e77", ls="--", lw=1.7, label=r"$\arg\Psi_{\omega=0.55}/\pi$ (traveling wave)")
    ax2.set_xlabel(r"Tortoise coordinate $r_* / r_e$")
    ax2.set_ylabel(r"Unwrapped phase $\arg\Psi(r_*)/\pi$", color="#1b3b6f")
    ax2.tick_params(axis="y", labelcolor="#1b3b6f")
    ax2.set_xlim(-75, 75)
    ax2.set_title(r"(b) Unwrapped Phase & Wronskian Current Conservation")

    ax2b = ax2.twinx()
    ax2b.grid(False)
    ax2b.plot(r_m, J_res[mask] / w_res_hi, color="#b8292f", ls="-.", lw=1.5,
              label=rf"$J_{{\mathrm{{res}}}}/\omega$ (rel. err $= {J_err_hi:.1e}$)")
    ax2b.plot(r_m, J_ab[mask] / 0.55, color="#7570b3", ls=":", lw=1.6,
              label=r"$J_{\omega=0.55}/\omega$ (constant)")
    ax2b.set_ylabel(r"Normalized current $J(r_*)/\omega$", color="#b8292f")
    ax2b.tick_params(axis="y", labelcolor="#b8292f")
    ax2b.set_ylim(0.85, 1.15)

    h2, lab2 = ax2.get_legend_handles_labels()
    h2b, lab2b = ax2b.get_legend_handles_labels()
    ax2.legend(h2 + h2b, lab2 + lab2b, loc="upper left", fontsize=7.9, frameon=True, framealpha=0.95)

    # --- Panel (c): Above-Barrier Propagating Mode (omega = 0.55) ---
    ax3.axvspan(-throat_half, throat_half, color="#f0e6c8", alpha=0.45)
    ax3.plot(r_m, np.abs(Psi_ab[mask]), color="#1b3b6f", lw=2.0, label=r"$|\Psi(r_*)|$")
    ax3.plot(r_m, np.real(Psi_ab[mask]), color="#1b9e77", lw=1.2, alpha=0.9, label=r"$\mathrm{Re}\,\Psi(r_*)$")
    ax3.plot(r_m, np.imag(Psi_ab[mask]), color="#d95f02", ls="--", lw=1.1, alpha=0.75, label=r"$\mathrm{Im}\,\Psi(r_*)$")
    ax3.set_xlabel(r"Tortoise coordinate $r_* / r_e$")
    ax3.set_ylabel(r"Mode field $\Psi(r_*)$")
    ax3.set_xlim(-75, 75)
    ax3.set_ylim(-1.35, 1.48)
    ax3.set_title(r"(c) Above-Barrier Propagating Mode ($s=1, l=1, \omega=0.55$)")
    ax3.legend(loc="upper right", ncol=3, fontsize=8.3, frameon=True, framealpha=0.95)

    # --- Panel (d): Throat Comparison vs Exact Analytic AdS2 x S2 Gegenbauer Mode (n=2) ---
    ax4.plot(x_th, psi_num_real, color="#1b3b6f", lw=2.4, label=r"Global numerical MMP mode ($n=2$)")
    ax4.plot(x_th, psi_ads2, color="#b8292f", ls="--", lw=1.9,
             label=r"Exact $\mathrm{AdS}_2\times S^2$: $\cos^2(r_*/\ell)\,C_2^{(2)}(\sin(r_*/\ell))$")
    ax4.fill_between(x_th, psi_num_real, psi_ads2, color="#b8292f", alpha=0.14,
                     label=r"Backreaction shift $\mathcal{O}(\alpha)$")
    ax4.set_xlabel(r"Throat tortoise coordinate $r_* / r_e$")
    ax4.set_ylabel(r"Normalized real throat profile")
    ax4.set_xlim(-20, 20)
    ax4.set_ylim(-1.18, 1.52)
    ax4.set_title(rf"(d) Analytic $\mathrm{{AdS}}_2$ Throat Match ($n=2$, Overlap $= {overlap_n2:.5f}$)")
    ax4.legend(loc="upper right", fontsize=8.0, frameon=True, framealpha=0.95)

    save_fig(fig, fig_dir, "fig3_mode_amplitude_phase")


def plot_fig4_beam_2d_and_convergence(data, summary, fig_dir):
    r_2d = data["r_star_2d"]
    R_2d = data["R_2d"]
    thetas = data["thetas"]
    Phi_m0 = data["Phi_m0"]
    Phi_m1 = data["Phi_m1"]

    ell = summary["parameters"]["ell"]
    throat_half = 0.5 * np.pi * ell
    w_beam = summary["beam_2d_filtering_omega_0p70"]["omega_beam"]
    T_s0 = summary["beam_2d_filtering_omega_0p70"]["scalar_T2_by_l"]
    T_s1 = summary["beam_2d_filtering_omega_0p70"]["maxwell_T2_by_l"]

    mesh_conv = summary["verification"]["mesh_convergence_omega_0p55"]
    tol_conv = summary["verification"]["tolerance_convergence_res_hi"]

    R_grid, Th_grid = np.meshgrid(r_2d, thetas * 180.0 / np.pi, indexing="ij")

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.8))
    fig.subplots_adjust(wspace=0.28, hspace=0.35)
    (ax1, ax2), (ax3, ax4) = axes

    # --- Panel (a): 2D Flux Amplitude R(r_*)|Phi_{m=0}| across Mouth(-) -> Throat -> Mouth(+) ---
    amp_m0 = R_2d[:, None] * np.abs(Phi_m0)
    amp_m0_norm = amp_m0 / np.max(amp_m0)
    im1 = ax1.pcolormesh(R_grid, Th_grid, amp_m0_norm, shading="auto", cmap="inferno", vmin=0.0, vmax=1.0, rasterized=True)
    ax1.axvline(-throat_half, color="white", ls="--", lw=1.0, alpha=0.85)
    ax1.axvline(throat_half, color="white", ls="--", lw=1.0, alpha=0.85)
    ax1.axvline(0.0, color="cyan", ls=":", lw=0.9, alpha=0.85)
    cb1 = fig.colorbar(im1, ax=ax1, pad=0.02)
    cb1.set_label(r"Normalized $R(r_*)|\Phi_{m=0}|$")
    ax1.set_xlabel(r"Tortoise coordinate $r_* / r_e$")
    ax1.set_ylabel(r"Polar angle $\theta$ [deg]")
    ax1.set_title(rf"(a) Haz de Maldacena ($m=0$, $\omega={w_beam}$): Flux Amplitude")
    ax1.text(-60, 162, "Mouth $(-)$", color="white", fontsize=8.8, ha="center", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.18", fc="black", ec="none", alpha=0.45))
    ax1.text(0, 162, "Throat", color="#ffe999", fontsize=8.8, ha="center", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.18", fc="black", ec="none", alpha=0.45))
    ax1.text(60, 162, "Mouth $(+)$", color="white", fontsize=8.8, ha="center", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.18", fc="black", ec="none", alpha=0.45))

    # --- Panel (b): 2D Spatial Phase of Maldacena Beam (m=0) ---
    phase_m0 = np.angle(Phi_m0)
    im2 = ax2.pcolormesh(R_grid, Th_grid, phase_m0, shading="auto", cmap="twilight", vmin=-np.pi, vmax=np.pi, rasterized=True)
    ax2.axvline(-throat_half, color="black", ls="--", lw=1.0, alpha=0.8)
    ax2.axvline(throat_half, color="black", ls="--", lw=1.0, alpha=0.8)
    ax2.axvline(0.0, color="white", ls=":", lw=0.9, alpha=0.85)
    cb2 = fig.colorbar(im2, ax=ax2, pad=0.02, ticks=[-np.pi, -np.pi/2, 0, np.pi/2, np.pi])
    cb2.ax.set_yticklabels([r"$-\pi$", r"$-\pi/2$", r"$0$", r"$+\pi/2$", r"$+\pi$"])
    cb2.set_label(r"Phase $\arg\Phi_{m=0}$ [rad]")
    ax2.set_xlabel(r"Tortoise coordinate $r_* / r_e$")
    ax2.set_ylabel(r"Polar angle $\theta$ [deg]")
    ax2.set_title(rf"(b) Haz de Maldacena ($m=0$, $\omega={w_beam}$): Spatial Phase")

    # --- Panel (c): 2D OAM Vortex Beam (m=1) Flux Amplitude + High-Contrast Aperture Inset ---
    amp_m1 = R_2d[:, None] * np.abs(Phi_m1)
    amp_m1_norm = amp_m1 / np.max(amp_m1)
    im3 = ax3.pcolormesh(R_grid, Th_grid, amp_m1_norm, shading="auto", cmap="magma", vmin=0.0, vmax=1.0, rasterized=True)
    ax3.axvline(-throat_half, color="white", ls="--", lw=1.0, alpha=0.85)
    ax3.axvline(throat_half, color="white", ls="--", lw=1.0, alpha=0.85)
    ax3.axvline(0.0, color="cyan", ls=":", lw=0.9, alpha=0.85)
    cb3 = fig.colorbar(im3, ax=ax3, pad=0.02)
    cb3.set_label(r"Normalized $R(r_*)|\Phi_{m=1}|$")
    ax3.set_xlabel(r"Tortoise coordinate $r_* / r_e$")
    ax3.set_ylabel(r"Polar angle $\theta$ [deg]")
    ax3.set_title(rf"(c) OAM Vortex Mode ($m=1$, $\omega={w_beam}$): Preserved Dark Core")

    # High-contrast dark-theme inset on top-right so every tick, spine & title pops crisply!
    ax_ins_c = inset_axes(ax3, width="40%", height="37%", loc="upper right", borderpad=1.6)
    ls = np.arange(0, 7)
    vals_s0 = [T_s0[str(k)] for k in ls]
    ls_s1 = np.arange(1, 7)
    vals_s1 = [T_s1[str(k)] for k in ls_s1]
    ax_ins_c.plot(ls, vals_s0, "o-", color="#48e5c2", ms=3.8, lw=1.4, label=r"$s=0$")
    ax_ins_c.plot(ls_s1, vals_s1, "s--", color="#ffd166", ms=3.6, lw=1.4, label=r"$s=1$")
    ax_ins_c.set_facecolor((0.08, 0.06, 0.14, 0.88))
    for spine in ax_ins_c.spines.values():
        spine.set_edgecolor("white")
        spine.set_linewidth(0.8)
    ax_ins_c.grid(True, color="white", alpha=0.22, ls="--")
    ax_ins_c.set_title(r"Aperture $|\mathcal{T}_l|^2$", fontsize=8.0, color="white", pad=3)
    ax_ins_c.set_xlabel(r"$l$", fontsize=7.8, color="white", labelpad=1)
    ax_ins_c.set_xticks(ls)
    ax_ins_c.tick_params(labelsize=7.2, colors="white")
    ax_ins_c.set_ylim(-0.08, 1.14)
    leg_c = ax_ins_c.legend(fontsize=7.0, loc="lower left", frameon=False, labelcolor="white")

    # --- Panel (d): ODE Residual Mesh Convergence + Tolerance Convergence Inset ---
    hs = np.array([m["h"] for m in mesh_conv])
    res4 = np.array([m["rel_l2_4th"] for m in mesh_conv])
    res6 = np.array([m["rel_l2_6th"] for m in mesh_conv])

    ax4.loglog(hs, res4, "o-", color="#1b3b6f", lw=2.0, ms=5.5, label=r"4th-order FD rel. $L^2$ residual")
    ax4.loglog(hs, res6, "s-", color="#b8292f", lw=2.0, ms=5.5, label=r"6th-order FD rel. $L^2$ residual")

    # Parallel offset guide slopes so exact O(h^4) and O(h^6) alignment is visually unmistakable!
    ref4 = 2.6 * res4[1] * (hs / hs[1]) ** 4
    ref6 = 0.35 * res6[1] * (hs / hs[1]) ** 6
    ax4.loglog(hs, ref4, "--", color="#1b3b6f", lw=1.2, alpha=0.7, label=r"Guide slope $\mathcal{O}(h^4)$")
    ax4.loglog(hs[:4], ref6[:4], ":", color="#b8292f", lw=1.4, alpha=0.85, label=r"Guide slope $\mathcal{O}(h^6)$")

    ax4.set_xlabel(r"Uniform tortoise mesh spacing $h = \Delta r_* / r_e$")
    ax4.set_ylabel(r"Relative $L^2$ ODE residual")
    ax4.set_title(r"(d) ODE Residual & Solver Convergence Verification")
    ax4.invert_xaxis()
    ax4.set_ylim(4e-11, 3e-2)
    ax4.legend(loc="lower left", fontsize=7.8, frameon=True, framealpha=0.95)

    ax_ins_d = inset_axes(ax4, width="41%", height="37%", loc="upper right", borderpad=1.6)
    tols = np.array([t["rtol"] for t in tol_conv])
    errs = np.array([t["T_amp_err"] for t in tol_conv])
    ax_ins_d.loglog(tols, errs, "D-", color="#1b9e77", ms=4.2, lw=1.5)
    ax_ins_d.set_facecolor((1.0, 1.0, 1.0, 0.96))
    ax_ins_d.set_title(r"$|\mathcal{T}-\mathcal{T}_{\mathrm{ref}}|$ vs $\mathrm{rtol}$", fontsize=7.8, pad=3)
    ax_ins_d.tick_params(labelsize=7.0)
    ax_ins_d.invert_xaxis()

    save_fig(fig, fig_dir, "fig4_beam_2d_and_convergence")


def main():
    configure_style()
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    res_dir = os.path.join(base_dir, "results")
    fig_dir = os.path.join(base_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    data = np.load(os.path.join(res_dir, "maldacena_beam_arrays.npz"))
    with open(os.path.join(res_dir, "maldacena_beam_results.json"), "r", encoding="utf-8") as fh:
        summary = json.load(fh)

    print("Generating figures in:", fig_dir)
    plot_fig1_geometry_and_potential(data, summary, fig_dir)
    plot_fig2_transmission_resonances(data, summary, fig_dir)
    plot_fig3_mode_amplitude_phase(data, summary, fig_dir)
    plot_fig4_beam_2d_and_convergence(data, summary, fig_dir)
    print("All 4 publication-grade figures generated successfully!")


if __name__ == "__main__":
    main()
