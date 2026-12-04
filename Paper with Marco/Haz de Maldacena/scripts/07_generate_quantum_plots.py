"""
07_generate_quantum_plots.py
============================
Generate three publication-grade multi-panel figures (PDF + 300-DPI PNG) for
the quantum entanglement, purity, and negativity study on the 4D MMP wormhole:

  - fig8_quantum_dv_bell_slepian.{pdf,png}      (Protocol 1: DV Bell, Procrustean & CHSH)
  - fig9_quantum_cv_tmsv_esd.{pdf,png}          (Protocol 2: CV TMSV Purity, E_N & ESD Phase Map)
  - fig10_quantum_fp_and_offaxis_oam.{pdf,png}  (Protocols 3 & 4: FP Decoherence & Off-Axis OAM)
"""

import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def configure_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
        "mathtext.fontset": "cm",
        "font.size": 10.2,
        "axes.titlesize": 10.9,
        "axes.labelsize": 10.2,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "axes.linewidth": 0.9,
        "lines.linewidth": 1.65,
        "savefig.dpi": 300,
        "figure.dpi": 150,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
    })


def save_fig(fig, fig_dir, stem):
    fig.savefig(os.path.join(fig_dir, f"{stem}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(fig_dir, f"{stem}.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"  Saved {stem}.pdf and {stem}.png")


def plot_fig8_dv_bell(data, summary, fig_dir):
    th = data["theta_grid"]
    P1_sl, N1_sl = data["P1_m1_sl"], data["N1_m1_sl"]
    P2_sl, N2_sl = data["P2_m1_sl"], data["N2_m1_sl"]
    P1_lg, N1_lg = data["P1_m1_lg"], data["N1_m1_lg"]
    N2_lg = data["N2_m1_lg"]
    Na0, Na1 = data["Nasym_post_m0"], data["Nasym_post_m1"]

    pd_g = data["pd_grid"]
    Nw_sl30, CHSH_sl30 = data["Nw_sl30"], data["CHSH_sl30"]
    Nw_lg30, CHSH_lg30 = data["Nw_lg30"], data["CHSH_lg30"]
    Nw_sl45, CHSH_sl45 = data["Nw_sl45"], data["CHSH_sl45"]

    p1 = summary["protocol1_dv_bell"]

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6))
    fig.subplots_adjust(wspace=0.30, hspace=0.36)
    (ax1, ax2), (ax3, ax4) = axes

    # --- Panel (a): Unconditional DV Bell Negativity (1-sided & 2-sided) ---
    ax1.plot(th, N1_sl, "-", color="#1b3b6f", lw=2.1, label=r"Slepian ($m=1$, 1-sided): $\mathcal{N}=\eta_0/2$")
    ax1.plot(th, N1_lg, "--", color="#b8292f", lw=1.7, label=r"Naive $\mathrm{LG}_{01}$ (1-sided)")
    ax1.plot(th, N2_sl, "-.", color="#1b9e77", lw=1.8, label=r"Slepian ($m=1$, 2-sided): $\mathcal{N}=\eta_0^2/2$")
    ax1.plot(th, N2_lg, ":", color="#d95f02", lw=1.7, label=r"Naive $\mathrm{LG}_{01}$ (2-sided)")
    ax1.axvline(30.0, color="#666666", ls=":", lw=1.0)
    ax1.annotate(
        rf"At $30^\circ$: $27.4\times$ (1-sided)" "\n" rf"$750\times$ (2-sided)!",
        xy=(30.0, p1["theta30_m1_1sided_N_slepian"]),
        xytext=(10.5, 0.305),
        fontsize=8.0,
        arrowprops=dict(arrowstyle="->", color="#1b3b6f", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.95),
    )
    ax1.set_xlabel(r"Pupil half-angle $\theta_0$ [deg]")
    ax1.set_ylabel(r"Unconditional Negativity $\mathcal{N}$")
    ax1.set_xlim(5, 60)
    ax1.set_ylim(-0.02, 0.52)
    ax1.set_title(r"(a) DV Bell Negativity: Slepian vs. Naive $\mathrm{LG}_{01}$")
    ax1.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.95)

    # --- Panel (b): Unconditional DV Bell Purity P = Tr(rho^2) ---
    ax2.plot(th, P1_sl, "-", color="#1b3b6f", lw=2.1, label=r"Slepian ($m=1$, 1-sided)")
    ax2.plot(th, P1_lg, "--", color="#b8292f", lw=1.7, label=r"Naive $\mathrm{LG}_{01}$ (1-sided)")
    ax2.plot(th, P2_sl, "-.", color="#1b9e77", lw=1.8, label=r"Slepian ($m=1$, 2-sided)")
    ax2.axhline(1.0 / 3.0, color="#777777", ls=":", lw=1.0, label=r"1-sided loss dip $\mathcal{P}_{\min}=1/3$ ($\eta=1/3$)")
    ax2.set_xlabel(r"Pupil half-angle $\theta_0$ [deg]")
    ax2.set_ylabel(r"State Purity $\mathcal{P} = \mathrm{Tr}(\rho^2)$")
    ax2.set_xlim(5, 60)
    ax2.set_ylim(0.18, 1.05)
    ax2.set_title(r"(b) Unconditional State Purity across Wormhole")
    ax2.legend(loc="upper center", fontsize=7.7, frameon=True, framealpha=0.95)

    # --- Panel (c): Asymmetric Radial Slepian Modes (v0, v1) Procrustean Filter ---
    ax3.plot(th, Na0, "-", color="#1b3b6f", lw=2.1, label=r"$m=0$ radial $(v_0, v_1)$: $\mathcal{N}_{\mathrm{post}}$")
    ax3.plot(th, Na1, "--", color="#d95f02", lw=1.9, label=r"$m=1$ Maxwell $(v_0, v_1)$: $\mathcal{N}_{\mathrm{post}}$")
    ax3.axhline(0.5, color="#444444", ls=":", lw=1.1, label=r"Ideal Bell state ($\mathcal{N}=0.5$)")
    ax3.axvline(30.0, color="#666666", ls=":", lw=1.0)
    ax3.annotate(
        rf"At $30^\circ$: $\mathcal{{N}}_{{\mathrm{{post}}}} = {p1['theta30_m1_asym_N_post']:.3f}$" "\n" r"(pure gravitational filtering)",
        xy=(30.0, p1["theta30_m1_asym_N_post"]),
        xytext=(33.0, 0.23),
        fontsize=8.0,
        arrowprops=dict(arrowstyle="->", color="#d95f02", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.95),
    )
    ax3.set_xlabel(r"Pupil half-angle $\theta_0$ [deg]")
    ax3.set_ylabel(r"Post-selected Negativity $\mathcal{N}_{\mathrm{post}}$")
    ax3.set_xlim(5, 60)
    ax3.set_ylim(0.05, 0.54)
    ax3.set_title(r"(c) Asymmetric Mode Filtering: $\mathcal{N}_{\mathrm{post}} = \sqrt{\eta_0\eta_1}/(\eta_0+\eta_1)$")
    ax3.legend(loc="lower right", fontsize=7.9, frameon=True, framealpha=0.95)

    # --- Panel (d): Realistic Werner Noise (p_d) -> ESD vs CHSH Bell Violation ---
    ax4.semilogx(pd_g, Nw_sl30, "-", color="#1b3b6f", lw=2.1, label=r"Slepian ($30^\circ$): $\mathcal{N}_{\mathrm{W}}$")
    ax4.semilogx(pd_g, Nw_sl45, "-.", color="#1b9e77", lw=1.7, label=r"Slepian ($45^\circ$): $\mathcal{N}_{\mathrm{W}}$")
    ax4.semilogx(pd_g, Nw_lg30, "--", color="#b8292f", lw=1.8, label=r"Naive $\mathrm{LG}_{01}$ ($30^\circ$): $\mathcal{N}_{\mathrm{W}}$")
    ax4.axvline(0.05, color="#555555", ls=":", lw=1.1)
    ax4.set_xlabel(r"Detector background / dark-count probability $p_d$")
    ax4.set_ylabel(r"Werner Post-Selected Negativity $\mathcal{N}_{\mathrm{W}}$", color="#1b3b6f")
    ax4.tick_params(axis="y", labelcolor="#1b3b6f")
    ax4.set_xlim(1e-4, 0.5)
    ax4.set_ylim(-0.02, 0.54)
    ax4.set_title(r"(d) Background Noise: CHSH Violation vs. Sudden Death")

    ax4b = ax4.twinx()
    ax4b.grid(False)
    ax4b.semilogx(pd_g, CHSH_sl30, ":", color="#1b3b6f", lw=1.5, label=r"$S_{\mathrm{CHSH}}$ (Slepian $30^\circ$)")
    ax4b.semilogx(pd_g, CHSH_lg30, ":", color="#b8292f", lw=1.5, label=r"$S_{\mathrm{CHSH}}$ ($\mathrm{LG}_{01}$ $30^\circ$)")
    ax4b.axhline(2.0, color="#444444", ls="--", lw=1.0, label=r"Bell bound $S_{\mathrm{CHSH}} = 2$")
    ax4b.set_ylabel(r"CHSH Bell parameter $S_{\mathrm{CHSH}}$", color="#444444")
    ax4b.set_ylim(-0.1, 3.0)

    ax4.annotate(
        r"$p_d=0.05$: Slepian $S=2.50>2$" "\n" r"vs. $\mathrm{LG}_{01}$ $\mathcal{N}=0$ (ESD!)",
        xy=(0.05, p1["werner_pd_0p05_theta30_m1"]["slepian_negativity"]),
        xytext=(2.5e-4, 0.08),
        fontsize=7.6,
        arrowprops=dict(arrowstyle="->", color="#1b3b6f", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#cccccc", alpha=0.95),
    )

    h4, l4 = ax4.get_legend_handles_labels()
    h4b, l4b = ax4b.get_legend_handles_labels()
    ax4.legend(h4 + h4b, l4 + l4b, loc="lower left", bbox_to_anchor=(0.01, 0.25),
               fontsize=6.9, frameon=True, framealpha=0.93)

    save_fig(fig, fig_dir, "fig8_quantum_dv_bell_slepian")


def plot_fig9_cv_tmsv(data, summary, fig_dir):
    nE = data["nE_grid"]
    P_sl30_m0, EN_sl30_m0 = data["Pcv_sl30_m0"], data["EN_sl30_m0"]
    P_g30_m0, EN_g30_m0 = data["Pcv_g30_m0"], data["EN_g30_m0"]
    P_sl30_m1, EN_sl30_m1 = data["Pcv_sl30_m1"], data["EN_sl30_m1"]
    P_lg30_m1, EN_lg30_m1 = data["Pcv_lg30_m1"], data["EN_lg30_m1"]
    P_sl45_m1, EN_sl45_m1 = data["Pcv_sl45_m1"], data["EN_sl45_m1"]
    P_lg45_m1, EN_lg45_m1 = data["Pcv_lg45_m1"], data["EN_lg45_m1"]
    P2_sl45, EN2_sl45 = data["Pcv2_sl45"], data["EN2_sl45"]

    th = data["theta_grid"]
    nE_2d = data["nE_2d"]
    EN_ph_sl = data["EN_phase_sl"]
    eta0_m1 = data["eta0_m1"]
    etalg_m1 = data["etalg_m1"]

    r_g = data["r_grid"]
    EN_r_sl30, EN_r_lg30 = data["EN_r_sl30"], data["EN_r_lg30"]
    EN_r_sl45, EN_r_g30 = data["EN_r_sl45"], data["EN_r_g30"]

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6))
    fig.subplots_adjust(wspace=0.29, hspace=0.36)
    (ax1, ax2), (ax3, ax4) = axes

    # --- Panel (a): CV Log-Negativity E_N vs Thermal Noise n_E ---
    ax1.plot(nE, EN_sl45_m1, "-", color="#1b9e77", lw=2.0, label=r"Slepian ($m=1, 45^\circ$, 1-sided)")
    ax1.plot(nE, EN_sl30_m0, "-.", color="#1b3b6f", lw=1.9, label=r"Slepian ($m=0, 30^\circ$, 1-sided)")
    ax1.plot(nE, EN_sl30_m1, "-", color="#0077b6", lw=1.9, label=r"Slepian ($m=1, 30^\circ$, 1-sided)")
    ax1.plot(nE, EN2_sl45, ":", color="#7570b3", lw=1.7, label=r"Slepian ($m=1, 45^\circ$, 2-sided)")
    ax1.plot(nE, EN_g30_m0, "--", color="#d95f02", lw=1.6, label=r"Naive Gauss ($m=0, 30^\circ$)")
    ax1.plot(nE, EN_lg30_m1, "--", color="#b8292f", lw=1.8, label=r"Naive $\mathrm{LG}_{01}$ ($m=1, 30^\circ$)")
    ax1.axvline(0.25, color="#555555", ls=":", lw=1.0)
    ax1.text(0.27, 1.05, r"At $\bar{n}_E=0.25$:" "\n" r"Gauss & $\mathrm{LG}_{01}$ dead!" "\n" r"Slepian alive!",
             fontsize=7.8, bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#cccccc", alpha=0.94))
    ax1.set_xlabel(r"Thermal background occupation $\bar{n}_E$ [photons/mode]")
    ax1.set_ylabel(r"Logarithmic Negativity $E_{\mathcal{N}}$ [ebits]")
    ax1.set_xlim(0.0, 1.2)
    ax1.set_ylim(-0.04, 1.75)
    ax1.set_title(r"(a) CV Gaussian TMSV ($r=1.0$, $8.7\,\mathrm{dB}$): Thermal ESD")
    ax1.legend(loc="upper right", fontsize=7.4, frameon=True, framealpha=0.95)

    # --- Panel (b): CV Gaussian Purity P_CV vs Thermal Noise n_E ---
    ax2.plot(nE, P_sl45_m1, "-", color="#1b9e77", lw=2.0, label=r"Slepian ($m=1, 45^\circ$, 1-sided)")
    ax2.plot(nE, P_sl30_m1, "-", color="#1b3b6f", lw=1.9, label=r"Slepian ($m=1, 30^\circ$, 1-sided)")
    ax2.plot(nE, P2_sl45, "-.", color="#7570b3", lw=1.7, label=r"Slepian ($m=1, 45^\circ$, 2-sided)")
    ax2.plot(nE, P_lg45_m1, "--", color="#d95f02", lw=1.6, label=r"Naive $\mathrm{LG}_{01}$ ($45^\circ$)")
    ax2.plot(nE, P_lg30_m1, "--", color="#b8292f", lw=1.8, label=r"Naive $\mathrm{LG}_{01}$ ($30^\circ$)")
    ax2.set_xlabel(r"Thermal background occupation $\bar{n}_E$ [photons/mode]")
    ax2.set_ylabel(r"Gaussian State Purity $\mathcal{P}_{\mathrm{CV}} = (\det\boldsymbol{\sigma})^{-1/2}$")
    ax2.set_xlim(0.0, 1.2)
    ax2.set_ylim(0.0, 0.72)
    ax2.set_title(r"(b) TMSV State Purity under Thermal Wormhole Loss")
    ax2.legend(loc="upper right", fontsize=7.8, frameon=True, framealpha=0.95)

    # --- Panel (c): 2D ESD Phase Diagram E_N(theta_0, n_E) ---
    TH_g, NE_g = np.meshgrid(th, nE_2d, indexing="ij")
    im3 = ax3.pcolormesh(TH_g, NE_g, EN_ph_sl, shading="gouraud", cmap="viridis", vmin=0.0, vmax=2.2, rasterized=True)
    cb3 = fig.colorbar(im3, ax=ax3, pad=0.02)
    cb3.set_label(r"Slepian $E_{\mathcal{N}}$ [ebits]")
    # Exact entanglement-breaking boundaries n_E^max = eta / (1 - eta)
    nE_eb_sl = np.clip(eta0_m1 / np.maximum(1.0 - eta0_m1, 1e-6), 0.0, 1.55)
    nE_eb_lg = np.clip(etalg_m1 / np.maximum(1.0 - etalg_m1, 1e-6), 0.0, 1.55)
    ax3.plot(th, nE_eb_sl, "-", color="white", lw=2.0, label=r"Slepian ESD boundary $\eta_0/(1-\eta_0)$")
    ax3.plot(th, nE_eb_lg, "--", color="#ff6b6b", lw=1.9, label=r"Naive $\mathrm{LG}_{01}$ ESD boundary")
    ax3.text(33.0, 0.52, "Slepian Entanglement\nRescue Zone", color="white", fontsize=8.3,
             ha="center", fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", fc="black", ec="white", lw=0.7, alpha=0.55))
    ax3.set_xlabel(r"Pupil half-angle $\theta_0$ [deg]")
    ax3.set_ylabel(r"Thermal noise $\bar{n}_E$ [photons/mode]")
    ax3.set_xlim(5, 60)
    ax3.set_ylim(0.0, 1.45)
    ax3.set_title(r"(c) 2D Entanglement Sudden Death Phase Map ($m=1$)")
    ax3.legend(loc="upper left", fontsize=7.5, frameon=True, framealpha=0.92)

    # --- Panel (d): Squeezing Scaling E_N(r) at n_E = 0.20 ---
    ax4.plot(r_g, EN_r_sl45, "-", color="#1b9e77", lw=2.1, label=r"Slepian ($m=1, 45^\circ$, $\eta=0.744$)")
    ax4.plot(r_g, EN_r_sl30, "-", color="#1b3b6f", lw=2.0, label=r"Slepian ($m=1, 30^\circ$, $\eta=0.386$)")
    ax4.plot(r_g, EN_r_g30, "--", color="#d95f02", lw=1.8, label=r"Naive Gauss ($30^\circ$, $\eta=0.185 \approx \eta_{\mathrm{EB}}$)")
    ax4.plot(r_g, EN_r_lg30, ":", color="#b8292f", lw=2.2, label=r"Naive $\mathrm{LG}_{01}$ ($30^\circ$, $\eta=0.014$: dead)")
    ax4.annotate(
        r"Entanglement-breaking:" "\n" r"$\eta_{\mathrm{EB}}(\bar{n}_E\!=\!0.20) = 0.167$" "\n" r"($\mathrm{LG}_{01}$ dead $\forall\, r$!)",
        xy=(1.45, 0.0),
        xytext=(1.02, 0.22),
        fontsize=7.7,
        arrowprops=dict(arrowstyle="->", color="#b8292f", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#cccccc", alpha=0.95),
    )
    ax4.set_xlabel(r"Input two-mode squeezing parameter $r$")
    ax4.set_ylabel(r"Logarithmic Negativity $E_{\mathcal{N}}(r)$ [ebits]")
    ax4.set_xlim(0.0, 2.0)
    ax4.set_ylim(-0.06, 1.85)
    ax4.set_title(r"(d) Squeezing Scaling at Thermal Noise $\bar{n}_E = 0.20$")
    ax4.legend(loc="upper left", fontsize=7.6, frameon=True, framealpha=0.95)

    save_fig(fig, fig_dir, "fig9_quantum_cv_tmsv_esd")


def plot_fig10_fp_and_offaxis(data, summary, fig_dir):
    bw = data["bw_ratios"]
    eta5, P5, N5 = data["eta_fp_n5"], data["P_fp_n5"], data["N_fp_n5"]
    eta6, P6, N6 = data["eta_fp_n6"], data["P_fp_n6"], data["N_fp_n6"]

    det = data["det_ratios"]
    C_det, P_dp, N_dp = data["coh_C_det"], data["P_disp_post"], data["N_disp_post"]

    b_cr = data["b_oam_grid"] / 4.0
    ov1, Ni1, Nu1, Ns1 = data["overlap_m1"], data["N_intr_m1"], data["N_uncond_m1"], data["N_2d_sort_m1"]
    ov2, Ni2, Nu2, Ns2 = data["overlap_m2"], data["N_intr_m2"], data["N_uncond_m2"], data["N_2d_sort_m2"]

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6))
    fig.subplots_adjust(wspace=0.29, hspace=0.36)
    (ax1, ax2), (ax3, ax4) = axes

    # --- Panel (a): Fabry-Perot Spectral Filtering (n=5, n=6 -> 1550 nm Chip!) ---
    ax1.semilogx(bw, eta5, "-", color="#1b3b6f", lw=2.0, label=r"Transmission $\bar{\eta}_{\mathrm{FP}}$ ($n=5$, $57.9\,\mathrm{pm}$)")
    ax1.semilogx(bw, P5, "--", color="#1b9e77", lw=1.8, label=r"State Purity $\mathcal{P}$ ($n=5$)")
    ax1.semilogx(bw, N5, "-.", color="#b8292f", lw=2.0, label=r"Negativity $\mathcal{N}$ ($n=5$)")
    ax1.semilogx(bw, N6, ":", color="#d95f02", lw=1.8, label=r"Negativity $\mathcal{N}$ ($n=6$, $211.7\,\mathrm{pm}$)")
    ax1.axvline(1.0, color="#666666", ls=":", lw=1.0)
    ax1.set_xlabel(r"Photon spectral bandwidth ratio $\sigma_\omega / \Gamma_n$")
    ax1.set_ylabel(r"Transmission $\bar{\eta}_{\mathrm{FP}}$, Purity $\mathcal{P}$, Negativity $\mathcal{N}$")
    ax1.set_xlim(0.05, 5.0)
    ax1.set_ylim(-0.03, 1.06)
    ax1.set_title(r"(a) Resonant Fabry–Pérot Photon Filtering ($1550\,\mathrm{nm}$ Analog)")
    ax1.legend(loc="lower left", fontsize=7.6, frameon=True, framealpha=0.95)

    # --- Panel (b): Dispersive Decoherence under Resonance Detuning ---
    ax2.plot(det, C_det, "-", color="#1b3b6f", lw=2.1, label=r"Interferometric coherence $|\mathcal{C}(\delta\omega)|$")
    ax2.plot(det, P_dp, "--", color="#1b9e77", lw=1.9, label=r"Post-selected Purity $\mathcal{P}_{\mathrm{post}} = (1+|\mathcal{C}|^2)/2$")
    ax2.plot(det, N_dp, "-.", color="#b8292f", lw=2.0, label=r"Post-selected Negativity $\mathcal{N}_{\mathrm{post}} = |\mathcal{C}|/2$")
    ax2.axhline(0.5, color="#777777", ls=":", lw=1.0, label=r"Decohered purity floor $\mathcal{P}=0.5$")
    ax2.set_xlabel(r"Relative resonance detuning $\delta\omega / \Gamma_5$")
    ax2.set_ylabel(r"Coherence, Post-selected Purity & Negativity")
    ax2.set_xlim(0.0, 4.0)
    ax2.set_ylim(0.0, 1.06)
    ax2.set_title(r"(b) Dispersive Wigner-Delay Decoherence ($\sigma_\omega = 0.8\,\Gamma_5$)")
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.95)

    # --- Panel (c): Off-Axis Vector Maxwell OAM Non-Orthogonal Shearing Overlap ---
    ax3.plot(b_cr, ov1, "o-", color="#1b3b6f", ms=4.2, lw=2.0, label=r"Bell pair $m_0 = \pm 1$: $|S_\pm(b)|$")
    ax3.plot(b_cr, ov2, "s--", color="#d95f02", ms=4.2, lw=1.9, label=r"Bell pair $m_0 = \pm 2$: $|S_\pm(b)|$")
    ax3.axvline(1.0, color="#444444", ls="-.", lw=1.1, label=r"Photon-sphere shadow $b = b_{\mathrm{cr}} = 4 r_e$")
    ax3.set_xlabel(r"Normalized impact parameter $b / b_{\mathrm{cr}}$")
    ax3.set_ylabel(r"Transmitted branch overlap $|S_\pm(b)| = |\langle\psi_-^{\mathrm{tr}}|\psi_+^{\mathrm{tr}}\rangle|$")
    ax3.set_xlim(0.0, 1.3)
    ax3.set_ylim(-0.02, 1.05)
    ax3.set_title(r"(c) Off-Axis Gravitational Non-Orthogonality ($\omega r_e = 8$)")
    ax3.legend(loc="upper left", fontsize=7.9, frameon=True, framealpha=0.95)

    # --- Panel (d): Off-Axis OAM Entanglement: Intrinsic vs Unconditional vs Mode-Sorter ---
    ax4.plot(b_cr, Ni1, "-", color="#1b3b6f", lw=2.1, label=r"Intrinsic $\mathcal{N}_{\mathrm{intr}}$ ($m_0=\pm 1$, ideal $\infty$-D rx)")
    ax4.plot(b_cr, Ni2, "--", color="#1b9e77", lw=1.9, label=r"Intrinsic $\mathcal{N}_{\mathrm{intr}}$ ($m_0=\pm 2$, ideal $\infty$-D rx)")
    ax4.plot(b_cr, Nu1, "-.", color="#7570b3", lw=1.7, label=r"Unconditional $\mathcal{N}_{\mathrm{uncond}}$ ($m_0=\pm 1$)")
    ax4.plot(b_cr, Ns1, "o-", color="#b8292f", ms=3.5, lw=1.6, label=r"2D OAM mode-sorter $\mathcal{N}_{\mathrm{sorter}}$ ($m_0=\pm 1$)")
    ax4.axvline(1.0, color="#444444", ls="-.", lw=1.1)
    ax4.set_xlabel(r"Normalized impact parameter $b / b_{\mathrm{cr}}$")
    ax4.set_ylabel(r"Bipartite OAM Negativity $\mathcal{N}$")
    ax4.set_xlim(0.0, 1.3)
    ax4.set_ylim(-0.02, 0.54)
    ax4.set_title(r"(d) Off-Axis Vector Maxwell OAM Negativity Erosion")
    ax4.legend(loc="upper right", fontsize=7.4, frameon=True, framealpha=0.95)

    save_fig(fig, fig_dir, "fig10_quantum_fp_and_offaxis_oam")


def main():
    configure_style()
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    res_dir = os.path.join(base_dir, "results")
    fig_dir = os.path.join(base_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    data = np.load(os.path.join(res_dir, "quantum_entanglement_arrays.npz"))
    with open(os.path.join(res_dir, "quantum_entanglement_results.json"), "r", encoding="utf-8") as fh:
        summary = json.load(fh)

    print("Generating quantum entanglement figures in:", fig_dir)
    plot_fig8_dv_bell(data, summary, fig_dir)
    plot_fig9_cv_tmsv(data, summary, fig_dir)
    plot_fig10_fp_and_offaxis(data, summary, fig_dir)
    print("All 3 quantum entanglement figures generated successfully!")


if __name__ == "__main__":
    main()
