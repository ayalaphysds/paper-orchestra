"""
05_generate_v2_plots.py
=======================
Generate the three flagship multi-panel figures (PDF + 300-DPI PNG) for
Haz_de_Maldacena_v2 covering all three original v2 extensions:

  - fig5_slepian_eigenbeams.{pdf,png}         (Pillar 1: Gravitational Slepian SVD)
  - fig6_vector_maxwell_oam_offaxis.{pdf,png} (Pillar 2: Vector Maxwell OAM & Off-Axis)
  - fig7_transformation_optics_analog.{pdf,png} (Pillar 3: Plebanski n_iso & 1550 nm Chip)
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
        "font.size": 10.2,
        "axes.titlesize": 11.0,
        "axes.labelsize": 10.2,
        "legend.fontsize": 8.4,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
        "axes.linewidth": 0.9,
        "lines.linewidth": 1.6,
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


def plot_fig5_slepian_eigenbeams(data, summary, fig_dir):
    ls_hf = data["ls_hf"]
    T_hf_s0 = data["T_hf_s0"]
    T_hf_s1 = data["T_hf_s1"]

    et_m0_30 = data["slepian_m0_30_etas"][:15]
    et_m0_45 = data["slepian_m0_45_etas"][:15]
    etot_m0_15 = data["slepian_m0_15_etot"][:15]
    etot_m0_30 = data["slepian_m0_30_etot"][:15]
    etot_m0_45 = data["slepian_m0_45_etot"][:15]

    th_sw = data["theta_sweep_deg"]
    neff_m0 = data["neff_m0_sweep"]
    ntot_m0 = data["ntot_m0_sweep"]
    ntot_m1 = data["ntot_m1_sweep"]
    eta0_sw = data["eta0_m0_sweep"]
    etag_sw = data["etag_m0_sweep"]

    th_m0 = np.rad2deg(data["slepian_m0_30_th"])
    v_m0 = data["slepian_m0_30_v"]
    g_m0 = np.abs(data["slepian_m0_30_g"])

    th_m1 = np.rad2deg(data["slepian_m1_30_th"])
    v_m1 = data["slepian_m1_30_v"]
    g_m1 = np.abs(data["slepian_m1_30_g"])

    p1 = summary["pillar1_slepian_eigenbeams"]
    omega_hf = summary["high_frequency_regime"]["omega_hf"]

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6))
    fig.subplots_adjust(wspace=0.28, hspace=0.35)
    (ax1, ax2), (ax3, ax4) = axes

    # --- Panel (a): Total-Mouth Slepian Step Plateau + Cone-to-Cone Lensed Spectrum ---
    ks = np.arange(15)
    ax1.plot(ks, etot_m0_15, "o-", color="#1b9e77", ms=4.3, lw=1.6, label=r"Total $K_{\mathrm{tot}}$, $\theta_0=15^\circ$")
    ax1.plot(ks, etot_m0_30, "s-", color="#1b3b6f", ms=4.5, lw=1.9, label=r"Total $K_{\mathrm{tot}}$, $\theta_0=30^\circ$")
    ax1.plot(ks, etot_m0_45, "^-", color="#b8292f", ms=4.5, lw=1.8, label=r"Total $K_{\mathrm{tot}}$, $\theta_0=45^\circ$")
    ax1.plot(ks, et_m0_30, "s--", color="#d95f02", ms=4.0, lw=1.5, label=r"Cone-to-cone $K_{\mathrm{cone}}$, $\theta_0=30^\circ$")
    ax1.plot(ks, et_m0_45, "^--", color="#7570b3", ms=4.0, lw=1.5, label=r"Cone-to-cone $K_{\mathrm{cone}}$, $\theta_0=45^\circ$")
    ax1.set_xlabel(r"Eigenbeam mode index $k$")
    ax1.set_ylabel(r"Optimal power efficiency $\eta_k = \sigma_k^2$")
    ax1.set_xlim(-0.3, 13.5)
    ax1.set_ylim(-0.04, 1.09)
    ax1.set_title(rf"(a) Gravitational Slepian Spectrum ($\omega r_e = {omega_hf:.0f},\; m=0$)")
    ax1.legend(loc="lower right", bbox_to_anchor=(0.99, 0.03), fontsize=7.5, frameon=True, framealpha=0.95)

    # Inset: High-frequency transmission |T_l|^2 vs l_c = 32
    ax_ins_a = inset_axes(ax1, width="40%", height="35%", loc="upper right", borderpad=1.0)
    ax_ins_a.plot(ls_hf, np.abs(T_hf_s0) ** 2, "-", color="#1b9e77", lw=1.4, label=r"$s=0$")
    ax_ins_a.plot(ls_hf[1:], np.abs(T_hf_s1[1:]) ** 2, "--", color="#1b3b6f", lw=1.4, label=r"$s=1$")
    ax_ins_a.axvline(32.0, color="#b8292f", ls=":", lw=1.1)
    ax_ins_a.text(32.8, 0.55, r"$l_c\!=\!32$", fontsize=7.1, color="#b8292f")
    ax_ins_a.set_facecolor((1.0, 1.0, 1.0, 0.95))
    ax_ins_a.set_title(r"Aperture $|\mathcal{T}_l(\omega\!=\!8)|^2$", fontsize=7.6, pad=2)
    ax_ins_a.set_xlabel(r"$l$", fontsize=7.3, labelpad=1)
    ax_ins_a.set_xlim(0, 44)
    ax_ins_a.set_ylim(-0.05, 1.1)
    ax_ins_a.tick_params(labelsize=6.7)
    ax_ins_a.legend(fontsize=6.5, loc="lower left", frameon=False)

    # --- Panel (b): Gravitational Shannon Capacity N_tot & N_cone + Pre-Shaping Gain Inset ---
    th_rad = np.deg2rad(th_sw)
    shannon_eik = 4.0 * omega_hf * th_rad / np.pi
    ax2.plot(th_sw, ntot_m0, "o-", color="#1b3b6f", ms=4.4, lw=1.9, label=r"Total channels $N_{\mathrm{tot}}(\theta_0)$ ($m=0$)")
    ax2.plot(th_sw, ntot_m1, "s--", color="#1b9e77", ms=4.0, lw=1.6, label=r"Total channels $N_{\mathrm{tot}}(\theta_0)$ ($m=1$ EM)")
    ax2.plot(th_sw, shannon_eik, ":", color="#444444", lw=1.5, label=r"Eikonal Shannon $4 r_e\omega\theta_0/\pi$")
    ax2.plot(th_sw, neff_m0, "^-.", color="#b8292f", ms=4.2, lw=1.6, label=r"Lensed cone-to-cone $N_{\mathrm{cone}}(\theta_0)$")
    ax2.set_xlabel(r"Pupil half-angle $\theta_0$ [deg]")
    ax2.set_ylabel(r"Effective spatial channels $N$")
    ax2.set_xlim(4, 61)
    ax2.set_ylim(0, 13.0)
    ax2.set_title(r"(b) Wormhole Shannon Capacity vs. Pupil Angle")
    ax2.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.95)

    # Inset: Optimal cone-to-cone Slepian eta_0 vs naive truncated Gaussian
    ax_ins_b = inset_axes(ax2, width="40%", height="35%", loc="lower right", borderpad=1.5)
    ax_ins_b.plot(th_sw, eta0_sw, "-", color="#1b3b6f", lw=1.6, label=r"Slepian $\eta_0^{\mathrm{cone}}$")
    ax_ins_b.plot(th_sw, etag_sw, "--", color="#b8292f", lw=1.5, label=r"Trunc. Gauss")
    ax_ins_b.set_facecolor((1.0, 1.0, 1.0, 0.95))
    ax_ins_b.set_title(r"Cone-to-cone $\eta_0$ ($m=0$)", fontsize=7.5, pad=2)
    ax_ins_b.set_xlabel(r"$\theta_0$ [deg]", fontsize=7.2, labelpad=1)
    ax_ins_b.set_xlim(5, 55)
    ax_ins_b.set_ylim(-0.02, 1.05)
    ax_ins_b.tick_params(labelsize=6.7)
    ax_ins_b.legend(fontsize=6.4, loc="lower right", frameon=False)

    # --- Panel (c): Canonical Phase-Precompensated Slepian Profiles (m=0, theta_0=30 deg) ---
    ax3.plot(th_m0, np.abs(v_m0[:, 0]) / np.max(np.abs(v_m0[:, 0])), color="#1b3b6f", lw=2.2,
             label=rf"$|v_0(\theta)|$ ($\eta_0 = {p1['m0_30deg']['eta_0']:.3f}$, $+{p1['m0_30deg']['gain_pct']:.0f}\%$)")
    ax3.plot(th_m0, np.abs(v_m0[:, 1]) / np.max(np.abs(v_m0[:, 1])), color="#1b9e77", lw=1.7,
             label=rf"$|v_1(\theta)|$ ($\eta_1 = {et_m0_30[1]:.3f}$)")
    ax3.plot(th_m0, np.abs(v_m0[:, 2]) / np.max(np.abs(v_m0[:, 2])), color="#d95f02", ls="-.", lw=1.6,
             label=rf"$|v_2(\theta)|$ ($\eta_2 = {et_m0_30[2]:.3f}$)")
    ax3.plot(th_m0, g_m0 / np.max(g_m0), color="#666666", ls=":", lw=1.7,
             label=rf"Trunc. Gauss ($\eta = {p1['m0_30deg']['eta_gauss']:.3f}$)")
    ax3.set_xlabel(r"Polar angle $\theta$ [deg]")
    ax3.set_ylabel(r"Normalized eigenbeam amplitude $|v_k(\theta)|$")
    ax3.set_xlim(0, 30)
    ax3.set_ylim(-0.04, 1.24)
    ax3.set_title(r"(c) Optimal Collimated Eigenbeams ($m=0,\; \theta_0=30^\circ$)")
    ax3.legend(loc="upper right", fontsize=7.9, frameon=True, framealpha=0.95)

    # --- Panel (d): Canonical Slepian OAM Vortex Profiles (m=1, theta_0=30 deg) ---
    et_m1_30 = data["slepian_m1_30_etas"][:15]
    ax4.plot(th_m1, np.abs(v_m1[:, 0]) / np.max(np.abs(v_m1[:, 0])), color="#1b3b6f", lw=2.2,
             label=rf"$|v_0(\theta)|$ ($\eta_0 = {p1['m1_30deg']['eta_0']:.3f}$, $27.4\times$ gain)")
    ax4.plot(th_m1, np.abs(v_m1[:, 1]) / np.max(np.abs(v_m1[:, 1])), color="#1b9e77", lw=1.7,
             label=rf"$|v_1(\theta)|$ ($\eta_1 = {et_m1_30[1]:.3f}$)")
    ax4.plot(th_m1, np.abs(v_m1[:, 2]) / np.max(np.abs(v_m1[:, 2])), color="#d95f02", ls="-.", lw=1.6,
             label=rf"$|v_2(\theta)|$ ($\eta_2 = {et_m1_30[2]:.3f}$)")
    ax4.plot(th_m1, g_m1 / np.max(g_m1), color="#666666", ls=":", lw=1.7,
             label=rf"Trunc. $\mathrm{{LG}}_{{01}}$ ($\eta = {p1['m1_30deg']['eta_gauss']:.3f}$)")
    ax4.set_xlabel(r"Polar angle $\theta$ [deg]")
    ax4.set_ylabel(r"Normalized eigenbeam amplitude $|v_k(\theta)|$")
    ax4.set_xlim(0, 30)
    ax4.set_ylim(-0.04, 1.24)
    ax4.set_title(r"(d) Optimal Maxwell OAM Eigenbeams ($m=1,\; \theta_0=30^\circ$)")
    ax4.legend(loc="upper right", fontsize=7.9, frameon=True, framealpha=0.95)

    save_fig(fig, fig_dir, "fig5_slepian_eigenbeams")


def plot_fig6_vector_maxwell_oam_offaxis(data, summary, fig_dir):
    th_ff = np.rad2deg(data["th_ff"])
    ph_ff = data["ph_ff"]
    # Append ph=2*pi to close polar seam seamlessly
    ph_closed = np.concatenate([ph_ff, [2.0 * np.pi]])

    def close_seam(arr):
        return np.concatenate([arr, arr[:, :1]], axis=1)

    E_b0 = close_seam(data["E_m2_b0_co"])
    E_b2 = close_seam(data["E_m2_b2_co"])
    E_b35 = close_seam(data["E_m2_b35_co"])

    TH, PH = np.meshgrid(th_ff, ph_closed, indexing="ij")
    TX = TH * np.cos(PH)
    TY = TH * np.sin(PH)

    ms = data["ms_oam"]
    sp_m2_b0 = data["spec_m2_b0"]
    sp_m2_b2 = data["spec_m2_b2"]
    sp_m2_b35 = data["spec_m2_b35"]

    b_sw = data["b_sweep"] / 4.0  # b / b_cr (b_cr = 4 r_e)
    T_m1 = data["T_beam_m1"]
    T_m2 = data["T_beam_m2"]
    pur_m1 = data["purity_m1"]
    pur_m2 = data["purity_m2"]
    std_m2 = data["std_m_m2"]

    fig, axes = plt.subplots(2, 3, figsize=(15.2, 8.6))
    fig.subplots_adjust(wspace=0.46, hspace=0.36)
    (ax1, ax2, ax3), (ax4, ax5, ax6) = axes

    # --- Top Row: Transmitted Vector Maxwell Vortex Intensity |E_+|^2 (m0 = 2, sigma = +1) ---
    for idx_top, (ax, E_fld, title_str) in enumerate([
        (ax1, E_b0, r"(a) Coaxial $b=0$ ($m_0=2$): Intact Ring"),
        (ax2, E_b2, r"(b) Off-axis $b=0.5\,b_{\mathrm{cr}}$: Core Shift"),
        (ax3, E_b35, r"(c) Grazing $b=0.875\,b_{\mathrm{cr}}$: Shearing"),
    ]):
        I_fld = np.abs(E_fld) ** 2
        I_fld /= max(np.max(I_fld), 1e-30)
        im = ax.pcolormesh(TX, TY, I_fld, shading="gouraud", cmap="inferno", vmin=0.0, vmax=1.0, rasterized=True)
        ax.set_aspect("equal")
        ax.set_xlim(-32, 32)
        ax.set_ylim(-32, 32)
        ax.set_xlabel(r"$\theta_x$ [deg]")
        ax.set_ylabel(r"$\theta_y$ [deg]")
        ax.set_title(title_str, fontsize=10.2)
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        if idx_top == 2:
            cb.set_label(r"Norm. $|E_+|^2$", fontsize=8.8)

    # --- Panel (d): Transmitted Phase arg(E_+) at b = 2.0 r_e (0.5 b_cr) ---
    ph_b2 = np.angle(E_b2)
    im4 = ax4.pcolormesh(TX, TY, ph_b2, shading="nearest", cmap="twilight", vmin=-np.pi, vmax=np.pi, rasterized=True)
    ax4.set_aspect("equal")
    ax4.set_xlim(-32, 32)
    ax4.set_ylim(-32, 32)
    ax4.set_xlabel(r"$\theta_x$ [deg]")
    ax4.set_ylabel(r"$\theta_y$ [deg]")
    ax4.set_title(r"(d) Phase $\arg E_+$ at $b=0.5\,b_{\mathrm{cr}}$ (Split Core)", fontsize=10.2)
    cb4 = fig.colorbar(im4, ax=ax4, fraction=0.046, pad=0.03, ticks=[-np.pi, 0, np.pi])
    cb4.ax.set_yticklabels([r"$-\pi$", r"$0$", r"$+\pi$"])
    cb4.set_label(r"Phase [rad]", fontsize=8.5)

    # --- Panel (e): Transmitted Angular-Momentum Spiral Spectrum P(m; b) ---
    mask_m = (ms >= -12) & (ms <= 18)
    m_sub = ms[mask_m]
    ax5.stem(m_sub - 0.22, sp_m2_b0[mask_m], linefmt="#1b3b6f", markerfmt="o", basefmt=" ",
             label=r"$b=0$ (pure $j_z=3$)")
    ax5.plot(m_sub, sp_m2_b2[mask_m], "s-", color="#d95f02", ms=4.2, lw=1.6,
             label=r"$b=0.5\,b_{\mathrm{cr}}$")
    ax5.plot(m_sub, sp_m2_b35[mask_m], "^-", color="#1b9e77", ms=4.2, lw=1.6,
             label=r"$b=0.875\,b_{\mathrm{cr}}$")
    ax5.axvline(3, color="#666666", ls=":", lw=1.0)
    ax5.set_xlabel(r"Total azimuthal index $m$ (beam $j_z = m_0 + \sigma = 3$)")
    ax5.set_ylabel(r"Transmitted OAM weight $P_{\mathrm{tr}}(m)$")
    ax5.set_xlim(-12, 18)
    ax5.set_ylim(-0.03, 1.09)
    ax5.set_title(r"(e) Gravitational OAM Spiral Broadening", fontsize=10.2)
    ax5.legend(loc="upper right", fontsize=7.8, frameon=True, framealpha=0.94)

    # --- Panel (f): Transmission, OAM Purity & Spread vs Impact Parameter b / b_cr ---
    ax6.plot(b_sw, T_m1, "o-", color="#1b3b6f", ms=3.8, lw=1.8, label=r"$T_{\mathrm{beam}}$ ($m_0=1$)")
    ax6.plot(b_sw, T_m2, "s--", color="#b8292f", ms=3.6, lw=1.7, label=r"$T_{\mathrm{beam}}$ ($m_0=2$)")
    ax6.plot(b_sw, pur_m2, "^:", color="#1b9e77", ms=3.8, lw=1.6, label=r"Purity $P(j_z\!=\!3)$")
    ax6.axvline(1.0, color="#444444", ls="-.", lw=1.1, label=r"Shadow $b = b_{\mathrm{cr}} = 4 r_e$")
    ax6.set_xlabel(r"Normalized impact parameter $b / b_{\mathrm{cr}}$")
    ax6.set_ylabel(r"Transmission $T_{\mathrm{beam}}$ & Purity", color="#1b3b6f")
    ax6.tick_params(axis="y", labelcolor="#1b3b6f")
    ax6.set_xlim(0, 1.3)
    ax6.set_ylim(-0.04, 1.08)
    ax6.set_title(r"(f) Shadow Cutoff & OAM Spread ($\omega r_e=8$)", fontsize=10.2)

    ax6b = ax6.twinx()
    ax6b.grid(False)
    ax6b.plot(b_sw, std_m2, "d-", color="#d95f02", ms=3.5, lw=1.4, label=r"OAM spread $\sigma_m$ ($m_0=2$)")
    ax6b.set_ylabel(r"OAM dispersion $\sigma_m$", color="#d95f02")
    ax6b.tick_params(axis="y", labelcolor="#d95f02")
    ax6b.set_ylim(-0.2, 6.2)

    h6, l6 = ax6.get_legend_handles_labels()
    h6b, l6b = ax6b.get_legend_handles_labels()
    ax6.legend(h6 + h6b, l6 + l6b, loc="upper right",
               fontsize=7.3, frameon=True, framealpha=0.94)

    save_fig(fig, fig_dir, "fig6_vector_maxwell_oam_offaxis")


def plot_fig7_transformation_optics_analog(data, summary, fig_dir):
    r_bar_full = data["r_bar_full"]
    n_iso_full = data["n_iso_full"]
    r_bar_pos = data["r_bar_pos"]
    n_iso_rn_asym = data["n_iso_rn_asym"]

    z_wg_um = data["z_wg_um"]
    n_wg = data["n_wg_profile"]
    lam_scan = data["lambdas_scan_nm"]
    T_em_v1 = data["T_em_v1"]

    p3 = summary["pillar3_optical_analog"]
    r_bar_0 = p3["isotropic_metric"]["r_bar_0"]
    n_th = p3["isotropic_metric"]["n_iso_throat"]
    chip = p3["grin_chip_1550nm"]
    grin_res = chip["resonances"]

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.4))
    fig.subplots_adjust(wspace=0.29, hspace=0.35)
    (ax1, ax2), (ax3, ax4) = axes

    # --- Panel (a): Exact Plebanski Isotropic Optical Metric n_iso(r_bar) ---
    ax1.loglog(r_bar_full, n_iso_full, color="#1b3b6f", lw=2.1, label=r"Global MMP $n_{\mathrm{iso}}(\bar{r}) = R/(\bar{r}\sqrt{f})$")
    ax1.loglog(r_bar_pos, n_iso_rn_asym, "--", color="#d95f02", lw=1.6, label=r"Extremal RN $(1 + r_e/\bar{r})^2$")
    ax1.axvline(r_bar_0, color="#b8292f", ls=":", lw=1.3, label=rf"Throat sphere $\bar{{r}}_0 \approx {r_bar_0:.3f}\,r_e$")
    ax1.axvline(1.0, color="#1b9e77", ls="-.", lw=1.2, label=r"Photon sphere $\bar{r}_{\mathrm{ph}} = r_e$")
    ax1.annotate(
        rf"Kelvin inversion:" "\n" rf"$n(\bar{{r}}_0^2/\bar{{r}}) = (\bar{{r}}/\bar{{r}}_0)^2 n(\bar{{r}})$" "\n" rf"$n(\bar{{r}}_0) \approx {n_th:.1f}$",
        xy=(r_bar_0, n_th),
        xytext=(r_bar_0 * 6.5, n_th * 1.15),
        fontsize=7.9,
        arrowprops=dict(arrowstyle="->", color="#b8292f", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.94),
    )
    ax1.set_xlabel(r"Isotropic Euclidean radius $\bar{r} / r_e$")
    ax1.set_ylabel(r"Impedance-matched index $n_{\mathrm{iso}}(\bar{r})$")
    ax1.set_xlim(1e-3, 1e2)
    ax1.set_ylim(0.8, 1e6)
    ax1.set_title(r"(a) Exact Transformation-Optics Metric ($\varepsilon = \mu = n_{\mathrm{iso}}$)")
    ax1.legend(loc="lower left", fontsize=7.8, frameon=True, framealpha=0.95)

    # --- Panel (b): Realizable Non-Magnetic Si3N4 GRIN Waveguide Profile ---
    mask_z = np.abs(z_wg_um) <= 32.0
    ax2.plot(z_wg_um[mask_z], n_wg[mask_z], color="#1b3b6f", lw=2.1, label=r"Effective index $n_{\mathrm{wg}}(z)$ ($\mu=1$)")
    ax2.axhline(chip["n_bg"], color="#666666", ls=":", lw=1.1, label=rf"$\mathrm{{Si}}_3\mathrm{{N}}_4$ background $n_0 = {chip['n_bg']:.2f}$")
    z_ph = chip["cavity_length_um"] / 2.0
    ax2.axvline(-z_ph, color="#b8292f", ls="--", lw=1.0, alpha=0.8)
    ax2.axvline(z_ph, color="#b8292f", ls="--", lw=1.0, alpha=0.8, label=rf"Twin barriers ($L_{{\mathrm{{cav}}}} = {chip['cavity_length_um']:.1f}\,\mu\mathrm{{m}}$)")
    ax2.fill_between(z_wg_um[mask_z], n_wg[mask_z], chip["n_bg"], color="#1b3b6f", alpha=0.14)
    ax2.annotate(
        rf"$\Delta n_{{\max}} = {chip['delta_n_max']:.4f}$" "\n" r"($0.47\%$ modulation)",
        xy=(z_ph, np.min(n_wg)),
        xytext=(0.0, chip["n_bg"] - 0.0044),
        ha="center",
        fontsize=8.2,
        arrowprops=dict(arrowstyle="->", color="#1b3b6f", lw=1.0),
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#cccccc", alpha=0.96),
    )
    ax2.set_xlabel(r"Physical waveguide coordinate $z$ [$\mu\mathrm{m}$]")
    ax2.set_ylabel(r"Waveguide refractive index $n_{\mathrm{wg}}(z)$")
    ax2.set_xlim(-32, 32)
    ax2.set_ylim(chip["n_bg"] - 0.0115, chip["n_bg"] + 0.0018)
    ax2.set_title(r"(b) Realizable Non-Magnetic $\mathrm{Si}_3\mathrm{N}_4$ GRIN Cavity ($\lambda_0=1550\,\mathrm{nm}$)")
    ax2.legend(loc="lower center", fontsize=7.8, frameon=True, framealpha=0.96)

    # --- Panel (c): Telecom C-Band Optical Transmission Spectrum |T(lambda)|^2 ---
    ax3.plot(lam_scan, np.abs(T_em_v1) ** 2, color="#1b3b6f", lw=1.7, label=r"GRIN chip $|\mathcal{T}(\lambda)|^2$")
    ax3.axvline(chip["lambda_bar_nm"], color="#444444", ls=":", lw=1.2,
                label=rf"Barrier $\lambda_{{\mathrm{{bar}}}} = {chip['lambda_bar_nm']:.2f}\,\mathrm{{nm}}$")
    y_stagger = [1.185, 1.045, 1.125, 1.045, 1.14, 1.045, 1.14]
    for gr in grin_res:
        ax3.plot(gr["lambda_nm"], 1.0, "o", color="#b8292f", ms=4.3, zorder=5)
        ax3.text(gr["lambda_nm"], y_stagger[gr["n"]], f"$n={gr['n']}$", ha="center", va="bottom",
                 fontsize=7.0, color="#b8292f")
    ax3.set_xlabel(r"Optical wavelength $\lambda$ [nm] (Telecom C-band)")
    ax3.set_ylabel(r"Optical transmission $|\mathcal{T}(\lambda)|^2$")
    ax3.set_xlim(1532.0, 1559.2)
    ax3.set_ylim(-0.04, 1.29)
    ax3.set_title(r"(c) On-Chip Fabry–Pérot Wormhole Analog Spectrum")
    ax3.legend(loc="lower left", fontsize=8.0, frameon=True, framealpha=0.95)

    # --- Panel (d): Telecom Linewidth FWHM (pm) & Optical Quality Factor Q_opt ---
    ns = np.array([g["n"] for g in grin_res])
    fwhms = np.array([g["fwhm_pm"] for g in grin_res])
    q_opts = np.array([g["Q_optical"] for g in grin_res])

    l_f, = ax4.semilogy(ns, fwhms, "o-", color="#1b3b6f", ms=5.5, lw=1.9, label=r"Linewidth $\Delta\lambda_n$ [pm]")
    ax4.set_xlabel(r"Cavity resonance index $n$")
    ax4.set_ylabel(r"Resonance FWHM $\Delta\lambda_n$ [pm]", color="#1b3b6f")
    ax4.tick_params(axis="y", labelcolor="#1b3b6f")
    ax4.set_xticks(ns)
    ax4.set_title(r"(d) Photonic Chip Linewidths & Optical Quality Factors")

    ax4b = ax4.twinx()
    ax4b.grid(False)
    l_q, = ax4b.semilogy(ns, q_opts, "s--", color="#b8292f", ms=5.5, lw=1.8, label=r"Optical $Q_n = \lambda_n/\Delta\lambda_n$")
    ax4b.set_ylabel(r"Optical quality factor $Q_n$", color="#b8292f")
    ax4b.tick_params(axis="y", labelcolor="#b8292f")

    ax4.legend([l_f, l_q], [l_f.get_label(), l_q.get_label()], loc="center right",
               fontsize=8.2, frameon=True, framealpha=0.95)

    save_fig(fig, fig_dir, "fig7_transformation_optics_analog")


def main():
    configure_style()
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    res_dir = os.path.join(base_dir, "results")
    fig_dir = os.path.join(base_dir, "figures")
    os.makedirs(fig_dir, exist_ok=True)

    data = np.load(os.path.join(res_dir, "maldacena_v2_arrays.npz"))
    with open(os.path.join(res_dir, "maldacena_v2_results.json"), "r", encoding="utf-8") as fh:
        summary = json.load(fh)

    print("Generating v2 figures in:", fig_dir)
    plot_fig5_slepian_eigenbeams(data, summary, fig_dir)
    plot_fig6_vector_maxwell_oam_offaxis(data, summary, fig_dir)
    plot_fig7_transformation_optics_analog(data, summary, fig_dir)
    print("All 3 v2 flagship multi-panel figures generated successfully!")


if __name__ == "__main__":
    main()
