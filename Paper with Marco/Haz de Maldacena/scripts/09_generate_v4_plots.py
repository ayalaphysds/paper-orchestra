"""
09_generate_v4_plots.py
=======================
Generates 4 publication-grade mathematical figures (PDF + PNG, 300 dpi) for
Version 4 of the "Haz de Maldacena" manuscript:
  - fig11_v4_analytical_regions_and_ct.{pdf,png}
  - fig12_v4_conformal_zeta_and_mlg.{pdf,png}
  - fig13_v4_beam_2d_exact_vs_mlg.{pdf,png}
  - fig14_v4_convergence_and_fredholm.{pdf,png}
"""

import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from scipy.special import eval_gegenbauer

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS_DIR = os.path.join(BASE_DIR, "results")
FIG_DIR = os.path.join(BASE_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# Clean Optica/JOSA publication typography
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "STIXGeneral"],
    "mathtext.fontset": "stix",
    "font.size": 9.5,
    "axes.titlesize": 10.0,
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "lines.linewidth": 1.6,
    "axes.linewidth": 0.8,
    "savefig.dpi": 300,
    "figure.dpi": 150,
})

# Colorblind-safe scientific palette
C_NAVY = "#1B365D"
C_TEAL = "#008080"
C_CRIM = "#B22222"
C_AMBER = "#D97706"
C_PURP = "#6B21A8"
C_SLATE = "#475569"

with open(os.path.join(RESULTS_DIR, "v4_mathematical_results.json"), "r") as f:
    V4 = json.load(f)
ARR = np.load(os.path.join(RESULTS_DIR, "v4_mathematical_arrays.npz"))


def mmp_metric(rho, r_e=1.0, ell=20.0):
    c = 2.0 * (r_e**2) / (np.pi * ell)
    at = np.arctan(rho)
    inv1p = 1.0 / (1.0 + rho**2)
    R = r_e + c * (1.0 + rho * at)
    dR = c * (at + rho * inv1p)
    ddR = 2.0 * c * (inv1p**2)
    u = R / r_e
    du = dR / r_e
    D = rho**2 + u
    dD = 2.0 * rho + du
    f = (r_e**2 / ell**2) * D / (u**2)
    J = ell * (u**2) / D
    dJ = ell * (2.0 * u * du * D - (u**2) * dD) / (D**2)
    Rdd_over_R = (ddR * J - dR * dJ) / (R * (J**3))
    return R, f, J, Rdd_over_R


# =============================================================================
# FIGURE 11: Exact Potentials, Couch-Torrence Self-Duality, MAE & Gegenbauer
# =============================================================================
def make_fig11():
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6), constrained_layout=True)

    # --- (a) Global Master Potentials V_1^(0) and V_1^(1) ---
    ax = axes[0, 0]
    x_map = ARR["x_map"]
    rho_map = ARR["rho_map"]
    mask = x_map <= 68.0
    x_pos = x_map[mask]
    rho_pos = rho_map[mask]
    x_sym = np.concatenate([-x_pos[:0:-1], x_pos])
    rho_sym = np.concatenate([-rho_pos[:0:-1], rho_pos])
    R_s, f_s, _, Rdd_s = mmp_metric(rho_sym, 1.0, 20.0)
    V_em = f_s * 2.0 / (R_s**2)
    V_sc = V_em + Rdd_s

    ax.plot(x_sym, V_em, color=C_NAVY, lw=2.0, label=r"Maxwell $V_{l=1}^{(1)}(x) = 2f/R^2$")
    ax.plot(x_sym, V_sc, color=C_CRIM, lw=1.6, ls="--", label=r"Escalar $V_{l=1}^{(0)}(x) = V^{(1)} + R''/R$")
    ax.fill_between(x_sym, V_em, V_sc, color=C_CRIM, alpha=0.14, label=r"Término de curvatura $R''/R$")

    # Overlay first 3 resonant energy levels omega_n^2
    for idx_r, r_item in enumerate(V4["resonances_l1_ell20"][:4]):
        w2 = r_item["omega_EM"] ** 2
        # draw horizontal line inside well
        ax.hlines(w2, -26.5, 26.5, colors=C_TEAL, linestyles=":", lw=1.1, alpha=0.85)
    ax.text(0.0, 0.051, r"Niveles $\omega_{n,1}^2$ ($n=0\dots 3$)", ha="center", va="bottom",
            fontsize=7.8, color=C_TEAL)
    ax.axvline(37.16, color=C_SLATE, ls="-.", lw=0.9, alpha=0.6)
    ax.axvline(-37.16, color=C_SLATE, ls="-.", lw=0.9, alpha=0.6)
    ax.text(41.5, 0.146, r"$R_{\mathrm{ph}}\!\approx\!2r_e$", fontsize=7.8, color=C_SLATE, ha="left")
    ax.set_xlim(-68, 68)
    ax.set_ylim(-0.004, 0.165)
    ax.set_xlabel(r"Coordenada tortuga $x / r_e$")
    ax.set_ylabel(r"Potencial maestro $r_e^2 V_{l=1}^{(s)}(x)$")
    ax.set_title(r"(a) Potencial de doble barrera MMP ($\ell/r_e = 20$, $l=1$)")
    ax.legend(loc="upper center", frameon=True, framealpha=0.92, fontsize=7.6)
    ax.grid(alpha=0.25)

    # --- (b) Exterior ERN Unified Self-Dual Potential in Couch-Torrence xi ---
    ax = axes[0, 1]
    xi = ARR["xi_grid"]
    # Static effective barrier in xi: W_l^(s)(xi) = (l+1/2)^2 - (s/2) sech^2(xi/2)
    # Also show dynamical W(xi) - 16*w_hat^2*cosh^4(xi/2) at w_hat = 0.08
    W0 = (1.5**2) * np.ones_like(xi)
    W1 = (1.5**2) - 0.5 / (np.cosh(xi / 2.0) ** 2)
    dyn_term = 16.0 * (0.08**2) * (np.cosh(xi / 2.0) ** 4)
    ax.plot(xi, W0, color=C_CRIM, ls="--", lw=1.7, label=r"Escalar ($s=0$): $(l+\frac{1}{2})^2$")
    ax.plot(xi, W1, color=C_NAVY, lw=2.0, label=r"Maxwell ($s=1$): $(l+\frac{1}{2})^2 - \frac{1}{2}\mathrm{sech}^2(\xi/2)$")
    ax.fill_between(xi, W1, W0, color=C_TEAL, alpha=0.18, label=r"Pozo Darboux/SUSY $\Delta = \frac{1}{2}\mathrm{sech}^2(\xi/2)$")
    ax.plot(xi, dyn_term, color=C_AMBER, lw=1.7, ls="-.", label=r"$16\hat{\omega}^2\cosh^4(\xi/2)$ ($\hat{\omega}=0.08$)")
    ax.axvline(0.0, color=C_SLATE, ls=":", lw=1.0)
    ax.annotate(r"Esfera fotónica" + "\n" + r"$\xi=0$ ($r=2r_e$)", xy=(0.0, 1.75), xytext=(1.2, 1.15),
                fontsize=7.8, color=C_SLATE, arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=0.9))
    ax.text(-5.6, 0.25, r"$\xi\to-\infty$: garganta", fontsize=7.6, color=C_SLATE)
    ax.text(2.1, 0.25, r"$\xi\to+\infty$: infinito", fontsize=7.6, color=C_SLATE)
    ax.set_xlim(-6.0, 6.0)
    ax.set_ylim(0.0, 3.1)
    ax.set_xlabel(r"Coordenada de Couch–Torrence $\xi = \ln[(r-r_e)/r_e]$")
    ax.set_ylabel(r"Términos de la EDO autodual ($l=1$)")
    ax.set_title(r"(b) Simetría exacta de Couch–Torrence ($\xi \mapsto -\xi$)")
    ax.legend(loc="upper center", frameon=True, framealpha=0.92, fontsize=7.4)
    ax.grid(alpha=0.25)

    # --- (c) Exact MAE Asymptotic Convergence across ell/r_e = 20, 40, 80 ---
    ax = axes[1, 0]
    mae_rows = V4["mae_ell_convergence"]
    ells = np.array([r["ell"] for r in mae_rows])
    g1_num = np.array([r["maxwell"]["Gamma_num"] for r in mae_rows])
    g1_mae = np.array([r["maxwell"]["Gamma_MAE_at_wres"] for r in mae_rows])
    g0_num = np.array([r["scalar"]["Gamma_num"] for r in mae_rows])
    g0_mae = np.array([r["scalar"]["Gamma_MAE_at_wres"] for r in mae_rows])
    srat = np.array([r["spin_ratio_num"] for r in mae_rows])

    ell_dense = np.geomspace(18.0, 90.0, 100)
    # Exact asymptotic MAE curves at wt=2:
    # G1_ads = (4/pi)*(1/0.25)*(6/9)*8*(1/ell)^7 = (256/(3*pi)) * ell^-7
    g1_asym = (256.0 / (3.0 * np.pi)) * (ell_dense ** (-7))
    g0_asym = (64.0 / (3.0 * np.pi)) * (ell_dense ** (-7))

    ax.loglog(ell_dense, g1_asym, color=C_NAVY, lw=1.4, ls="--", label=r"MAE asintótica $s=1$ ($\propto \ell^{-7}$)")
    ax.loglog(ell_dense, g0_asym, color=C_CRIM, lw=1.4, ls=":", label=r"MAE asintótica $s=0$ ($\propto \ell^{-7}$)")
    ax.loglog(ells, g1_num, "o", color=C_NAVY, ms=6.5, label=r"Exacto DOP853 $s=1$ ($n=0, l=1$)")
    ax.loglog(ells, g0_num, "s", color=C_CRIM, ms=6.0, label=r"Exacto DOP853 $s=0$ ($n=0, l=1$)")
    ax.set_xlabel(r"Razón de garganta $\ell / r_e$")
    ax.set_ylabel(r"Anchura de resonancia $r_e \Gamma_{0,1}^{(s)}$")
    ax.set_title(r"(c) Convergencia MAE exacta y ley $\Gamma_{0,1}^{(s)} \propto \ell^{-7}$")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.4)
    ax.grid(True, which="both", alpha=0.22)

    # Clean inset showing spin ratio -> 4.000
    ax_in = ax.inset_axes([0.52, 0.54, 0.44, 0.40])
    ax_in.plot(ells, srat, "o-", color=C_TEAL, lw=1.6, ms=5.0)
    ax_in.axhline(4.0, color=C_SLATE, ls="--", lw=1.1)
    ax_in.set_xlim(15, 88)
    ax_in.set_ylim(3.45, 4.10)
    ax_in.set_xlabel(r"$\ell/r_e$", fontsize=7.2, labelpad=1)
    ax_in.set_ylabel(r"$\Gamma^{(1)}/\Gamma^{(0)}$", fontsize=7.2, labelpad=1)
    ax_in.tick_params(labelsize=6.8)
    ax_in.text(50, 4.02, r"$((l+1)/l)^2 = 4$", fontsize=6.8, ha="center", color=C_SLATE)
    ax_in.grid(alpha=0.25)

    # --- (d) Exact AdS2 x S2 Gegenbauer Eigenmodes in the Throat ---
    ax = axes[1, 1]
    sig = np.linspace(-np.pi / 2.0, np.pi / 2.0, 400)
    cols = [C_NAVY, C_TEAL, C_CRIM]
    res_l1 = V4["resonances_l1_ell20"]
    for idx_n, n_val in enumerate([0, 1, 2]):
        u_geg = (np.cos(sig) ** 2) * eval_gegenbauer(n_val, 2.0, np.sin(sig))
        u_geg /= np.max(np.abs(u_geg))
        ov = res_l1[n_val]["ads2_overlap_EM"] * 100.0
        par_str = "par" if n_val % 2 == 0 else "impar"
        ax.plot(
            sig / (np.pi / 2.0), u_geg, color=cols[idx_n], lw=1.9,
            label=rf"$n={n_val}$ ({par_str}): $\cos^2\!\sigma\,C_{n_val}^{{(2)}}(\sin\sigma)$ ($F={ov:.2f}\%$)"
        )
    ax.axhline(0.0, color=C_SLATE, lw=0.7, alpha=0.6)
    ax.axvline(0.0, color=C_SLATE, ls=":", lw=0.9, alpha=0.7)
    ax.set_xlim(-1.0, 1.0)
    ax.set_ylim(-1.18, 1.25)
    ax.set_xlabel(r"Coordenada $\mathrm{AdS}_2$ normalizada $\sigma / (\pi/2) = \frac{2}{\pi}\arctan\rho$")
    ax.set_ylabel(r"Autofunción normalizada $\psi_{n,1}^{\mathrm{AdS}_2}(\sigma)$")
    ax.set_title(r"(d) Modos exactos de Gegenbauer en la garganta $\mathrm{AdS}_2 \times S^2$")
    ax.legend(loc="lower center", frameon=True, framealpha=0.92, fontsize=7.3)
    ax.grid(alpha=0.25)

    for ext in ["pdf", "png"]:
        out = os.path.join(FIG_DIR, f"fig11_v4_analytical_regions_and_ct.{ext}")
        fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig11_v4_analytical_regions_and_ct.{pdf,png}")


# =============================================================================
# FIGURE 12: Conformal Optical Length zeta(x), Optimal Waist & Gouy Phase
# =============================================================================
def make_fig12():
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6), constrained_layout=True)

    # --- (a) Gravitational Conformal Optical Parameter zeta(x) ---
    ax = axes[0, 0]
    x_map = ARR["x_map"]
    zeta_map = ARR["zeta_map"]
    mask = x_map <= 100.0
    xs = np.concatenate([-x_map[mask][:0:-1], x_map[mask]])
    zs = np.concatenate([-zeta_map[mask][:0:-1], zeta_map[mask]])
    z_inf = V4["conformal_zeta_inf_table"][2]["re_zeta_inf"]  # ell=20

    ax.plot(xs, zs, color=C_NAVY, lw=2.2, label=r"$r_e\,\zeta(x) = r_e\!\int_0^x (f/R^2)\,dx'$")
    ax.axhline(z_inf, color=C_CRIM, ls="--", lw=1.2, label=rf"Límite $\pm r_e\zeta_\infty = \pm{z_inf:.4f}$")
    ax.axhline(-z_inf, color=C_CRIM, ls="--", lw=1.2)
    ax.axvline(37.16, color=C_SLATE, ls=":", lw=0.9)
    ax.axvline(-37.16, color=C_SLATE, ls=":", lw=0.9)
    ax.set_xlim(-100, 100)
    ax.set_ylim(-1.18, 1.18)
    ax.set_xlabel(r"Coordenada tortuga $x / r_e$")
    ax.set_ylabel(r"Longitud óptica conforme $r_e\,\zeta(x)$")
    ax.set_title(r"(a) Compactificación conforme $x\in(-\infty,\infty)\mapsto\zeta\in(-\zeta_\infty,\zeta_\infty)$")
    ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.6)
    ax.grid(alpha=0.25)

    # Inset: exact O((r_e/ell)^2) convergence of 1 - r_e*zeta_inf
    ax_in = ax.inset_axes([0.55, 0.19, 0.41, 0.36])
    zt = V4["conformal_zeta_inf_table"]
    e_arr = np.array([r["ell"] for r in zt])
    d_arr = np.array([r["defect"] for r in zt])
    ax_in.loglog(e_arr, d_arr, "o-", color=C_TEAL, ms=4.5, lw=1.4, label=r"$1-r_e\zeta_\infty$")
    ax_in.loglog(e_arr, 0.92 * e_arr ** (-2), "--", color=C_SLATE, lw=1.0, label=r"$\propto \ell^{-2}$")
    ax_in.set_xlabel(r"$\ell/r_e$", fontsize=7.0, labelpad=1)
    ax_in.set_ylabel(r"$1 - r_e\zeta_\infty$", fontsize=7.0, labelpad=1)
    ax_in.tick_params(labelsize=6.6)
    ax_in.legend(loc="lower left", fontsize=6.4, frameon=True)
    ax_in.grid(True, which="both", alpha=0.22)

    # --- (b) Optimal Throat Waist Theorem ---
    ax = axes[0, 1]
    w0_deg = np.linspace(6.0, 65.0, 300)
    w0_rad = np.radians(w0_deg)
    om_cols = [(4.0, C_CRIM), (8.0, C_AMBER), (12.0, C_NAVY), (24.0, C_TEAL)]
    for om, col in om_cols:
        zR = 0.5 * om * (w0_rad**2)
        w_inf_deg = np.degrees(w0_rad * np.sqrt(1.0 + (z_inf / zR) ** 2))
        w0_star = math.sqrt(2.0 * z_inf / om)
        w_min = math.sqrt(2.0) * w0_star
        ax.plot(w0_deg, w_inf_deg, color=col, lw=1.8, label=rf"$\omega r_e = {om:.0f}$ ($w_0^*={math.degrees(w0_star):.1f}^\circ$)")
        ax.plot(math.degrees(w0_star), math.degrees(w_min), "o", color=col, ms=6.0, mec="white", mew=0.8)
    # Locus of minima: w_min = sqrt(2) * w0*
    ax.plot(w0_deg, np.sqrt(2.0) * w0_deg, color=C_SLATE, ls="--", lw=1.2, label=r"Locus mínimo $w_{\min}(\infty) = \sqrt{2}\,w_0^*$")
    ax.set_xlim(6, 65)
    ax.set_ylim(18, 95)
    ax.set_xlabel(r"Cintura angular en la garganta $w_0$ [grados]")
    ax.set_ylabel(r"Apertura asintótica en bocas $w(\pm\infty)$ [grados]")
    ax.set_title(r"(b) Teorema de cintura óptima $w_0^* = \sqrt{2\zeta_\infty/\omega}$")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.4)
    ax.grid(alpha=0.25)

    # --- (c) Angular Waist w(x) & Physical Envelope W_phys(x) = R(x)*w(x) ---
    ax = axes[1, 0]
    x_2d = ARR["x_2d"]
    R_2d = ARR["R_2d"]
    ax.plot(x_2d, np.degrees(ARR["m0_w_exact"]), color=C_NAVY, lw=2.0, label=r"Exacto DOP853 ($m=0$)")
    ax.plot(x_2d, np.degrees(ARR["m0_w_mlg"]), color=C_AMBER, ls="--", lw=1.7, label=r"Analítico MLG $w(\zeta(x))$")
    ax.plot(x_2d, np.degrees(ARR["m1_w_exact"]), color=C_TEAL, ls="-.", lw=1.8, label=r"Exacto DOP853 ($m=1$)")
    ax.set_xlim(-70, 70)
    ax.set_ylim(12.0, 38.0)
    ax.set_xlabel(r"Coordenada tortuga $x / r_e$")
    ax.set_ylabel(r"Ancho angular del haz $w(x)$ [grados]")
    ax.set_title(r"(c) Cintura angular: exacto DOP853 vs. MLG ($\omega r_e = 12$)")
    ax.legend(loc="upper center", frameon=True, framealpha=0.92, fontsize=7.5)
    ax.grid(alpha=0.25)

    # Inset cleanly below the curve in white space
    ax_in2 = ax.inset_axes([0.33, 0.11, 0.34, 0.25])
    ax_in2.plot(x_2d, R_2d * ARR["m0_w_mlg"], color=C_NAVY, lw=1.5)
    ax_in2.plot(x_2d, R_2d * ARR["m0_w_exact"], ":", color=C_CRIM, lw=1.5)
    ax_in2.set_xlim(-70, 70)
    ax_in2.set_ylim(-0.8, 17.0)
    ax_in2.set_xlabel(r"$x/r_e$", fontsize=6.6, labelpad=1)
    ax_in2.set_ylabel(r"$W_{\mathrm{phys}}/r_e$", fontsize=6.6, labelpad=1)
    ax_in2.text(0.0, 12.2, "Radio físico", ha="center", fontsize=6.8, color=C_SLATE)
    ax_in2.tick_params(labelsize=6.2)
    ax_in2.grid(alpha=0.22)

    # --- (d) Saturated Gravitational Gouy Phase Shift ---
    ax = axes[1, 1]
    ax.plot(x_2d, ARR["m0_ph_ex"], color=C_NAVY, lw=2.1, label=r"Exacto DOP853 $m=0$ (en eje $\theta=0$)")
    ax.plot(x_2d, ARR["m0_ph_mlg"], color=C_AMBER, ls="--", lw=1.6, label=r"Analítico MLG $m=0$ ($\Delta\psi \to -\pi/2$)")
    ax.plot(x_2d, ARR["m1_ph_ex"], color=C_TEAL, lw=2.1, label=r"Exacto DOP853 $m=1$ (anillo pico)")
    ax.plot(x_2d, ARR["m1_ph_mlg"], color=C_CRIM, ls="--", lw=1.6, label=r"Analítico MLG $m=1$ (Gouy + curv.)")
    ax.axhline(np.pi / 4.0, color=C_SLATE, ls=":", lw=0.8, alpha=0.6)
    ax.axhline(-np.pi / 4.0, color=C_SLATE, ls=":", lw=0.8, alpha=0.6)
    ax.axvline(0.0, color=C_SLATE, ls=":", lw=0.9, alpha=0.7)
    ax.set_xlim(-70, 70)
    ax.set_ylim(-1.35, 1.35)
    ax.set_xlabel(r"Coordenada tortuga $x / r_e$")
    ax.set_ylabel(r"Fase en exceso $\Delta\phi(x)$ [rad]")
    ax.set_title(r"(d) Fase de Gouy gravitacional saturada ($\omega r_e = 12$)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.3)
    ax.grid(alpha=0.25)

    for ext in ["pdf", "png"]:
        out = os.path.join(FIG_DIR, f"fig12_v4_conformal_zeta_and_mlg.{ext}")
        fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig12_v4_conformal_zeta_and_mlg.{pdf,png}")


# =============================================================================
# FIGURE 13: 2D Full-Wave Meridional Fields & Cross-Sections (Exact vs MLG)
# =============================================================================
def make_fig13():
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6), constrained_layout=True)

    x_2d = ARR["x_2d"]
    th_2d = ARR["th_2d"]
    th_deg = np.degrees(th_2d)
    w_mlg_deg = np.degrees(ARR["m0_w_mlg"])

    # Mirror theta to [-th_max, +th_max] for full meridional cross-section!
    th_sym = np.concatenate([-th_deg[:0:-1], th_deg])

    # --- (a) 2D Exact Meridional Amplitude m=0 (Scalar Fundamental) ---
    ax = axes[0, 0]
    amp0 = np.abs(ARR["m0_Psi_exact"])
    amp0 /= np.max(amp0)
    amp0_sym = np.concatenate([amp0[:, :0:-1], amp0], axis=1).T
    im0 = ax.pcolormesh(x_2d, th_sym, amp0_sym, shading="auto", cmap="inferno", vmin=0.0, vmax=1.0)
    ax.plot(x_2d, w_mlg_deg, color="cyan", ls="--", lw=1.4, label=r"$\pm w_{\mathrm{MLG}}(\zeta(x))$")
    ax.plot(x_2d, -w_mlg_deg, color="cyan", ls="--", lw=1.4)
    ax.axvline(0.0, color="white", ls=":", lw=1.0, alpha=0.85)
    ax.axvline(37.16, color="white", ls="-.", lw=0.9, alpha=0.65)
    ax.axvline(-37.16, color="white", ls="-.", lw=0.9, alpha=0.65)
    ax.text(0.0, 42.0, "Garganta", color="white", ha="center", fontsize=7.6, fontweight="bold")
    ax.text(39.0, -43.5, r"$R_{\mathrm{ph}}$", color="white", ha="left", fontsize=7.6)
    ax.set_xlim(-70, 70)
    ax.set_ylim(-48, 48)
    ax.set_xlabel(r"Coordenada tortuga $x / r_e$")
    ax.set_ylabel(r"Ángulo polar $\pm\theta$ [grados]")
    ax.set_title(r"(a) Haz exacto fundamental $m=0$: $|\Psi_{\mathrm{exact}}(x,\theta)|$ ($F_{\mathrm{2D}}=99.96\%$)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.85, fontsize=7.5)
    cb0 = fig.colorbar(im0, ax=ax, pad=0.02, shrink=0.92)
    cb0.set_label(r"$|\Psi|/|\Psi|_{\max}$", fontsize=8.0)

    # --- (b) 2D Exact Meridional Amplitude m=1 (Maxwell Optical Vortex) ---
    ax = axes[0, 1]
    amp1 = np.abs(ARR["m1_Psi_exact"])
    amp1 /= np.max(amp1)
    amp1_sym = np.concatenate([amp1[:, :0:-1], amp1], axis=1).T
    im1 = ax.pcolormesh(x_2d, th_sym, amp1_sym, shading="auto", cmap="inferno", vmin=0.0, vmax=1.0)
    ax.plot(x_2d, w_mlg_deg / math.sqrt(2.0), color="cyan", ls="--", lw=1.4, label=r"$\pm w_{\mathrm{MLG}}(\zeta)/\sqrt{2}$ (pico)")
    ax.plot(x_2d, -w_mlg_deg / math.sqrt(2.0), color="cyan", ls="--", lw=1.4)
    ax.axvline(0.0, color="white", ls=":", lw=1.0, alpha=0.85)
    ax.axvline(37.16, color="white", ls="-.", lw=0.9, alpha=0.65)
    ax.axvline(-37.16, color="white", ls="-.", lw=0.9, alpha=0.65)
    ax.text(0.0, 42.0, "Núcleo nulo", color="white", ha="center", fontsize=7.6, fontweight="bold")
    ax.set_xlim(-70, 70)
    ax.set_ylim(-48, 48)
    ax.set_xlabel(r"Coordenada tortuga $x / r_e$")
    ax.set_ylabel(r"Ángulo polar $\pm\theta$ [grados]")
    ax.set_title(r"(b) Vórtice exacto de Maxwell $m=1$: $|\Psi_{\mathrm{exact}}(x,\theta)|$ ($F_{\mathrm{2D}}=99.94\%$)")
    ax.legend(loc="lower left", frameon=True, framealpha=0.85, fontsize=7.5)
    cb1 = fig.colorbar(im1, ax=ax, pad=0.02, shrink=0.92)
    cb1.set_label(r"$|\Psi|/|\Psi|_{\max}$", fontsize=8.0)

    # --- (c) Transverse Angular Profiles: Exact DOP853 vs Analytical MLG ---
    ax = axes[1, 0]
    stations = [(0.0, C_NAVY, r"$x=0$ (garganta)"), (37.16, C_TEAL, r"$x=37.2\,r_e$ ($R_{\mathrm{ph}}$)"), (70.0, C_CRIM, r"$x=70\,r_e$ (boca $+$)") ]
    m0_ex = np.abs(ARR["m0_Psi_exact"])
    m0_ml = np.abs(ARR["m0_Psi_mlg"])
    m1_ex = np.abs(ARR["m1_Psi_exact"])
    m1_ml = np.abs(ARR["m1_Psi_mlg"])
    s0 = np.max(m0_ex)
    s1 = np.max(m1_ex)

    for xv, col, lbl in stations:
        ix = int(np.argmin(np.abs(x_2d - xv)))
        # m=0 on positive side, m=1 on negative side? No: plot both clearly with solid=exact, markers=MLG!
        # Even cleaner: plot m=0 shifted up by +0.0 and m=1 as dashed/dotted? No, plot m=0 on theta>0 and m=1 on theta<0!
        # Wait: let's plot m=0 (left half -theta) vs m=1 (right half +theta) — super readable, zero overlap!
        ax.plot(-th_deg, m0_ex[ix] / s0, color=col, lw=1.9, label=lbl)
        ax.plot(-th_deg[::6], m0_ml[ix, ::6] / s0, "o", color=col, ms=3.5, mfc="white", mew=1.0)
        ax.plot(th_deg, m1_ex[ix] / s1, color=col, lw=1.9)
        ax.plot(th_deg[::6], m1_ml[ix, ::6] / s1, "o", color=col, ms=3.5, mfc="white", mew=1.0)

    ax.axvline(0.0, color=C_SLATE, ls="-", lw=0.9)
    ax.text(-26.0, 1.045, r"$m=0$ (escalar)", ha="center", fontsize=8.0, fontweight="bold", color=C_NAVY)
    ax.text(25.5, 1.045, r"$m=1$ (vórtice Maxwell)", ha="center", fontsize=8.0, fontweight="bold", color=C_TEAL)
    ax.text(0.5, 0.03, "Línea: DOP853 exacto  |  Círculos: MLG analítico", ha="center", va="bottom",
            fontsize=7.2, color=C_SLATE, transform=ax.transAxes,
            bbox=dict(facecolor="white", alpha=0.88, edgecolor="#CBD5E1", lw=0.6, pad=2.0))
    ax.set_xlim(-48, 48)
    ax.set_ylim(-0.08, 1.13)
    ax.set_xlabel(r"$\longleftarrow\ \theta\ (m=0)$ [grados]   |   $\theta\ (m=1)\ \longrightarrow$ [grados]")
    ax.set_ylabel(r"Amplitud normalizada $|\Psi(x,\theta)| / |\Psi|_{\max}$")
    ax.set_title(r"(c) Cortes transversales exacto vs. fórmula cerrada MLG ($\omega r_e=12$)")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.65), frameon=True, framealpha=0.92, fontsize=7.3)
    ax.grid(alpha=0.25)

    # --- (d) Reduced Wavefront Phase Map arg[Psi_exact * exp(-i*omega*x)] for m=1 ---
    ax = axes[1, 1]
    om = 12.0
    env1 = ARR["m1_Psi_exact"] * np.exp(-1j * om * x_2d[:, None])
    ph1 = np.angle(env1)
    # Mirror symmetrically (for m=1, phase on opposite meridian shifts by pi; show magnitude-masked unwrapped excess phase!)
    # Better: plot phase of U_exact(x, theta) for theta in [0, 48 deg] clearly with contour lines of equal phase!
    ph1_sym = np.concatenate([ph1[:, :0:-1], ph1], axis=1).T
    # Actually for m=1, opposite side phi -> phi+pi adds +pi, let's show phase strictly for phi=0 (upper half) and phi=pi (lower half)!
    ph1_lower = np.angle(-env1[:, :0:-1])
    ph1_full = np.concatenate([ph1_lower, ph1], axis=1).T
    im_p = ax.pcolormesh(x_2d, th_sym, ph1_full, shading="auto", cmap="twilight_shifted", vmin=-np.pi, vmax=np.pi)
    ax.plot(x_2d, w_mlg_deg / math.sqrt(2.0), color="black", ls="--", lw=1.2, alpha=0.75)
    ax.plot(x_2d, -w_mlg_deg / math.sqrt(2.0), color="black", ls="--", lw=1.2, alpha=0.75)
    ax.axvline(0.0, color="black", ls=":", lw=1.0, alpha=0.8)
    ax.set_xlim(-70, 70)
    ax.set_ylim(-48, 48)
    ax.set_xlabel(r"Coordenada tortuga $x / r_e$")
    ax.set_ylabel(r"Ángulo polar $\pm\theta$ ($\varphi=0, \pi$) [grados]")
    ax.set_title(r"(d) Fase envolvente $\arg[\Psi_{\mathrm{exact}}^{(m=1)} e^{-i\omega x}]$ (salto $\pi$ en $\theta=0$)")
    cb_p = fig.colorbar(im_p, ax=ax, pad=0.02, shrink=0.92, ticks=[-np.pi, 0, np.pi])
    cb_p.ax.set_yticklabels([r"$-\pi$", r"$0$", r"$+\pi$"])
    cb_p.set_label(r"Fase [rad]", fontsize=8.0)

    for ext in ["pdf", "png"]:
        out = os.path.join(FIG_DIR, f"fig13_v4_beam_2d_exact_vs_mlg.{ext}")
        fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig13_v4_beam_2d_exact_vs_mlg.{pdf,png}")


# =============================================================================
# FIGURE 14: Covariant PDE Residual Convergence, L^2 Infidelity & Fredholm Spectrum
# =============================================================================
def make_fig14():
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.6), constrained_layout=True)

    c0 = V4["beam_3level_comparison"]["m0"]
    c1 = V4["beam_3level_comparison"]["m1"]
    oms = np.array([r["omega"] for r in c0])

    # --- (a) Direct Covariant PDE Residual vs omega*r_e ---
    ax = axes[0, 0]
    res_mlg_0 = np.array([r["pde_res_mlg_tot"] for r in c0])
    res_sp_0 = np.array([r["pde_res_sp"] for r in c0])
    res_mlg_1 = np.array([r["pde_res_mlg_tot"] for r in c1])
    res_sp_1 = np.array([r["pde_res_sp"] for r in c1])

    ax.loglog(oms, res_mlg_1, "o-", color=C_CRIM, lw=1.8, ms=5.5, label=r"MLG cerrado ($m=1$, Maxwell)")
    ax.loglog(oms, res_mlg_0, "s-", color=C_NAVY, lw=1.8, ms=5.5, label=r"MLG cerrado ($m=0$, escalar)")
    ax.loglog(oms, res_sp_1, "^--", color=C_AMBER, lw=1.5, ms=5.5, label=r"Parabólico esférico ($m=1$)")
    ax.loglog(oms, res_sp_0, "v--", color=C_TEAL, lw=1.5, ms=5.5, label=r"Parabólico esférico ($m=0$)")
    # Reference slope (omega*r_e)^-2
    om_ref = np.geomspace(4.5, 23.0, 50)
    ax.loglog(om_ref, 0.014 * om_ref ** (-2), ":", color=C_SLATE, lw=1.3, label=r"Ley asintótica $\propto (\omega r_e)^{-2}$")
    ax.set_xlabel(r"Frecuencia adimensional $\omega r_e$")
    ax.set_ylabel(r"Residuo covariante $\|\nabla_\mu\nabla^\mu\Phi\| / \|\omega^2 f^{-1}\Phi\|$")
    ax.set_title(r"(a) Convergencia del residuo en la EDP covariante completa")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.3)
    ax.grid(True, which="both", alpha=0.22)

    # --- (b) Exit-Mouth L^2 Infidelity 1 - F vs omega*r_e ---
    ax = axes[0, 1]
    inf_mlg_0 = np.array([1.0 - r["fid_exact_vs_mlg"] for r in c0])
    inf_sp_0 = np.array([1.0 - r["fid_exact_vs_sp"] for r in c0])
    inf_mlg_1 = np.array([1.0 - r["fid_exact_vs_mlg"] for r in c1])
    inf_sp_1 = np.array([1.0 - r["fid_exact_vs_sp"] for r in c1])

    ax.loglog(oms, inf_mlg_1, "o-", color=C_CRIM, lw=1.8, ms=5.5, label=r"$1-F(\mathrm{Ex},\mathrm{MLG})$ ($m=1$)")
    ax.loglog(oms, inf_mlg_0, "s-", color=C_NAVY, lw=1.8, ms=5.5, label=r"$1-F(\mathrm{Ex},\mathrm{MLG})$ ($m=0$)")
    ax.loglog(oms, inf_sp_1, "^--", color=C_AMBER, lw=1.5, ms=5.5, label=r"$1-F(\mathrm{Ex},\mathrm{PE})$ ($m=1$)")
    ax.loglog(oms, inf_sp_0, "v--", color=C_TEAL, lw=1.5, ms=5.5, label=r"$1-F(\mathrm{Ex},\mathrm{PE})$ ($m=0$)")
    ax.loglog(om_ref, 0.002 * om_ref ** (-2), ":", color=C_SLATE, lw=1.3, label=r"$\propto (\omega r_e)^{-2}$")
    ax.set_xlabel(r"Frecuencia adimensional $\omega r_e$")
    ax.set_ylabel(r"Infidelidad en boca de salida $1 - F_{L^2}$")
    ax.set_title(r"(b) Error global $L^2$ respecto a onda completa DOP853")
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.3)
    ax.grid(True, which="both", alpha=0.22)

    # --- (c) Partial-Wave Transmission |t_l|^2 & MLG Spectral Support (omega*r_e = 12) ---
    ax = axes[1, 0]
    ls0 = ARR["m0_ls"]
    t0_sq = np.abs(ARR["m0_t_arr"]) ** 2
    w_mlg_0 = np.abs(ARR["m0_c_mlg"]) ** 2
    ls1 = ARR["m1_ls"]
    w_mlg_1 = np.abs(ARR["m1_c_mlg"]) ** 2

    ax.plot(ls0, t0_sq, color=C_SLATE, lw=2.0, label=r"Transmitancia $|t_l(\omega)|^2$ (onda completa)")
    ax.axvline(48.0, color=C_CRIM, ls="--", lw=1.2, label=r"Corte fotónico $l_c \simeq 4\omega r_e = 48$")
    ax.fill_between(ls0, 0.0, w_mlg_0 / np.max(w_mlg_0), color=C_NAVY, alpha=0.28, label=r"Espectro $|c_l^{\mathrm{MLG}}|^2$ ($m=0$, norm.)")
    ax.plot(ls1, w_mlg_1 / np.max(w_mlg_1), color=C_TEAL, lw=1.7, ls="-.", label=r"Espectro $|c_l^{\mathrm{MLG}}|^2$ ($m=1$, norm.)")
    ax.set_xlim(0, 62)
    ax.set_ylim(-0.03, 1.12)
    ax.set_xlabel(r"Momento angular multipolar $l$")
    ax.set_ylabel(r"$|t_l|^2$ y peso espectral normalizado $|c_l|^2 / |c_l|_{\max}^2$")
    ax.set_title(r"(c) Ventana de transmisión perfecta ($T_{\mathrm{MLG}} = 1.000000$, $\omega r_e=12$)")
    ax.legend(loc="center right", frameon=True, framealpha=0.92, fontsize=7.3)
    ax.grid(alpha=0.25)

    # --- (d) Fredholm / Slepian Singular-Value Spectrum eta_k = sigma_k^2 ---
    ax = axes[1, 1]
    k_idx = np.arange(12)
    eta0 = ARR["m0_sv"][:12] ** 2
    eta1 = ARR["m1_sv"][:12] ** 2
    ax.plot(k_idx, eta0, "o-", color=C_NAVY, lw=1.9, ms=6.0, label=r"Operador $\hat{\mathcal{K}}_{\omega,\theta_0}$ ($m=0$, escalar)")
    ax.plot(k_idx, eta1, "s--", color=C_TEAL, lw=1.8, ms=5.5, label=r"Operador $\hat{\mathcal{K}}_{\omega,\theta_0}$ ($m=1$, Maxwell)")
    ax.axhline(0.5, color=C_SLATE, ls=":", lw=1.0)
    ax.set_xlim(-0.3, 11.3)
    ax.set_ylim(-0.04, 1.08)
    ax.set_xticks(k_idx)
    ax.set_xlabel(r"Índice radial del autohaz de Fredholm–Slepian $k$")
    ax.set_ylabel(r"Autovalor de transmisión $\eta_k = \sigma_k^2$")
    ax.set_title(r"(d) Espectro escalón del operador integral de Fredholm ($\omega r_e=12$)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)
    ax.grid(alpha=0.25)

    for ext in ["pdf", "png"]:
        out = os.path.join(FIG_DIR, f"fig14_v4_convergence_and_fredholm.{ext}")
        fig.savefig(out, bbox_inches="tight")
    plt.close(fig)
    print("Saved fig14_v4_convergence_and_fredholm.{pdf,png}")


def main():
    make_fig11()
    make_fig12()
    make_fig13()
    make_fig14()
    print("All 4 v4 mathematical figures generated successfully.")


if __name__ == "__main__":
    main()
