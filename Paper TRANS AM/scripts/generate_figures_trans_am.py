"""
Publication-Grade Vector PDF Figure Generator for Paper TRANS AM.
Reads audited benchmarks from verify_trans_am_results.json and generates
4 Optica/APS-accessible vector figures in Paper TRANS AM/figures/.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT.parent / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)
DATA = json.loads((ROOT / "verify_trans_am_results.json").read_text(encoding="utf-8"))

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 10,
        "axes.titlesize": 10.5,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "lines.linewidth": 1.8,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.04,
    }
)

# Colorblind-safe Okabe-Ito palette
NAVY = "#0072B2"
VERM = "#D55E00"
TEAL = "#009E73"
PURP = "#CC79A7"
GOLD = "#E69F00"
SLATE = "#444444"


def fig1_spectral_purging() -> None:
    """Fig. 1: Continuous Field-X purging (uniform vs Gaussian vs N=6 NLI) & cavity comb."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))

    u = np.linspace(0.0, 6.0, 3001)
    x = u**2
    I_unif = np.sinc(x / (2.0 * np.pi)) ** 2

    sz = 1.0 / 6.0
    z_pts = np.linspace(-0.5, 0.5, 2501)
    w_g = np.exp(-0.5 * (z_pts / sz) ** 2)
    w_g /= np.trapezoid(w_g, z_pts)
    I_gauss = np.abs(np.trapezoid(w_g[None, :] * np.exp(1j * x[:, None] * z_pts[None, :]), z_pts, axis=1)) ** 2
    I_gauss_an = np.exp(-((sz * x) ** 2))

    N_z = 6
    s_seg = np.sinc(x / (4.0 * N_z * np.pi))
    num = np.sin(0.5 * x)
    den = N_z * np.sin(0.5 * x / N_z)
    arr = np.divide(num, den, out=np.ones_like(num), where=np.abs(den) >= 1e-12)
    I_nli = (s_seg * arr) ** 2

    eps = 1e-8
    ax1.plot(u, 10 * np.log10(np.maximum(I_unif, eps)), color=SLATE, ls="--", label="Uniforme ($-13.3\\,\\mathrm{dB}$ lóbulo)")
    ax1.plot(u, 10 * np.log10(np.maximum(I_nli, eps)), color=TEAL, ls=":", lw=1.6, label="Interferómetro $N=6$ zonas")
    ax1.plot(u, 10 * np.log10(np.maximum(I_gauss, eps)), color=NAVY, lw=2.0, label="Apodizado gaussiano ($\\sigma_z=L/6$)")
    ax1.plot(u, 10 * np.log10(np.maximum(I_gauss_an, eps)), color=VERM, ls="-.", lw=1.3, label="Supergaussiana $\\exp(-\\sigma_z^2\\beta_2^2\\delta\\omega^4)$")
    ax1.set_ylim(-65, 3)
    ax1.set_xlim(0, 6.0)
    ax1.set_xlabel(r"Desintonía adimensional $u = \sqrt{|\beta_2|L}\,|\delta\omega|$")
    ax1.set_ylabel(r"Supresión $|\Phi_X(u)|^2$ (dB)")
    ax1.set_title(r"(a) Purga en onda viajera ($\Delta k_{\mathrm{eff}} = -\beta_2\delta\omega^2$)")
    ax1.legend(loc="lower left", framealpha=0.92)

    # Panel (b): Dispersive cavity non-degenerate suppression & zeta(4) purity bound
    rho_arr = np.logspace(0, 1.8, 300)
    m_arr = np.arange(1, 2001, dtype=float)
    leak_exact = np.array([0.5 * np.sum(1.0 / (1.0 + (m_arr**4) * (r**2))) for r in rho_arr])
    leak_bound = (math.pi**4) / (180.0 * rho_arr**2)
    ax2.loglog(rho_arr, leak_exact, color=NAVY, lw=2.0, label=r"Fuga exacta $\mathcal{L}(\rho) = \frac{1}{2}\sum_{m\geq 1}(1+m^4\rho^2)^{-1}$")
    ax2.loglog(rho_arr, leak_bound, color=VERM, ls="--", lw=1.6, label=r"Cota analítica $\frac{\pi^4}{180\,\rho^2}$")
    ax2.axhline(0.01, color=TEAL, ls=":", lw=1.3, label=r"Pureza $\mathcal{P}_{\mathrm{deg}} > 99\%$ ($\mathcal{L} < 10^{-2}$)")
    ax2.scatter([10.0, 20.0], [DATA["phase_matching_purging"]["dispersive_cavity_comb"]["10"]["total_nondeg_leakage_ratio"],
                              DATA["phase_matching_purging"]["dispersive_cavity_comb"]["20"]["total_nondeg_leakage_ratio"]],
                color=GOLD, edgecolor="k", zorder=5, s=38, label=r"Puntos $\rho = 10, 20$")
    ax2.set_xlabel(r"Razón dispersión/ancho de línea $\rho = |D_2|/\kappa_d$")
    ax2.set_ylabel(r"Fuga no degenerada relativa $\mathcal{L}(\rho)$")
    ax2.set_title(r"(b) Purga resonante en cavidad dispersiva")
    ax2.set_ylim(1e-4, 1.0)
    ax2.legend(loc="lower left", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_spectral_purging.pdf")
    plt.close(fig)


def fig2_unitary_rabi_and_fock_ceiling() -> None:
    """Fig. 2: Unitary trilinear Rabi burst |1_p> -> |2_0> vs squeezed vacuum ceiling & multimode leakage."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))

    # Panel (a): Time evolution at D2/g = 20 vs n_p=2 vs squeezed vacuum ceiling
    g = 1.0
    t_pi2 = math.pi / (2.0 * math.sqrt(2.0) * g)
    ts = np.linspace(0.0, 2.2 * t_pi2, 400)
    M = 20
    D2 = 20.0 * g
    dim = M + 2
    H = np.zeros((dim, dim), dtype=np.complex128)
    H[0, 1] = H[1, 0] = math.sqrt(2.0) * g
    for m in range(1, M + 1):
        H[0, m + 1] = H[m + 1, 0] = g
        H[m + 1, m + 1] = (m**2) * D2
    evals, evecs = np.linalg.eigh(H)
    psi0 = np.zeros(dim, dtype=np.complex128)
    psi0[0] = 1.0
    c0 = evecs.conj().T @ psi0

    p_pump = np.empty_like(ts)
    p_deg = np.empty_like(ts)
    p_nondeg = np.empty_like(ts)
    for i, t in enumerate(ts):
        psi_t = evecs @ (np.exp(-1j * evals * t) * c0)
        p_pump[i] = abs(psi_t[0]) ** 2
        p_deg[i] = abs(psi_t[1]) ** 2
        p_nondeg[i] = np.sum(np.abs(psi_t[2:]) ** 2)

    ax1.plot(ts / t_pi2, p_deg, color=NAVY, lw=2.1, label=r"$P(|0_p, 2_0\rangle)$ ($D_2/g = 20$)")
    ax1.plot(ts / t_pi2, p_pump, color=SLATE, ls="--", label=r"$P(|1_p, \mathrm{vac}\rangle)$")
    ax1.plot(ts / t_pi2, p_nondeg * 100.0, color=VERM, ls=":", lw=1.7, label=r"$100\times P_{\mathrm{no\text{-}deg}}$")
    ax1.axhline(1.0 / (3.0 * math.sqrt(3.0)), color=PURP, ls="-.", lw=1.5, label=r"Techo vacío comprimido ($19.25\%$)")
    ax1.axvline(1.0, color=TEAL, ls=":", lw=1.2)
    ax1.scatter([1.0], [0.99638], color=GOLD, edgecolor="k", zorder=5, s=40)
    ax1.set_xlabel(r"Área de pulso normalizada $\mathcal{A}/\mathcal{A}_*$ ($\mathcal{A}_* = \pi/(2\sqrt{2})$)")
    ax1.set_ylabel("Probabilidad de población")
    ax1.set_title(r"(a) Dinámica trilineal unitaria ($n_p = 1$, $M = 20$ pares)")
    ax1.set_xlim(0, 2.2)
    ax1.set_ylim(-0.02, 1.06)
    ax1.legend(loc="center right", framealpha=0.92)

    # Panel (b): Degenerate conversion & non-degenerate leakage vs D2/g at A = A_*
    ratios = np.logspace(0.0, 1.75, 45)
    p_deg_r = []
    p_nd_r = []
    for r in ratios:
        H_r = np.zeros((dim, dim), dtype=np.complex128)
        H_r[0, 1] = H_r[1, 0] = math.sqrt(2.0) * g
        for m in range(1, M + 1):
            H_r[0, m + 1] = H_r[m + 1, 0] = g
            H_r[m + 1, m + 1] = (m**2) * r * g
        ev, ec = np.linalg.eigh(H_r)
        psi_T = ec @ (np.exp(-1j * ev * t_pi2) * (ec.conj().T @ psi0))
        p_deg_r.append(abs(psi_T[1]) ** 2)
        p_nd_r.append(float(np.sum(np.abs(psi_T[2:]) ** 2)))

    ax2.loglog(ratios, 1.0 - np.array(p_deg_r), color=NAVY, lw=2.0, label=r"Infidelidad total $1 - P(|2_0\rangle)$")
    ax2.loglog(ratios, p_nd_r, color=VERM, lw=1.8, label=r"Fuga no degenerada $P_{\mathrm{no\text{-}deg}}$")
    ax2.loglog(ratios, (math.pi**4 / 90.0) / (ratios**2), color=TEAL, ls="--", lw=1.5, label=r"Asintótico $\frac{\pi^4}{90}(g/D_2)^2$")
    ax2.set_xlabel(r"Razón dispersión/acoplamiento $|D_2|/g$")
    ax2.set_ylabel(r"Error / Fuga en $\mathcal{A} = \mathcal{A}_*$")
    ax2.set_title(r"(b) Convergencia al estado de Fock puro $|2_{\omega/2}\rangle$")
    ax2.set_ylim(1e-4, 1.0)
    ax2.legend(loc="lower left", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_unitary_rabi_fock.pdf")
    plt.close(fig)


def fig3_impedance_matching_and_schmidt() -> None:
    """Fig. 3: One-way impedance-matched cavity conversion, wavepacket bandwidth, and Schmidt purity trade-off."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))

    # Panel (a): Conversion efficiency vs C_nl for lossless & lossy external coupling + Kerr detuning
    c_grid = np.logspace(-1.5, 1.5, 400)
    eta_ideal = 4.0 * c_grid / ((1.0 + c_grid) ** 2)
    eta_loss95 = (0.95**3) * eta_ideal  # kp_ext/kp = kd_ext/kd = 0.95
    eta_kerr05 = 4.0 * c_grid / ((1.0 + c_grid) ** 2 + 0.25 * (1.0 - 0.0) ** 2)
    # Exact Kerr detuning at DK/kd = 0.5 for arbitrary C_nl:
    # denom = kp/2 + (C_nl*kp/2)/(1 + i*DK/kd) -> r = 1 - 2/(1 + C_nl/(1 + i*0.5))
    r_k05 = 1.0 - 2.0 / (1.0 + c_grid / (1.0 + 0.5j))
    eta_kerr05 = 1.0 - np.abs(r_k05) ** 2

    ax1.semilogx(c_grid, eta_ideal, color=NAVY, lw=2.1, label=r"Ideal sin pérdidas ($\Delta_K = 0$)")
    ax1.semilogx(c_grid, eta_kerr05, color=VERM, ls="--", lw=1.7, label=r"Desintonía Kerr $\Delta_K/\kappa_d = 0.5$")
    ax1.semilogx(c_grid, eta_loss95, color=TEAL, ls="-.", lw=1.7, label=r"Pérdida interna ($\eta_{\mathrm{ext}} = 0.95$)")
    ax1.axvline(1.0, color=SLATE, ls=":", lw=1.2)
    ax1.scatter([1.0], [1.0], color=GOLD, edgecolor="k", zorder=5, s=42, label=r"Adaptación exacta $C_{\mathrm{nl}} = 1$")
    ax1.set_xlabel(r"Cooperatividad no lineal $C_{\mathrm{nl}} = 4 g_0^2 / (\kappa_p \kappa_d)$")
    ax1.set_ylabel(r"Eficiencia de conversión $\eta_{1\to 2}(0)$")
    ax1.set_title(r"(a) Conversión unidireccional sin reconversión")
    ax1.set_ylim(0, 1.06)
    ax1.legend(loc="lower center", framealpha=0.92)

    # Panel (b): Trade-off between wavepacket conversion efficiency and output Schmidt purity
    sp_vals = np.array([0.1, 0.25, 0.5, 1.0, 2.0, 4.0])
    kp = 1.0
    kd = 1.0
    g = 0.5 * math.sqrt(kp * kd)
    eta_wp = []
    for sp_w in sp_vals:
        def integ(dp):
            denom = (kp / 2.0 - 1j * dp) + 2.0 * (g**2) / (kd - 1j * dp)
            rp = 1.0 - kp / denom
            w = math.exp(-0.5 * (dp / sp_w) ** 2) / (math.sqrt(2.0 * math.pi) * sp_w)
            return w * (1.0 - abs(rp) ** 2)
        val, _ = quad(integ, -12.0 * sp_w, 12.0 * sp_w, limit=200)
        eta_wp.append(val)

    pur_vals = [DATA["cavity_scattering_lindblad"]["output_schmidt_purity"][str(s)]["spectral_purity"] for s in sp_vals]
    ax2.semilogx(sp_vals, eta_wp, "o-", color=NAVY, lw=2.0, ms=5.5, label=r"Eficiencia media $\bar{\eta}_{1\to 2}$ ($\kappa_d=\kappa_p$)")
    ax2.semilogx(sp_vals, pur_vals, "s--", color=VERM, lw=2.0, ms=5.5, label=r"Pureza espectral de Schmidt $P_{\mathrm{spec}} = K^{-1}$")
    ax2.axvspan(0.25, 0.55, color=TEAL, alpha=0.12, label="Ventana de compromiso óptimo")
    ax2.set_xlabel(r"Ancho espectral del fotón incidente $\sigma_p / \kappa_d$")
    ax2.set_ylabel(r"Eficiencia $\bar{\eta}_{1\to 2}$ / Pureza $P_{\mathrm{spec}}$")
    ax2.set_title(r"(b) Compromiso eficiencia--separabilidad ($C_{\mathrm{nl}} = 1$)")
    ax2.set_ylim(0, 1.06)
    ax2.legend(loc="center right", framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_impedance_schmidt.pdf")
    plt.close(fig)


def fig4_stability_and_phase_diagram() -> None:
    """Fig. 4: 2D Trans-Am operating phase diagram (C_nl, D2/kd) & n_p=1 vs n_p=2 photon-number selectivity."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.6))

    # Panel (a): 2D contour map of degenerate conversion efficiency eta_deg(C_nl, rho)
    c_vals = np.logspace(-1.0, 1.0, 120)
    rho_vals = np.logspace(-0.3, 1.7, 120)
    C_grid, R_grid = np.meshgrid(c_vals, rho_vals)
    m_arr = np.arange(1, 60, dtype=float)
    kp = 1.0
    kd = 2.0
    # Vectorized self-energy calculation
    eta_deg_map = np.zeros_like(C_grid)
    for j in range(len(rho_vals)):
        rho = rho_vals[j]
        D2 = rho * kd
        # Ratio sig_nondeg / sig_0 = 0.5 * sum 1/(1 + i m^2 rho)
        fac = 0.5 * np.sum(1.0 / (1.0 + 1j * (m_arr**2) * rho))
        for i in range(len(c_vals)):
            c = c_vals[i]
            sig0 = 0.5 * c * kp
            sig_nd = sig0 * fac
            rp = 1.0 - kp / (0.5 * kp + sig0 + sig_nd)
            eta_tot = 1.0 - abs(rp) ** 2
            p_deg = 1.0 / (1.0 + np.real(fac))
            eta_deg_map[j, i] = eta_tot * p_deg

    cf = ax1.contourf(C_grid, R_grid, eta_deg_map, levels=np.linspace(0.0, 1.0, 21), cmap="viridis")
    cs = ax1.contour(C_grid, R_grid, eta_deg_map, levels=[0.80, 0.90, 0.95, 0.99], colors="white", linewidths=1.1)
    ax1.clabel(cs, fmt="%.2f", fontsize=7.5)
    ax1.scatter([1.0], [10.0], color=GOLD, edgecolor="k", s=65, marker="*", zorder=6, label=r"cQED ($C_{\mathrm{nl}}=1, \rho=10$)")
    ax1.scatter([0.15], [15.0], color=VERM, edgecolor="k", s=40, marker="D", zorder=6, label=r"Nanofotónica ($C_{\mathrm{nl}}\lesssim 0.15$)")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel(r"Cooperatividad no lineal $C_{\mathrm{nl}} = 4g_0^2/(\kappa_p\kappa_d)$")
    ax1.set_ylabel(r"Selectividad dispersiva $\rho = |D_2|/\kappa_d$")
    ax1.set_title(r"(a) Diagrama de fase «Trans-Am»: $\eta_{\mathrm{deg}} = \eta_{\mathrm{tot}}\mathcal{P}_{\mathrm{deg}}$")
    ax1.legend(loc="lower left", framealpha=0.92, fontsize=7.5)
    cb = fig.colorbar(cf, ax=ax1, pad=0.02)
    cb.set_label(r"$\eta_{\mathrm{deg}}$")

    # Panel (b): Photon-number selectivity: n_p = 1 vs n_p = 2 trilinear dynamics
    t_pi2 = math.pi / (2.0 * math.sqrt(2.0))
    ts = np.linspace(0.0, 2.0 * t_pi2, 300)
    H3 = np.array(
        [[0.0, 2.0, 0.0], [2.0, 0.0, 2.0 * math.sqrt(3.0)], [0.0, 2.0 * math.sqrt(3.0), 0.0]],
        dtype=np.complex128,
    )
    ev3, ec3 = np.linalg.eigh(H3)
    psi2_0 = np.array([1.0, 0.0, 0.0], dtype=np.complex128)
    c2_0 = ec3.conj().T @ psi2_0

    p1_conv = np.sin(math.sqrt(2.0) * ts) ** 2
    p2_full = np.empty_like(ts)
    p2_half = np.empty_like(ts)
    p2_rem = np.empty_like(ts)
    for i, t in enumerate(ts):
        v = ec3 @ (np.exp(-1j * ev3 * t) * c2_0)
        p2_rem[i] = abs(v[0]) ** 2
        p2_half[i] = abs(v[1]) ** 2
        p2_full[i] = abs(v[2]) ** 2

    ax2.plot(ts / t_pi2, p1_conv, color=NAVY, lw=2.1, label=r"$n_p=1$: $P(|0_p,2_0\rangle)$ (determinista)")
    ax2.plot(ts / t_pi2, p2_full, color=VERM, ls="--", lw=1.8, label=r"$n_p=2$: $P(|0_p,4_0\rangle)$")
    ax2.plot(ts / t_pi2, p2_half, color=TEAL, ls="-.", lw=1.6, label=r"$n_p=2$: $P(|1_p,2_0\rangle)$")
    ax2.plot(ts / t_pi2, p2_rem, color=SLATE, ls=":", lw=1.5, label=r"$n_p=2$: $P(|2_p,0_0\rangle)$")
    ax2.axvline(1.0, color=GOLD, ls="--", lw=1.3)
    ax2.set_xlabel(r"Área de pulso $\mathcal{A}/\mathcal{A}_*$")
    ax2.set_ylabel("Probabilidad de Fock")
    ax2.set_title(r"(b) Selectividad al número de fotones ($n_p=1$ vs.\ $n_p=2$)")
    ax2.set_xlim(0, 2.0)
    ax2.set_ylim(-0.02, 1.06)
    ax2.legend(loc="upper right", framealpha=0.92, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_phase_diagram_selectivity.pdf")
    plt.close(fig)


def main() -> None:
    fig1_spectral_purging()
    fig2_unitary_rabi_and_fock_ceiling()
    fig3_impedance_matching_and_schmidt()
    fig4_stability_and_phase_diagram()
    print("Generated all 4 vector PDF figures in", FIG_DIR)


if __name__ == "__main__":
    main()
