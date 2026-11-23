"""Generate comparison figure of ordering potentials and inner-product measures on the MMP wormhole throat."""
import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.size": 10,
        "axes.labelsize": 10.5,
        "axes.titlesize": 10.5,
        "legend.fontsize": 8.2,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "text.usetex": False,
        "mathtext.fontset": "cm",
    }
)

z = np.linspace(-3.5, 3.5, 600)  # z = s / r_e
sech2 = 1.0 / np.cosh(z) ** 2
tanh2 = np.tanh(z) ** 2

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.2), dpi=300)

# Panel (a): Dimensionless ordering coefficient c(s) = V_ord(s) / [(hbar^2 / (2 m r_e^2)) N(s)]
ax1.axhline(0.0, color="#555555", ls=":", lw=1.4, label=r"Covariant divergence $\nabla\!\cdot\!(N\nabla)$: $0$")
ax1.plot(
    z,
    np.full_like(z, -0.25),
    color="#1b4f72",
    lw=2.3,
    label=r"Dirac FW $\mathcal{O}(1/m)$ & Flat Weyl ($s, x$): $-\frac{1}{4}$",
)
ax1.plot(
    z,
    0.25 * tanh2,
    color="#b03a2e",
    lw=2.3,
    label=r"4D Klein–Gordon $\mathcal{O}(1/m)$: $+\frac{1}{4}\tanh^2(s/r_e)$",
)
ax1.plot(
    z,
    -0.25 - 0.25 * sech2,
    color="#117864",
    lw=1.9,
    ls="--",
    label=r"Covariant sandwich $N^{1/2}\Delta_{\mathrm{LB}}N^{1/2}$: $-\frac{1}{4}-\frac{1}{4}\mathrm{sech}^2$",
)
ax1.plot(
    z,
    np.full_like(z, -0.50),
    color="#7d3c98",
    lw=1.6,
    ls="-.",
    label=r"Covariant anticommutator $\frac{1}{2}\{N,\Delta_{\mathrm{LB}}\}$: $-\frac{1}{2}$",
)
ax1.plot(
    z,
    -0.75 + 0.5 * sech2,
    color="#d35400",
    lw=1.9,
    ls=(0, (3, 1, 1, 1)),
    label=r"Naive flat Weyl in $\rho$ (artifact!): $-\frac{3}{4}+\frac{1}{2}\mathrm{sech}^2$",
)

ax1.set_xlabel(r"Proper radial coordinate $s / r_e = \mathrm{arsinh}\,\rho$")
ax1.set_ylabel(r"$\Delta V_{\mathrm{ord}}(s)\,/\,[\frac{\hbar^2}{2 m r_e^2} N(s)]$")
ax1.set_title(r"(a) Ordering Potentials in MMP $\mathrm{AdS}_2\!\times\!S^2$ Throat")
ax1.set_xlim(-3.5, 3.5)
ax1.set_ylim(-1.42, 0.42)
ax1.grid(True, alpha=0.25)
ax1.legend(loc="lower center", frameon=True, framealpha=0.96, ncol=1, fontsize=7.5)

# Panel (b): Measure weights across the throat in rho-coordinates (normalized at rho = 0)
w_g4_norm = np.ones_like(z)
w_gam_norm = 1.0 / np.cosh(z)
w_kg_norm = 1.0 / np.cosh(z) ** 2

ax2.semilogy(
    z,
    w_g4_norm,
    color="#7f8c8d",
    lw=2.0,
    ls="--",
    label=r"$w_{\mathrm{4D}} = \sqrt{-g} \propto (1+\rho^2)^0$ (non-conserved!)",
)
ax2.semilogy(
    z,
    w_gam_norm,
    color="#1b4f72",
    lw=2.3,
    label=r"$w_{\mathrm{Dirac}} = \sqrt{\gamma} \propto (1+\rho^2)^{-1/2}$ (Dirac / NR)",
)
ax2.semilogy(
    z,
    w_kg_norm,
    color="#b03a2e",
    lw=2.3,
    label=r"$w_{\mathrm{KG}} = \sqrt{\gamma}/N \propto (1+\rho^2)^{-1}$ (Klein–Gordon)",
)
ax2.fill_between(z, w_kg_norm, w_g4_norm, color="#f5cba7", alpha=0.18)

ax2.annotate(
    r"Discrepancy $\sim N(\rho)/N(0) \sim \ell/r_e \sim q \gg 1$",
    xy=(2.5, 1.0 / np.cosh(2.5)),
    xytext=(-0.35, 0.0045),
    arrowprops=dict(arrowstyle="->", color="#333333", lw=1.0),
    fontsize=8.3,
    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#bbbbbb"),
)

ax2.set_xlabel(r"Proper radial coordinate $s / r_e = \mathrm{arsinh}\,\rho$")
ax2.set_ylabel(r"Normalized measure $W(\rho)/W(0)$ (in $\rho$-chart)")
ax2.set_title(r"(b) Inner-Product Measure Divergence Across Throat")
ax2.set_xlim(-3.5, 3.5)
ax2.set_ylim(5e-4, 2.5)
ax2.grid(True, which="both", alpha=0.25)
ax2.legend(loc="lower left", frameon=True, framealpha=0.95, fontsize=7.9)

plt.tight_layout(pad=1.2)
out_dir = os.path.dirname(os.path.abspath(__file__))
out_path = os.path.join(out_dir, "ordering_and_measures_mmp.pdf")
plt.savefig(out_path, bbox_inches="tight")
print("Saved figure to:", out_path)
