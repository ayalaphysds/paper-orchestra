# Haz de Maldacena — Modos y Propagación Coherente en el Agujero de Gusano Transitable 4D de Maldacena–Milekhin–Popov

Este directorio contiene la derivación simbólica, la resolución numérica de alta precisión, la auditoría de residuos y convergencia, las figuras de publicación y el *walkthrough* completo del perfil/modo de un haz (**Haz de Maldacena**) que atraviesa el agujero de gusano transitable cuadridimensional de **Maldacena, Milekhin & Popov** (*Class. Quant. Grav.* **40**, 155016, 2023).

---

## Estructura del proyecto

```text
Haz de Maldacena/
├── README.md                              # Guía de estructura, física y reproducción
├── walkthrough_haz_de_maldacena.md        # Informe completo con ecuaciones, tablas y análisis
├── scripts/
│   ├── 01_symbolic_derivation_mmp.py      # 5 suites de verificación simbólica en SymPy
│   ├── 02_solve_maldacena_beam.py         # Solucionador DOP853 por paridad Z2, resonancias y haz 2D
│   └── 03_generate_plots.py               # Generación de las 4 figuras (PDF + PNG 300 DPI)
├── results/
│   ├── symbolic_derivation_results.json   # Salidas exactas de las 5 suites simbólicas
│   ├── maldacena_beam_results.json        # Resonancias, overlaps AdS2, residuos y convergencia
│   └── maldacena_beam_arrays.npz          # Arreglos numéricos para reproducir los gráficos
└── figures/
    ├── fig1_geometry_and_potential.{pdf,png}
    ├── fig2_transmission_resonances.{pdf,png}
    ├── fig3_mode_amplitude_phase.{pdf,png}
    └── fig4_beam_2d_and_convergence.{pdf,png}
```

---

## Resumen físico y numérico (parámetros de referencia: $r_e = 1$, $\ell/r_e = 20$)

- **Métrica global $C^\infty$ sin horizontes ($\mathbb{Z}_2$-simétrica):** interpolación suave y analítica en $\rho \in (-\infty, +\infty)$ entre la garganta $\mathrm{AdS}_2 \times S^2$ retroalimentada de MMP ($\alpha = 4 r_e / (\pi\ell) \approx 0.06366$, *flare-out* $R''(0) = 4 r_e^2/(\pi\ell) > 0$, lapso estrictamente positivo $f(0) > 0$) y las dos bocas asintóticamente planas de Reissner–Nordström sub-extremales ($A_{\mathrm{RN}}(R) = (1 - r_e/R)^2 + r_e^3/(\ell^2 R)$).
- **Ecuaciones de onda maestras en coordenada tortuga $r_*$:**
  - Escalar covariante $\Box_g \Phi = 0$ ($s=0, l \ge 0$): $V_{\mathrm{eff}}^{(0,l)} = f \frac{l(l+1)}{R^2} + \frac{R''(r_*)}{R}$.
  - Maxwell covariante $\nabla_\mu F^{\mu\nu} = 0$ ($s=1, l \ge 1$, TE/TM): $V_{\mathrm{eff}}^{(1,l)} = f \frac{l(l+1)}{R^2}$ (cancelación idéntica de $R''(r_*)/R$ por invariancia conforme 4D).
- **Resonancias Fabry–Pérot exactas ($s=1, l=1$):** 7 modos completos ($n = 0 \dots 6$) bajo la barrera fotónica ($\omega_{\mathrm{bar}} \approx 0.3544$), desde $\omega_0 = 0.092735$ ($Q_0 = 2.05\times 10^6$) hasta $\omega_6 = 0.328115$ ($Q_6 = 59.4$), todos con transmisión unitaria $|\mathcal{T}(\omega_n)|^2 = 1.000000000000$ y coincidencia del $99.83\%$ ($n=0$) y $97.99\%$ ($n=2$) con los modos analíticos exactos de Gegenbauer en $\mathrm{AdS}_2 \times S^2$.
- **Auditoría numérica:**
  - Concordancia independiente entre el solucionador por paridad $\mathbb{Z}_2$ y la integración directa de dominio completo: $|\mathcal{T}_{\mathbb{Z}_2} - \mathcal{T}_{\mathrm{full}}| = 2.68\times 10^{-14}$ ($\omega = 0.55$) y $2.33\times 10^{-13}$ (resonancia $n=5$).
  - Conservación del Wronskiano de corriente $J(r_*) = \mathrm{Im}(\Psi^* \Psi')$: error relativo $\le 1.33\times 10^{-12}$.
  - Residuo de la EDO en diferencias finitas: órdenes empíricos $p = 3.97\text{–}4.00$ (4.º orden) y $p = 5.87\text{–}5.98$ (6.º orden), alcanzando un residuo $L^2$ relativo de $1.94\times 10^{-10}$ ($N=4001$).
  - Filtrado de apertura gravitacional del haz 2D ($\omega_{\mathrm{beam}} = 0.70$, corte $l_c \approx 4 r_e \omega = 2.8$): transmisión plena para $l = 0, 1, 2$ y extinción exponencial para $l \ge 3$, preservando el núcleo oscuro axial de un vórtice OAM ($m=1$) al cruzar la garganta.

---

## Reproducción paso a paso (Windows PowerShell)

Requisitos: Python 3.10+ con `sympy`, `numpy`, `scipy`, `matplotlib`.

Desde la raíz del repositorio (`paper-orchestra`):

```powershell
python "Paper with Marco\Haz de Maldacena\scripts\01_symbolic_derivation_mmp.py"
python -u "Paper with Marco\Haz de Maldacena\scripts\02_solve_maldacena_beam.py"
python "Paper with Marco\Haz de Maldacena\scripts\03_generate_plots.py"
```

Todos los resultados verificados se escriben automáticamente en `results/` y las figuras en `figures/`.
