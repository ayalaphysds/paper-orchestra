# Walkthrough — Haz de Maldacena en el Agujero de Gusano Transitable 4D de Maldacena–Milekhin–Popov (2023)

Este informe documenta la derivación simbólica, la resolución numérica de alta precisión, la verificación de residuos y convergencia, y los resultados gráficos del perfil/modo coherente de un haz (**Haz de Maldacena**) que atraviesa el agujero de gusano transitable cuadridimensional de Maldacena, Milekhin y Popov (*Class. Quant. Grav.* **40**, 155016, 2023).

---

## 1. Métrica global $C^\infty$ sin horizontes y parámetros físicos

Partiendo de la geometría de dos bocas de Reissner–Nordström (RN) magnéticamente cargadas casi extremales conectadas por una garganta $\mathrm{AdS}_2 \times S^2$ sostenida por energía negativa de Casimir de fermiones sin masa (MMP 2023, Ecs. 5.18–5.19 y 5.32–5.37), construimos una **carta global analítica $C^\infty$ y $\mathbb{Z}_2$-simétrica** en $\rho \in (-\infty, +\infty)$ en unidades $r_e = 1, c = 1$ con relación de aspecto $\ell / r_e = 20$:

$$\mathrm{d}s^2 = -f(\rho)\,\mathrm{d}t^2 + h(\rho)\,\mathrm{d}\rho^2 + R(\rho)^2\,\mathrm{d}\Omega_2^2$$

con funciones métricas exactas:

$$R(\rho) = r_e\!\left[1 + \frac{2 r_e}{\pi\ell}\bigl(1 + \rho\arctan\rho\bigr)\right], \qquad f(\rho) = \frac{r_e^2}{\ell^2}\,\frac{\rho^2 + R(\rho)/r_e}{\bigl(R(\rho)/r_e\bigr)^2}, \qquad h(\rho) = \frac{(r_e^2/\ell)^2}{f(\rho)}$$

y coordenada tortuga conforme global $\mathrm{d}r_* = J(\rho)\,\mathrm{d}\rho$ donde $J(\rho) = \sqrt{h/f} = \ell\,\frac{(R/r_e)^2}{\rho^2 + R/r_e}$, de modo que:

$$\mathrm{d}s^2 = f(r_*)\bigl(-\mathrm{d}t^2 + \mathrm{d}r_*^2\bigr) + R(r_*)^2\,\mathrm{d}\Omega_2^2, \qquad r_* \in (-\infty, +\infty).$$

| Propiedad geométrica | Expresión analítica exacta | Valor ($\ell/r_e = 20$) | Verificación |
| :--- | :--- | :--- | :--- |
| Parámetro de empalme MMP | $\alpha = \dfrac{4 r_e}{\pi\ell}$ | $0.063662$ | SymPy Suite 1 (`PASS`) |
| Parámetro de masa RN | $\varepsilon = -\dfrac{r_e^3}{2\ell^2}$ | $-1.25\times 10^{-3}$ | SymPy Suite 1 (`PASS`) |
| Radio en la garganta ($\rho=0$) | $R(0) = r_e + \dfrac{2 r_e^2}{\pi\ell}$ | $1.031831\,r_e$ | SymPy Suite 2 (`PASS`) |
| Condición de *flare-out* | $R'(0) = 0,\; R''(0) = \dfrac{4 r_e^2}{\pi\ell} > 0$ | $+0.063662\,r_e$ | SymPy Suite 2 (`PASS`) |
| Ausencia de horizontes | $f(0) = \dfrac{\pi r_e^2}{\ell(\pi\ell + 2 r_e)} > 0$ | $2.4229\times 10^{-3}$ | SymPy Suite 2 (`PASS`) |
| Empalme asintótico RN | $f_{\mathrm{glob}}(R) - A_{\mathrm{RN}}(R) = 0$ | $0$ (idéntico) | SymPy Suite 2 (`PASS`) |
| Esferas de fotones simétricas | $R_{\mathrm{ph}} \approx 2 r_e$ | $R_{\mathrm{ph}} = 2.0052\,r_e,\; r_{*,\mathrm{ph}} = \pm 37.155\,r_e$ | Numérico (`PASS`) |

---

## 2. Ecuaciones maestras covariantes y verificación simbólica (SymPy)

En `scripts/01_symbolic_derivation_mmp.py` se ejecutaron **5 suites simbólicas independientes** (resultados en `results/symbolic_derivation_results.json`):

1. **Suite 1 — Curvatura y empalme MMP:** $R^{(4)} = 0$ en $\mathrm{AdS}_2 \times S^2$, $R^{(4)} = 0 + \mathcal{O}(\alpha^2)$ en la garganta MMP retroalimentada, $R^{(4)} = 0$ en la boca RN sub-extremal, empalme $\alpha = 4 r_e/(\pi\ell)$ y barrera fotónica extremal $r_{\mathrm{ph}} = 2 r_e$, $V_{\mathrm{EM}}/(l(l+1)) = 1/(16 r_e^2)$.
2. **Suite 2 — Regularidad global $C^\infty$:** *flare-out* estricto, ausencia de horizontes $f(0) > 0$, simetría $\mathbb{Z}_2$ exacta con defecto $(0,0,0)$ e identidad exacta $f_{\mathrm{glob}}(R) = A_{\mathrm{RN}}(R)$.
3. **Suite 3 — Onda escalar covariante ($\Box_g \Phi = 0$, $s = 0, l \ge 0$):** con $\Phi = \frac{\Psi(r_*)}{R(r_*)} Y_{lm}(\theta,\phi) e^{-i\omega t}$, residuo simbólico `0`:
   $$\left[-\frac{\mathrm{d}^2}{\mathrm{d}r_*^2} + V_{\mathrm{eff}}^{(0,l)}(r_*)\right]\Psi(r_*) = \omega^2\,\Psi(r_*), \qquad V_{\mathrm{eff}}^{(0,l)}(r_*) = f(r_*)\frac{l(l+1)}{R(r_*)^2} + \frac{R''(r_*)}{R(r_*)}.$$
4. **Suite 4 — Ecuaciones covariantes de Maxwell ($\nabla_\mu F^{\mu\nu} = 0$, $s = 1, l \ge 1$):** con $A_\phi = \Psi_{\mathrm{EM}}(r_*) \sin\theta\,\partial_\theta Y_{lm}(\theta,\phi) e^{-i\omega t}$ (y dualidad EM 4D para modos TM), componentes $\nu = t, r_*, \theta$ idénticamente cero y residuo simbólico `0`:
   $$\left[-\frac{\mathrm{d}^2}{\mathrm{d}r_*^2} + V_{\mathrm{eff}}^{(1,l)}(r_*)\right]\Psi_{\mathrm{EM}}(r_*) = \omega^2\,\Psi_{\mathrm{EM}}(r_*), \qquad V_{\mathrm{eff}}^{(1,l)}(r_*) = f(r_*)\frac{l(l+1)}{R(r_*)^2}.$$
   El término $R''(r_*)/R$ se cancela idénticamente por invariancia conforme de Maxwell en 4D.
5. **Suite 5 — Modos analíticos exactos en $\mathrm{AdS}_2 \times S^2$:** 8 modos exactos de Gegenbauer ($l=1,2$; $n=0\ldots 3$) verificados con residuo simbólico `0`:
   $$\Psi_{n,l}^{\mathrm{AdS}_2}(r_*) = \cos^{l+1}\!\left(\frac{r_*}{\ell}\right)\,C_n^{(l+1)}\!\left(\sin\frac{r_*}{\ell}\right), \qquad \omega_{n,l}^{\mathrm{AdS}_2} = \frac{n + l + 1}{\ell}.$$

![Geometría global MMP y potencial efectivo de doble barrera](figures/fig1_geometry_and_potential.png)

---

## 3. Espectro completo de resonancias Fabry–Pérot y retardo causal

En `scripts/02_solve_maldacena_beam.py` resolvimos la base par/impar $(u_e, u_o)$ en $[0, +r_{*,\mathrm{end}}]$ ($r_{*,\mathrm{end}} = 247.7012\,r_e$) con DOP853 (`rtol=1e-13`, `atol=1e-15`), obteniendo la condición exacta de resonancia unitaria sin pérdida exponencial de doble barrera:

$$|\mathcal{T}(\omega_n)|^2 = 1 \iff g(\omega) \equiv \frac{\mathrm{Re}\bigl(D_e(\omega)\,D_o(\omega)^*\bigr)}{|D_e(\omega)|\,|D_o(\omega)|} = 0, \qquad \Gamma_n = \frac{2}{|g'(\omega_n)|}.$$

| $n$ | Paridad | Maxwell $\omega_n$ ($s=1$) | Escalar $\omega_n$ ($s=0$) | $\mathrm{AdS}_2$ $\omega_{n,1}$ | Desv. EM | Anchura $\Gamma_n^{\mathrm{EM}}$ | Factor $Q_n^{\mathrm{EM}}$ | $\|\mathcal{T}(\omega_n)\|^2$ | Overlap $\mathrm{AdS}_2$ |
| :-: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | par | $0.092735$ | $0.094206$ | $0.1000$ | $-7.27\%$ | $4.53\times 10^{-8}$ | $2.05\times 10^6$ | $1.000000000001$ | **$0.99828$** |
| 1 | impar | $0.135443$ | $0.137649$ | $0.1500$ | $-9.70\%$ | $1.04\times 10^{-6}$ | $1.30\times 10^5$ | $1.000000000000$ | **$0.99581$** |
| 2 | par | $0.176763$ | $0.179790$ | $0.2000$ | $-11.62\%$ | $1.09\times 10^{-5}$ | $1.62\times 10^4$ | $1.000000000000$ | **$0.97987$** |
| 3 | impar | $0.216801$ | $0.220792$ | $0.2500$ | $-13.28\%$ | $7.63\times 10^{-5}$ | $2.84\times 10^3$ | $1.000000000000$ | — |
| 4 | par | $0.255454$ | $0.260647$ | $0.3000$ | $-14.85\%$ | $4.05\times 10^{-4}$ | $6.31\times 10^2$ | $1.000000000000$ | $0.82482$ |
| 5 | impar | $0.292518$ | $0.299214$ | $0.3500$ | $-16.42\%$ | $1.69\times 10^{-3}$ | $1.73\times 10^2$ | $1.000000000000$ | $0.79721$ |
| 6 | par | $0.328115$ | $0.336311$ | $0.4000$ | $-17.97\%$ | $5.52\times 10^{-3}$ | $5.94\times 10^1$ | $1.000000000000$ | $0.75185$ |

![Espectro de transmisión Fabry-Pérot, fase desenrollada y retardo de grupo causal](figures/fig2_transmission_resonances.png)

---

## 4. Perfiles de amplitud, fase y validación analítica en la garganta

![Amplitud, fase desenrollada, corriente conservada y ajuste analítico de Gegenbauer](figures/fig3_mode_amplitude_phase.png)

---

## 5. Síntesis 2D del Haz de Maldacena y auditoría de residuos y convergencia

| Prueba de verificación | Malla / Tolerancia | Resultado obtenido | Orden empírico / Estándar |
| :--- | :--- | :--- | :--- |
| Validación cruzada $\mathbb{Z}_2$ vs. dominio completo | $\omega = 0.55$ / $n = 5$ | $\|\mathcal{T}_{\mathbb{Z}_2} - \mathcal{T}_{\mathrm{full}}\| = 2.68\times 10^{-14}$ / $2.33\times 10^{-13}$ | Acuerdo a precisión de máquina |
| Residuo EDO FD (4.º orden, $\omega = 0.55$) | $N = 501 \to 16001$ | $9.10\times 10^{-4} \to 9.66\times 10^{-10}$ | $p = 3.97,\; 3.99,\; 4.00,\; 4.00,\; 3.89$ |
| Residuo EDO FD (6.º orden, $\omega = 0.55$) | $N = 501 \to 4001$ | $4.41\times 10^{-5} \to 1.94\times 10^{-10}$ | $p = 5.94,\; 5.98,\; 5.87$ (piso DOP853 en $N \ge 8001$) |
| Residuo EDO FD (6.º orden, resonancias) | $N = 8001$ ($n=2$ / $n=5$) | $5.23\times 10^{-10}$ / $4.21\times 10^{-10}$ | $< 10^{-9}$ en resonancias estrechas |
| Convergencia en tolerancia (`rtol`, $n=5$) | $10^{-5} \to 10^{-11}$ | $2.89\times 10^{-4} \to 4.33\times 10^{-10}$ | Escalamiento lineal exacto $1:1$ |
| Conservación de corriente $J(r_*)$ | $N = 8001$ ($\omega=0.55$, $n=2$, $n=5$) | $4.93\times 10^{-13}$, $1.33\times 10^{-12}$, $1.29\times 10^{-12}$ | $< 2\times 10^{-12}$ |
| Unitariedad $\|\mathcal{R}\|^2 + \|\mathcal{T}\|^2 = 1$ | Resonancias $n=0\ldots 6$ | Error máximo $1.46\times 10^{-12}$ | Exacta a nivel $10^{-12}$ |

![Haz de Maldacena 2D (amplitud de flujo, fase espacial, vórtice OAM m=1) y verificación de convergencia](figures/fig4_beam_2d_and_convergence.png)
