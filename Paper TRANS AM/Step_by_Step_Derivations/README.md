# Derivaciones desde Primeros Principios — Paper TRANS AM

Esta carpeta contiene el **tratado completo paso a paso** (en español y en formato PDF + código fuente LaTeX modular) que demuestra explícitamente todos los cálculos de [`preprint_trans_am.pdf`](../preprint_trans_am.pdf) y del sistema de diseño inverso `(E1)–(E8)` del régimen **`TRANS-AM`** / campo **`GN-drive`**, partiendo directamente desde las **cuatro ecuaciones de Maxwell** en dieléctricos no lineales sin omitir ningún paso ni factor numérico.

## Archivos incluidos

- [`Trans_Am_First_Principles_Step_by_Step.pdf`](Trans_Am_First_Principles_Step_by_Step.pdf): Documento compilado final (0 errores, 0 advertencias, 0 desbordamientos de caja).
- [`Trans_Am_First_Principles_Step_by_Step.tex`](Trans_Am_First_Principles_Step_by_Step.tex): Archivo maestro LaTeX (portada, convenciones, tabla de notación e índice general).
- [`chapters/part1_maxwell_cuantizacion.tex`](chapters/part1_maxwell_cuantizacion.tex): **Capítulos 1–3** — Ecuaciones de Maxwell, simetría de inversión y teorema de Furry, teorema de Poynting, transformación canónica exacta de Legendre (Hillery–Mlodinow), cuantización canónica en calibre de Coulomb, expansión binomial de $(E_X + \hat{E}_q)^4$, lema BCH, RWA, factor bosónico $\sqrt{2}$ y análisis combinatorio $g_m/g_0$.
- [`chapters/part2_purga_rabi_cavidad.tex`](chapters/part2_purga_rabi_cavidad.tex): **Capítulos 4–6** — Cancelación de órdenes impares de dispersión, purga supergaussiana cuártica y teorema de Paley–Wiener, NLI de $N$ zonas, inversión de Lagrange para $D_2 = -v_g\beta_2 D_1^2$, conservación de $\hat{N}_{\mathrm{tot}}$, ráfaga unitaria $\pi/2$, prueba desde cero de $\zeta(4) = \pi^4/90$ vía Parseval, techo del $19.25\%$ en vacío comprimido ($25\%$ TMSV), derivación completa de Gardiner–Collett, adaptación de impedancia $C_{\mathrm{nl}} = 1$, pérdidas internas, causalidad (Routh–Hurwitz) y resolución por Lindblad de la paradoja $40\%$ interno vs. $100\%$ externo.
- [`chapters/part3_limites_plataformas_traza.tex`](chapters/part3_limites_plataformas_traza.tex): **Capítulos 7–9** — Espectro exacto $\eta_{1\to 2}(\delta_p)$ y condición plana tipo Butterworth ($\kappa_p = 2\kappa_d$), pureza espectral de Schmidt, ley cerrada de desintonía Kerr, diagonalización exacta $3\times 3$ del bloque $n_p = 2$, escalas QED de Schwinger–Adler, derivación del punto libre de Kerr ($c_4 = 0, c_3 \neq 0$) en un acoplador **SNAIL**, resolución completa de `(E1)–(E8)` en **cQED SNAIL ($10\to 5\,\mathrm{GHz}$)** y en **TFLN óptico ($650\to 1300\,\mathrm{nm}$)**, y tabla maestra de trazabilidad.

## Compilación reproducible (PowerShell)

```powershell
Push-Location "Paper TRANS AM\Step_by_Step_Derivations"
pdflatex -interaction=nonstopmode Trans_Am_First_Principles_Step_by_Step.tex
pdflatex -interaction=nonstopmode Trans_Am_First_Principles_Step_by_Step.tex
Pop-Location
```
