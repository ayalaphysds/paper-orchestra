# Curso Beamer Completo — Paper TRANS AM

Curso modular de posgrado e investigación en formato **LaTeX Beamer (16:9)** que explica paso a paso todos los cálculos y refuerza toda la física subyacente del régimen **`TRANS-AM`** y el campo **`GN-drive`**, partiendo desde las cuatro ecuaciones de Maxwell y el oscilador anarmónico de Lorentz hasta los circuitos superconductores **SNAIL** y la resolución del sistema de diseño inverso **`(E1)–(E8)`**.

## Contenido del directorio

- [`Curso_TRANS_AM_Beamer.pdf`](Curso_TRANS_AM_Beamer.pdf): Presentación compilada completa (10 módulos, diagramas vectoriales TikZ y figuras auditadas integradas).
- [`Curso_TRANS_AM_Beamer.tex`](Curso_TRANS_AM_Beamer.tex): Archivo maestro Beamer (paleta, encabezados, bloques semánticos y portada automática de cada módulo).
- `slides/`: 10 módulos independientes:
  1. [`mod01_fundamentos_maxwell.tex`](slides/mod01_fundamentos_maxwell.tex) — Ecuaciones de Maxwell, oscilador anarmónico de Lorentz (origen microscópico simultáneo de $\chi^{(2)}_{\mathrm{eff}}$ y Kerr $\Delta_K$), polarización no lineal y ecuación de onda dispersiva.
  2. [`mod02_simetrias_poynting_legendre.tex`](slides/mod02_simetrias_poynting_legendre.tex) — Inversión espacial $\mathcal{P}$, teorema de Furry $\mathcal{C}$, teorema de Poynting y transformación canónica exacta de Legendre (Hillery–Mlodinow).
  3. [`mod03_cuantizacion_fock.tex`](slides/mod03_cuantizacion_fock.tex) — Cuantización canónica en calibre de Coulomb, cancelación de términos cruzados, espacio de Fock, fluctuaciones del vacío ($\mathcal{E}_{\mathrm{vac}}$ real en caja vs. microrresonador TFLN) y continuo 1D dispersivo.
  4. [`mod04_campo_X_trilineal.tex`](slides/mod04_campo_X_trilineal.tex) — Expansión binomial de $(E_X+\hat{E}_q)^4$, lema BCH, RWA, factor bosónico $\sqrt{2}$ y análisis combinatorio $g_m = 2g_0$ vs. $g_m = g_0$.
  5. [`mod05_dispersion_purga.tex`](slides/mod05_dispersion_purga.tex) — Necesidad de dispersión, cancelación de órdenes impares, perfil uniforme (`sinc`), apodización gaussiana por completación de cuadrado (supergaussiana cuártica + Paley–Wiener), NLI de $N$ zonas, inversión de Lagrange para $D_2 = -v_g\beta_2 D_1^2$ y Fig. 1.
  6. [`mod06_rabi_zeta4_techo.tex`](slides/mod06_rabi_zeta4_techo.tex) — Conservación de $\hat{N}_{\mathrm{tot}}$, esfera de Bloch fotónica $\pi/2$, fuga multimodal por partes, demostración desde cero de $\zeta(4) = \pi^4/90$ vía Parseval, demostración completa del techo de $19.25\%$ en vacío comprimido ($25\%$ TMSV) y Fig. 2.
  7. [`mod07_cavidad_input_output.tex`](slides/mod07_cavidad_input_output.tex) — Derivación desde cero de Gardiner–Collett, tasa $\kappa_d$ de $\ket{0_p,2_0}$, autoenergía $\Sigma_{\mathrm{tot}}$, adaptación de impedancia $C_{\mathrm{nl}}=1$, pérdidas internas, causalidad (Routh–Hurwitz), resolución por Lindblad de la paradoja $40\%$ interno vs. $100\%$ externo y Fig. 3.
  8. [`mod08_butterworth_schmidt_kerr_np2.tex`](slides/mod08_butterworth_schmidt_kerr_np2.tex) — Espectro exacto $\eta_{1\to 2}(\delta_p)$ y banda plana cuártica tipo Butterworth ($\kappa_p = 2\kappa_d$), pureza de Schmidt, desintonía Kerr $\Delta_K$, diagonalización exacta del bloque $n_p = 2$ (estado oscuro y techo del $75\%$) y Fig. 4.
  9. [`mod09_qed_snail_diseno_inverso.tex`](slides/mod09_qed_snail_diseno_inverso.tex) — Vacío QED (Schwinger–Adler), física de circuitos LC cuánticos y uniones de Josephson desde cero, acoplador **SNAIL** y punto exacto libre de Kerr ($c_4=0, c_3\neq 0$ en $\Phi_X/\Phi_0 = 0.40891$), y solución de `(E1)–(E8)` en **cQED ($10\to 5\,\mathrm{GHz}$)** y **TFLN ($650\to 1300\,\mathrm{nm}$)**.
  10. [`mod10_sintesis_ejercicios.tex`](slides/mod10_sintesis_ejercicios.tex) — Mapa visual maestro (Maxwell $\to$ `(E1)–(E8)`), hoja de ruta de publicación sin APC y 6 problemas guiados con pistas y respuestas verificadas.

## Compilación reproducible (PowerShell)

```powershell
Push-Location "Paper TRANS AM\Curso_Beamer_TRANS_AM"
pdflatex -interaction=nonstopmode Curso_TRANS_AM_Beamer.tex
pdflatex -interaction=nonstopmode Curso_TRANS_AM_Beamer.tex
Pop-Location
```
