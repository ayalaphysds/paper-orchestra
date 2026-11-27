# División fotónica determinista selectiva en degeneración (régimen tipo «Trans-Am») mediante un campo efectivo $X$ modulador de simetría en vacíos sintéticos dispersivos

**Autor:** Sebastián Ayala (`ayala.phys.ds@gmail.com`, ORCID: `0009-0003-7348-3883`)  
**Fecha:** 27 de noviembre de 2026  
**Versión compilable en LaTeX / PDF:** [preprint_trans_am.tex](file:///c:/Users/sayal/OneDrive/Desktop/Repositorios/Paper%20orquesta/paper-orchestra/Paper%20TRANS%20AM/preprint_trans_am.tex) | [preprint_trans_am.pdf](file:///c:/Users/sayal/OneDrive/Desktop/Repositorios/Paper%20orquesta/paper-orchestra/Paper%20TRANS%20AM/preprint_trans_am.pdf)

---

## Resumen (*Abstract*)

Investigamos teóricamente la viabilidad de inducir un régimen tipo «Trans-Am» en conversión paramétrica descendente espontánea (SPDC): la división determinista de un único fotón incidente de frecuencia $\omega_p$ en un par degenerado $(\omega_p/2 + \omega_p/2)$ mediante un campo de fondo $X$, acompañada de la purga por interferencia destructiva de los pares no degenerados $(\omega_p/2 \pm \delta\omega)$. Demostramos primero tres restricciones fundamentales en el vacío libre de QED: el teorema de Furry prohíbe todo vértice cúbico sin ruptura externa de simetría, la ausencia de dispersión impide distinguir $\delta\omega = 0$ de $\delta\omega \neq 0$, y la tasa magnética de Euler–Heisenberg–Adler para fotones ópticos ($2\,\mathrm{eV}$) en $10\,\mathrm{T}$ es $\kappa_{\mathrm{split}} = 1.44\times 10^{-78}\,\mathrm{m}^{-1}$. Formulamos entonces una teoría efectiva unificada en vacíos sintéticos dispersivos con bombeo completamente cuantizado, obteniendo tres criterios analíticos cerrados verificados simbólica y numéricamente: (i) purga supergaussiana cuártica $\exp(-\sigma_z^2\beta_2^2\delta\omega^4)$ con piso finito de $-56.07\,\mathrm{dB}$ en onda viajera ($\sigma_z = L/6$); (ii) cota de fuga no degenerada $\mathcal{L}(\rho) < \frac{\pi^4}{180\,\rho^2}$ en cavidad dispersiva ($\mathcal{P}_{\mathrm{deg}} = 99.47\%$ en $\rho = 10$ y $99.87\%$ en $\rho = 20$); y (iii) conversión determinista ($100\%$) sin reconversión mediante ráfaga unitaria $\pi/2$ ($\mathcal{A}_* = \frac{\pi}{2\sqrt{2}}$, superando el techo universal de $19.25\%$ del vacío comprimido) o irreversiblemente por adaptación de impedancia en cavidad en $C_{\mathrm{nl}} \equiv 4g_0^2/(\kappa_p\kappa_d) = 1$, régimen accesible hoy en circuitos superconductores cQED ($t_{\pi/2} \approx 35.4\,\mathrm{ns}$).

---

## 1. Introducción

La SPDC estándar (formalizada en la colección del repositorio por Walborn *et al.* 2010 y extendida a haces estructurados en Jabir *et al.* 2016, Cañas *et al.* 2021, Villalba *et al.* 2023 y los manuscritos `Paper PVB/V15`) opera típicamente en régimen perturbativo con bombeo clásico no agotado, produciendo pares con baja probabilidad sobre un continuo espectral ancho. Además, Barral y Liñares (2017) recordaron en su comentario a Banerji *et al.* (2016) que ningún elemento óptico lineal altera la estadística cuántica del campo. Para obtener conversión determinista de un único fotón $\ket{1_{\omega_p}} \to \ket{2_{\omega_p/2}}$ con purga espectral activa sin filtrado lineal con pérdida, se requiere una interacción trilineal genuinamente no lineal, dispersiva y con ruptura de simetría mediada por un campo efectivo $X$.

---

## 2. Marco teórico y modelo del campo $X$

En un medio centrosimétrico o vacío QED de Heisenberg–Euler (1936), la simetría $C$/inversión prohíbe $\chi^{(2)}$ (teorema de Furry 1937) y deja como interacción fundamental un vértice cuártico $H_{\mathrm{int}}^{(4)} = -\frac{\varepsilon_0}{4}\int_V \mathrm{d}^3r\,\chi^{(3)}_{ijkl} E_i E_j E_k E_l$. Introduciendo el campo clásico/semiclásico $E_X(z,t) = \mathcal{E}_X u_X(z) e^{i(K_X z - \Omega_X t)} + \mathrm{c.c.}$ y descomponiendo $\mathbf{E} = \mathbf{E}_X + \hat{\mathbf{E}}_q$, se genera la susceptibilidad cuadrática efectiva $\chi^{(2)}_{\mathrm{eff},ijk} = 3\chi^{(3)}_{ijkl} E_{X,l}$ y el hamiltoniano trilineal hermítico (en RWA, con bombeo cuantizado $\hat{a}_p$):
$$\hat{H}_{I,\mathrm{cav}} = \hbar g_0\!\left(\hat{a}_p \hat{a}_0^{\dagger 2} + \hat{a}_p^\dagger \hat{a}_0^2\right) + \hbar\sum_{m=1}^{M} g_m\!\left(\hat{a}_p \hat{a}_{+m}^\dagger \hat{a}_{-m}^\dagger + \mathrm{H.c.}\right).$$
Para $\Omega_X = 0$, se conservan exactamente la energía ($\omega_s + \omega_i = \omega_p$), el momento longitudinal compensado por el gradiente de $X$ ($k_s + k_i = k_p - K_X$) y el momento angular orbital ($\ell_s + \ell_i = \ell_p$ si $X$ es radialmente simétrico).

---

## 3. Selectividad degenerada y supresión por interferencia

Alrededor de $\omega_0 = \omega_p/2$ con $K_X = k(\omega_p) - 2k(\omega_0)$, todos los términos impares de dispersión se cancelan por simetría $\delta\omega \leftrightarrow -\delta\omega$:
$$\Delta k_{\mathrm{eff}}(\delta\omega) = -\beta_2(\omega_0)(\delta\omega)^2 - \frac{1}{12}\beta_4(\omega_0)(\delta\omega)^4 - \cdots$$
- **Onda viajera uniforme:** $|\Phi_{\mathrm{unif}}(u)|^2 = \operatorname{sinc}^2(u^2/2)$, primer lóbulo en $-13.26\,\mathrm{dB}$.
- **Onda viajera con apodización gaussiana de $X(z)$ ($\sigma_z = L/6$):** Purga **supergaussiana cuártica** $|\Phi_{\mathrm{Gauss}}(\delta\omega)|^2 = \exp(-\sigma_z^2\beta_2^2\delta\omega^4)$ con piso finito de Paley–Wiener de **$-56.07\,\mathrm{dB}$** ($42.8\,\mathrm{dB}$ superior al perfil uniforme).
- **Interferómetro no lineal de $N=6$ zonas:** Introduce $5$ ceros exactos de interferencia destructiva por período (primer cero en $u = 2.5066$).
- **Cavidad dispersiva ($\omega_m = \omega_0 + mD_1 + \frac{1}{2}m^2 D_2$):** El desajuste $\Delta_m = m^2 D_2$ y el factor bosónico $2\times$ acotan la fuga total mediante la función zeta de Riemann:
  $$\mathcal{L}(\rho) = \frac{1}{2}\sum_{m=1}^{\infty}\frac{1}{1 + m^4\rho^2} < \frac{\pi^4}{180\,\rho^2}, \qquad \rho \equiv \frac{|D_2|}{\kappa_d},$$
  entregando purezas degeneradas de **$99.47\%$** ($\rho = 10$) y **$99.87\%$** ($\rho = 20$).

---

## 4. Condiciones de conversión determinista y límites de validez

1. **Ráfaga unitaria $\pi/2$:** $\ket{\psi(T)} = \cos(\sqrt{2}\mathcal{A})\ket{1_p,0_0} - i\sin(\sqrt{2}\mathcal{A})\ket{0_p,2_0}$, alcanzando $100\%$ en $\mathcal{A}_* = \frac{\pi}{2\sqrt{2}} \approx 1.11072$ (estado de Fock puro $\ket{2_{\omega_p/2}}$, superando el techo universal $P_{\mathrm{sq}}(2) \le \frac{1}{3\sqrt{3}} = 19.25\%$ del vacío comprimido). Con $M=20$ pares no degenerados, $P(\ket{2_0}) = 98.32\%$ ($D_2/g_0 = 10$) y $99.64\%$ ($D_2/g_0 = 20$).
2. **Cavidad abierta adaptada por impedancia (sin reconversión):** $r_p(0) = \frac{C_{\mathrm{nl}}-1}{C_{\mathrm{nl}}+1}$ y $\eta_{1\to 2}(0) = \frac{4C_{\mathrm{nl}}}{(1+C_{\mathrm{nl}})^2}$ con $C_{\mathrm{nl}} \equiv \frac{4g_0^2}{\kappa_p\kappa_d}$. En $C_{\mathrm{nl}} = 1$ la conversión es $100\%$ irreversible ($\eta_{\mathrm{deg}} = 99.82\%$ con $M=50$ y $\rho = 20$).
3. **Paquetes no monocromáticos y pureza de Schmidt:** Para $\sigma_p/\kappa_p \le 0.25$, $\bar{\eta}_{1\to 2} \ge 97.58\%$. Existe un compromiso fundamental eficiencia–separabilidad: $P_{\mathrm{spec}}$ pasa de $0.273$ ($K=3.66$) en $\sigma_p/\kappa_d = 0.1$ a $0.964$ ($K=1.04$) en $\sigma_p/\kappa_d = 4.0$.
4. **Estabilidad y límites:** Unitariedad exacta (error $<10^{-15}$), causalidad y preservación de conmutación canónica; desintonía Kerr no compensada $\eta_{1\to 2}(\Delta_K) = [1 + \frac{1}{4}(\Delta_K/\kappa_d)^2]^{-1}$ ($94.12\%$ en $\Delta_K = 0.5\kappa_d$); selectividad estricta a $n_p = 1$ (en $n_p = 2$, autovalores $\{-4g,0,+4g\}$ inconmensurables rompen la conversión determinista).

---

## 5. Discusión y Conclusiones

Mientras el vacío QED magnético de laboratorio resulta inviable ($\kappa_{\mathrm{split}} = 1.44\times 10^{-78}\,\mathrm{m}^{-1}$ a $2\,\mathrm{eV}$ y $10\,\mathrm{T}$), el mismo hamiltoniano efectivo alcanza exactamente $C_{\mathrm{nl}} = 1$ ($t_{\pi/2} = 35.4\,\mathrm{ns}$) en circuitos superconductores cQED actuales y traza una hoja de ruta cuantitativa para resonadores nanofotónicos de ultra-alto $Q$ y su futura integración con canales espaciales PVB/RCF del repositorio.

---

## Referencias principales (ver BibTeX completo en `references_trans_am.bib`)

- S. P. Walborn *et al.*, *Phys. Rep.* **495**, 87 (2010) [repositorio].
- M. V. Jabir *et al.*, arXiv:1601.03129 (2016); A. Banerji *et al.*, *Phys. Rev. A* **94**, 053838 (2016); D. Barral & J. Liñares, *Phys. Rev. A* **96**, 047802 (2017) [repositorio].
- G. Cañas *et al.*, *Phys. Rev. A* **104**, 062614 (2021); N. Villalba *et al.*, *Opt. Express* **31**, 40113 (2023); T. Ferreira *et al.*, *J. Opt.* **28**, 095601 (2026) [repositorio].
- S. Ayala, Preprints `Paper PVB/V15` (JOSA A & JOSA B) y `Paper 5/V1` (2026) [repositorio].
- W. Heisenberg & H. Euler, *Z. Phys.* **98**, 714 (1936); W. H. Furry, *Phys. Rev.* **51**, 125 (1937); S. L. Adler, *Ann. Phys.* **67**, 599 (1971).
- D. F. Walls & R. Barakat, *Phys. Rev. A* **1**, 446 (1970); C. K. Hong & L. Mandel, *Phys. Rev. A* **31**, 2409 (1985); C. W. Gardiner & M. J. Collett, *Phys. Rev. A* **31**, 3761 (1985); W. P. Grice & I. A. Walmsley, *Phys. Rev. A* **56**, 1627 (1997).
- K. Koshino, *Phys. Rev. A* **79**, 013804 (2009); A. M. Brańczyk *et al.*, *Opt. Express* **19**, 55 (2011); A. Christ *et al.*, *New J. Phys.* **15**, 053038 (2013); N. Quesada & J. E. Sipe, *Phys. Rev. A* **90**, 063840 (2014); A. Dosseva *et al.*, *Phys. Rev. A* **93**, 013801 (2016); M. V. Chekhova & Z. Y. Ou, *Adv. Opt. Photonics* **8**, 104 (2016).
- S. Ding *et al.*, *Phys. Rev. Lett.* **121**, 130502 (2018); C. W. Sandbo Chang *et al.*, *Phys. Rev. X* **10**, 011011 (2020); R. W. Boyd, *Nonlinear Optics*, 4.ª ed. (2020).
