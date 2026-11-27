# Fase 2 — Respuestas Sistemáticas a las Preguntas de Investigación

**Proyecto:** `Paper TRANS AM`  
**Base de verificación:** Todos los cálculos analíticos y numéricos citados aquí están derivados en [03_modelo_y_calculos.md](file:///c:/Users/sayal/OneDrive/Desktop/Repositorios/Paper%20orquesta/paper-orchestra/Paper%20TRANS%20AM/03_modelo_y_calculos.md) y auditados en [verify_trans_am.py](file:///c:/Users/sayal/OneDrive/Desktop/Repositorios/Paper%20orquesta/paper-orchestra/Paper%20TRANS%20AM/scripts/verify_trans_am.py).

---

## Bloque 1: Formulación física y hamiltoniano del «campo X»

### 1.1. Naturaleza física del campo $X$
El «campo $X$» se formaliza como un **campo de fondo clásico o semiclásico coherente**, de gran número medio de excitaciones ($\langle \hat{N}_X \rangle \gg 1$, de modo que sus fluctuaciones relativas $\Delta E_X / E_X \sim \langle \hat{N}_X \rangle^{-1/2} \ll 1$ son despreciables durante la conversión de un único fotón entrante), modulable en espacio y/o tiempo:
$$E_X(z, t) = \mathcal{E}_X\, u_X(z)\, e^{i(K_X z - \Omega_X t)} + \mathrm{c.c.},$$
donde $\mathcal{E}_X$ fija la amplitud de polarización efectiva, $u_X(z)$ es la envolvente espacial de apodización (soporte en $[0, L]$), $K_X$ es el vector de onda espacial de modulación (red de *quasi-phase-matching* o bombeo óptico de control) y $\Omega_X$ es una eventual frecuencia de modulación Floquet (tomaremos $\Omega_X = 0$ en el régimen conservador puro $\omega_s + \omega_i = \omega_p$, discutiendo $\Omega_X \neq 0$ como extensión Floquet).

Esta descripción unifica tres realizaciones físicas concretas bajo una misma teoría efectiva:
1. **Prototipo QED en vacío:** Un campo magnético estático o espacialmente estructurado $\mathbf{B}_X(\mathbf{r})$ que acopla los tres fotones mediante el lazo fermiónico de 4 patas de Euler–Heisenberg (Adler 1971).
2. **Vacío sintético óptico ($\chi^{(3)}$ polarizado por campo $X$):** Un láser de control intenso o campo eléctrico DC/estático $E_X(z)$ aplicado sobre una guía de ondas centrosimétrica de silicio/$\mathrm{Si}_3\mathrm{N}_4$ o medio atómico Rydberg-EIT, donde $\chi^{(2)}_{\mathrm{eff}}(z) = 3\chi^{(3)} E_X(z)$.
3. **Vacío sintético en circuitos superconductores (cQED):** Un flujo magnético externo modulado $\Phi_X(t)$ en un elemento no lineal de simetría rota (SNAIL / bucle Josephson asimétrico, cf. Sandbo Chang *et al.* 2020), que induce directamente una interacción trilineal $\hbar g_{\mathrm{eff}}(t)(\hat{a}_p\hat{a}_d^{\dagger 2} + \mathrm{H.c.})$ con acoplamiento en el régimen fuerte ($g/2\pi \sim 5\text{--}10\,\mathrm{MHz}$).

*(Nota sobre un campo $X$ cuántico auxiliar: si $X$ se tratara como un modo cuántico de pocos fotones $\hat{a}_X$, el proceso sería cuártico $\hat{a}_X \hat{a}_p \hat{a}_s^\dagger \hat{a}_i^\dagger$ con entrelazamiento residual con $X$ y menor eficiencia por la reducción de amplitud $\sqrt{n_X}$. El límite semiclásico $\hat{a}_X \to \alpha_X$ es el régimen mínimo consistente que evita el entrelazamiento parásito con $X$ y preserva la pureza del par degenerado.)*

### 1.2. Ruptura de simetría y términos cúbicos efectivos
En el vacío de la QED (y en todo medio centrosimétrico con simetría de inversión espacial $\mathbf{r} \to -\mathbf{r}$ o conjugación de carga $C$: $A_\mu \to -A_\mu$), todo vértice cúbico $\propto E^3$ cambia de signo bajo la transformación y debe anularse idénticamente (**Teorema de Furry**, 1937). La interacción fundamental permitida de menor orden es **cuártica**:
$$\mathcal{H}_{\mathrm{int}}^{(4)} = -\frac{\varepsilon_0}{4}\int_V \mathrm{d}^3r\, \chi^{(3)}_{ijkl}\, E_i(\mathbf{r},t) E_j(\mathbf{r},t) E_k(\mathbf{r},t) E_l(\mathbf{r},t)$$
(o su análogo covariante $\mathcal{L}_{\mathrm{EH}} = \frac{2\alpha^2}{45 m_e^4}[(\mathbf{E}^2-\mathbf{B}^2)^2 + 7(\mathbf{E}\cdot\mathbf{B})^2]$ en QED). Al descomponer el campo total en el fondo clásico $X$ más los campos cuánticos entrante ($p$) y descendentes ($s, i$), $\mathbf{E} = \mathbf{E}_X + \hat{\mathbf{E}}_q$, los términos lineales en $\mathbf{E}_X$ y cúbicos en $\hat{\mathbf{E}}_q$ rompen explícitamente la simetría $C$/inversión y generan una susceptibilidad cuadrática efectiva:
$$\chi^{(2)}_{\mathrm{eff},ijk}(\mathbf{r},t) = 3\chi^{(3)}_{ijkl}\,E_{X,l}(\mathbf{r},t).$$
Al mismo tiempo, los términos cuadráticos en $\mathbf{E}_X$ y cuadráticos en $\hat{\mathbf{E}}_q$ producen un desplazamiento de índice tipo **efecto Kerr cruzado** $\delta n_{\mathrm{Kerr}} \propto \chi^{(3)} |\mathcal{E}_X|^2$ (que analizamos explícitamente en el Bloque 4).

### 1.3. Hamiltoniano de interacción mínimo y consistente
Siguiendo estrictamente la cuantización en volumen $V$ de `Walborn2010` (Ec. (9)), pero **manteniendo completamente cuantizado el modo de bombeo $\hat{a}_p$** y aplicando la aproximación de onda rotante (RWA) para eliminar términos contrarrotantes que no conservan energía ($\hat{a}_p\hat{a}_s\hat{a}_i$, etc.), el hamiltoniano total mínimo hermítico es $\hat{H} = \hat{H}_0 + \hat{H}_I(t)$ con:
$$\hat{H}_0 = \int \mathrm{d}\omega_p\, \hbar\omega_p \hat{a}_p^\dagger(\omega_p)\hat{a}_p(\omega_p) + \int \mathrm{d}\omega\, \hbar\omega \hat{a}_d^\dagger(\omega)\hat{a}_d(\omega),$$
$$\hat{H}_I(t) = \frac{\hbar}{2}\int_0^\infty \mathrm{d}\omega_p \int_0^\infty \mathrm{d}\omega_s \int_0^\infty \mathrm{d}\omega_i\, \mathcal{G}_X(\omega_p; \omega_s,\omega_i)\, e^{i(\omega_s+\omega_i-\omega_p+\Omega_X)t}\,\hat{a}_p(\omega_p)\hat{a}_d^\dagger(\omega_s)\hat{a}_d^\dagger(\omega_i) + \mathrm{H.c.}$$
El factor $1/2$ evita el doble conteo de pares idénticos en la doble integral $(\omega_s,\omega_i)$, lo que genera automáticamente el **factor de amplificación bosónica $\sqrt{2}$** al actuar sobre el modo degenerado discreto $\hat{a}_0$:
$$\hat{H}_{I,\mathrm{cav}} = \hbar g_0 \bigl(\hat{a}_p \hat{a}_0^{\dagger 2} + \hat{a}_p^\dagger \hat{a}_0^2\bigr) + \hbar \sum_{m=1}^{M} g_m \bigl(\hat{a}_p \hat{a}_{+m}^\dagger \hat{a}_{-m}^\dagger + \hat{a}_p^\dagger \hat{a}_{+m}\hat{a}_{-m}\bigr),$$
donde $\bra{0_p, 2_0}\hat{H}_{I,\mathrm{cav}}\ket{1_p, 0_0} = \sqrt{2}\,\hbar g_0$, mientras que $\bra{0_p, 1_{+m}, 1_{-m}}\hat{H}_{I,\mathrm{cav}}\ket{1_p, 0} = \hbar g_m$.

### 1.4. Compatibilidad con conservación de energía y momento
- **Energía:** Cuando el campo $X$ es estático en el tiempo ($\Omega_X = 0$), el hamiltoniano es independiente del tiempo en el marco de Schrödinger y conmuta con el operador de energía libre en el límite de interacción larga (o en el subespacio resonante), imponiendo $\omega_s + \omega_i = \omega_p$. Si $X$ se modula temporalmente a frecuencia $\Omega_X$, la conservación se generaliza a $\omega_s + \omega_i = \omega_p \pm \Omega_X$, donde el campo $X$ actúa como reservorio coherente que intercambia energía $\pm\hbar\Omega_X$ (análogo a conversión paramétrica Floquet).
- **Momento lineal y momento angular orbital (OAM):** El acoplamiento espacial $\int_0^L u_X(z) e^{i(k_p - k_s - k_i - K_X)z}\,\mathrm{d}z$ impone $k_s + k_i = k_p - K_X$ (el retroceso de momento $\hbar K_X$ es absorbido por el gradiente espacial / estructura periódica del campo $X$, exactamente como un vector de red recíproca en QPM). En el plano transverso, si $E_X$ es radialmente simétrico ($\ell_X = 0$), el momento angular orbital se conserva estrictamente ($\ell_s + \ell_i = \ell_p$, coherente con `Walborn2010` y `Paper PVB/V15`).

---

## Bloque 2: Selectividad degenerada ($\omega/2 + \omega/2$) y purga por interferencia

### 2.1. Condición para que $\Delta k = 0$ ocurra únicamente en la degeneración $\omega_0 = \omega_p/2$
Expandimos la relación de dispersión longitudinal $k(\omega)$ alrededor de la frecuencia degenerada $\omega_0 \equiv \omega_p/2$ para un par simétrico $\omega_s = \omega_0 + \delta\omega$, $\omega_i = \omega_0 - \delta\omega$:
$$k(\omega_0 \pm \delta\omega) = k(\omega_0) \pm \beta_1 \delta\omega + \frac{1}{2}\beta_2 (\delta\omega)^2 \pm \frac{1}{6}\beta_3 (\delta\omega)^3 + \frac{1}{24}\beta_4 (\delta\omega)^4 + \mathcal{O}(\delta\omega^5).$$
Al sumar $k(\omega_s) + k(\omega_i)$, **todos los órdenes impares ($\beta_1, \beta_3, \dots$) se cancelan idénticamente** por simetría de intercambio $\delta\omega \leftrightarrow -\delta\omega$ (verificado simbólicamente en Suite 1):
$$\Delta k_{\mathrm{eff}}(\delta\omega) \equiv k(\omega_p) - k(\omega_0 + \delta\omega) - k(\omega_0 - \delta\omega) - K_X = \underbrace{\bigl[k(\omega_p) - 2k(\omega_0) - K_X\bigr]}_{\Delta k_0 - K_X} - \beta_2(\omega_0)(\delta\omega)^2 - \frac{1}{12}\beta_4(\omega_0)(\delta\omega)^4 - \cdots$$

**Teorema de selectividad degenerada:** Para que $\Delta k_{\mathrm{eff}}(\delta\omega) = 0$ tenga solución única en $\delta\omega = 0$ (sin ramas espurias no degeneradas), se requieren **dos condiciones simultáneas**:
1. **Compensación exacta por el campo $X$:** $K_X = \Delta k_0 \equiv k(\omega_p) - 2k(\omega_0)$.
2. **Dispersión de velocidad de grupo no nula y de signo consistente con $\beta_4$:** $\beta_2(\omega_0) \neq 0$ y $\beta_2(\omega_0)\beta_4(\omega_0) \ge 0$ (si $\beta_2$ y $\beta_4$ tienen signos opuestos, aparece un segundo cruce de fase parásito en $|\delta\omega_{\mathrm{par}}| = \sqrt{-12\beta_2/\beta_4}$ que debe ubicarse fuera del ancho de banda óptico del sistema).

En un resonador dispersivo con modos discretos $\omega_m = \omega_0 + m D_1 + \frac{1}{2}m^2 D_2$ ($D_1 = 2\pi\,\mathrm{FSR}$, $D_2 = -v_g^3 \beta_2 D_1^2 / (2\pi R_{\mathrm{cav}})^2 \cdot (2\pi R_{\mathrm{cav}})^2 / v_g^2 = -v_g \beta_2 D_1^2$; ver derivación exacta en `03_modelo_y_calculos.md`), la suma de frecuencias de todo par $(+m, -m)$ exhibe un desajuste energético cuadrático en $m$:
$$\Delta_m \equiv (\omega_{+m} + \omega_{-m}) - \omega_p = m^2 D_2 \qquad (m = 1, 2, \dots).$$
Así, $\Delta_m = 0$ se satisface **estrictamente solo para $m = 0$** (la degeneración $\omega_0 + \omega_0$).

### 2.2. Modelado matemático de la interferencia destructiva y comparación de 4 arquitecturas de purga
En el régimen de onda viajera, la función de transferencia de emparejamiento de fase generada por la envolvente espacial $u_X(z)$ del campo $X$ es su transformada de Fourier finita evaluada en $\Delta k_{\mathrm{eff}}(\delta\omega) = -\beta_2\delta\omega^2$:
$$\Phi_X(\delta\omega) = \frac{1}{L_{\mathrm{eff}}}\int_{-L/2}^{L/2} u_X(z)\, e^{-i\beta_2 (\delta\omega)^2 z}\,\mathrm{d}z, \qquad L_{\mathrm{eff}} \equiv \int_{-L/2}^{L/2} u_X(z)\,\mathrm{d}z.$$
Definimos la desintonía adimensional $u \equiv \sqrt{|\beta_2| L}\,|\delta\omega|$ (de modo que $|\Delta k_{\mathrm{eff}}| L = u^2$). Los resultados exactos verificados en la Suite 2 comparan cuatro perfiles:

| Arquitectura del campo $X$ | Función de supresión $|\Phi_X(u)|^2$ | Semiancho $-3\,\mathrm{dB}$ ($u_{1/2}$) | Peor lóbulo lateral / Supresión | Naturaleza de la purga |
| :--- | :--- | :---: | :---: | :--- |
| **1. Uniforme** ($u_X = 1$) | $\operatorname{sinc}^2(u^2/2)$ | $1.669$ | **$-13.26\,\mathrm{dB}$** ($-18.15\,\mathrm{dB}$ en $u=4$) | Interferencia débil; cola algebraica lenta $\propto \delta\omega^{-4}$. |
| **2. Apodizado gaussiano** ($\sigma_z = L/6$) | $\approx \exp\!\left[-(\sigma_z/L)^2 u^4\right]$ (supergaussiana cuártica) | $2.245$ | Piso de truncamiento **$-56.07\,\mathrm{dB}$** ($-30.39\,\mathrm{dB}$ en $u=4$) | Purga **superexponencial** $\propto e^{-\sigma_z^2\beta_2^2\delta\omega^4}$ hasta el piso finito de Paley–Wiener ($42.8\,\mathrm{dB}$ mejor que uniforme). |
| **3. Interferómetro no lineal de $N=6$ zonas** | $\operatorname{sinc}^2\!\bigl(\frac{u^2}{4N}\bigr)\frac{\sin^2(u^2/2)}{N^2\sin^2(u^2/(2N))}$ | $1.676$ | $N-1 = 5$ **ceros exactos** por período ($1^{\mathrm{er}}$ cero en $u = 2.5066$) | Interferencia destructiva multihaz tipo Ramsey–Fabry–Pérot (cf. Chekhova & Ou 2016). |
| **4. Cavidad dispersiva ($\rho \equiv |D_2|/\kappa_d$)** | $\mathcal{R}_m = \frac{1}{2(1 + m^4\rho^2)}$ ($m \ge 1$) | Discreta ($\Delta\omega = \kappa_d$) | $m=1$: **$-23.05\,\mathrm{dB}$** ($\rho=10$), **$-29.04\,\mathrm{dB}$** ($\rho=20$), **$-36.99\,\mathrm{dB}$** ($\rho=50$) | Factor $2\times$ bosónico + purga resonante cuártica $m^{-4}\rho^{-2}$ en todos los pares $m \ge 1$. |

### 2.3. Ancho de banda residual y factor de supresión en un sistema finito
- **En onda viajera finita ($L < \infty$):** El ancho de banda residual degenerado escala inevitablemente como $\Delta\omega_{\mathrm{res}} \sim (|\beta_2| L)^{-1/2}$. Por el teorema de Paley–Wiener, el truncamiento en $\pm L/2$ de una gaussiana $\sigma_z = L/6$ produce un piso residual finito de $-56.07\,\mathrm{dB}$ (escala $\sim e^{-L^2/(4\sigma_z^2)}$).
- **En cavidad dispersiva finita:** Sumando sobre **infinitos** pares discretos no degenerados $m = 1, 2, \dots, \infty$, obtenemos una **cota analítica cerrada** para la fuga total $\mathcal{L} \equiv \sum_{m=1}^\infty \Gamma_m / \Gamma_0$ y la pureza de ramificación degenerada $\mathcal{P}_{\mathrm{deg}} = (1 + \mathcal{L})^{-1}$:
$$\mathcal{L}(\rho) = \frac{1}{2}\sum_{m=1}^{\infty} \frac{1}{1 + m^4\rho^2} < \frac{1}{2\rho^2}\sum_{m=1}^{\infty}\frac{1}{m^4} = \frac{\zeta(4)}{2\rho^2} = \frac{\pi^4}{180\,\rho^2} \approx \frac{0.54116}{\rho^2}.$$
Para $\rho = D_2/\kappa_d = 10$: $\mathcal{L} = 0.00536$ ($\mathcal{P}_{\mathrm{deg}} = \mathbf{99.47\%}$). Para $\rho = 20$: $\mathcal{L} = 0.00135$ ($\mathcal{P}_{\mathrm{deg}} = \mathbf{99.87\%}$). Para $\rho = 50$: $\mathcal{P}_{\mathrm{deg}} = \mathbf{99.98\%}$.

---

## Bloque 3: Condición de conversión completa («sí o sí») y dinámica cuántica

### 3.1. Dos regímenes exactos de conversión determinista ($100\%$) sin reconversión parásita

1. **Régimen A — Ráfaga unitaria $\pi/2$ en sistema cerrado (o pulso de campo $X(t)$):**
   En el subespacio invariante de un fotón entrante $\{\ket{1_p, 0_0}, \ket{0_p, 2_0}\}$ (suponiendo $|D_2|/g \gg 1$), la ecuación de Schrödinger produce una oscilación de Rabi exacta:
   $$\ket{\psi(T)} = \cos\!\bigl(\sqrt{2}\,\mathcal{A}\bigr)\ket{1_p, 0_0} - i\sin\!\bigl(\sqrt{2}\,\mathcal{A}\bigr)\ket{0_p, 2_0}, \qquad \mathcal{A} \equiv \int_0^T g_{\mathrm{eff}}(t)\,\mathrm{d}t.$$
   La conversión determinista $P(\ket{0_p, 2_0}) = 1$ ocurre cuando el área del pulso del campo $X$ satisface:
   $$\mathcal{A}_* = \frac{\pi}{2\sqrt{2}} \approx 1.11072.$$
   **Evitar la reconversión:** Apagando el campo de control $X(t)$ exactamente en $t = T$ (donde $\mathcal{A}(T) = \mathcal{A}_*$), la evolución se congela en $\ket{0_p, 2_0}$ sin reconversión. Incluyendo $M = 20$ modos no degenerados competidores en la evolución exacta (Suite 3), la probabilidad de conversión degenerada es $P(\ket{2_0}) = \mathbf{98.32\%}$ para $D_2/g = 10$, $\mathbf{99.64\%}$ para $D_2/g = 20$ y $\mathbf{99.94\%}$ para $D_2/g = 50$, con fuga total acotada asintóticamente por $\frac{\pi^4}{90}(g/D_2)^2$.

2. **Régimen B — Conversión irreversible unidireccional por adaptación de impedancia en cavidad (sin ajuste temporal de pulso):**
   Al acoplar el resonador a una guía de entrada/salida con tasas externas $\kappa_p$ y $\kappa_d$, el coeficiente de reflexión exacto de un fotón incidente resonante ($\delta_p = 0$) es (Suite 1 y Suite 4):
   $$r_p(0) = \frac{C_{\mathrm{nl}} - 1}{C_{\mathrm{nl}} + 1}, \qquad \eta_{1\to 2}(0) = 1 - |r_p(0)|^2 = \frac{4 C_{\mathrm{nl}}}{(1 + C_{\mathrm{nl}})^2}, \qquad C_{\mathrm{nl}} \equiv \frac{4 g_0^2}{\kappa_p \kappa_d}.$$
   En la **condición crítica de adaptación de impedancia $C_{\mathrm{nl}} = 1$** ($2g_0 = \sqrt{\kappa_p\kappa_d}$), la interferencia destructiva entre la reflexión directa y la re-emisión de la cavidad anula $r_p(0) = 0$ **idénticamente** y fuerza $\eta_{1\to 2}(0) = \mathbf{100\%}$! Como los dos fotones hijos abandonan rápidamente el resonador a tasa $2\kappa_d$ hacia el continuo de la guía de ondas, no pueden recombinarse en $\omega_p$ (**conversión unidireccional irreversible**). Además, la eficiencia es cuadráticamente insensible a errores de calibración: incluso con $\pm 20\%$ de error ($C_{\mathrm{nl}} \in [0.8, 1.25]$), $\eta_{1\to 2} = \mathbf{98.77\%}$. En presencia de pérdidas internas ($\kappa_p = \kappa_{p,\mathrm{ext}} + \kappa_{p,\mathrm{int}}$, $\kappa_d = \kappa_{d,\mathrm{ext}} + \kappa_{d,\mathrm{int}}$), el techo exacto es:
   $$\eta_{1\to 2}^{\mathrm{loss}} = \left(\frac{\kappa_{p,\mathrm{ext}}}{\kappa_p}\right)\left(\frac{\kappa_{d,\mathrm{ext}}}{\kappa_d}\right)^2 \frac{4C_{\mathrm{nl}}}{(1 + C_{\mathrm{nl}})^2}.$$

### 3.2. Estado cuántico de salida: Fock puro $\ket{2_{\omega/2}}$ vs. estado comprimido vs. entrelazamiento tiempo–energía
Este es uno de los resultados más distintivos del trabajo:
- **No es un estado de vacío comprimido (*squeezed vacuum*):** En SPDC convencional de bombeo clásico no agotado, el estado es $\hat{S}(r)\ket{0} = \sum_{n=0}^\infty c_{2n}\ket{2n}$, cuyo peso máximo posible en $\ket{2}$ es $P_{\mathrm{sq}}(2) \le \frac{1}{3\sqrt{3}} \approx \mathbf{19.25\%}$ (Suite 1), contaminado inevitablemente por vacío $\ket{0}$ y componentes $\ket{4}, \ket{6}, \dots$.
- **En el Régimen A (pulso unitario $\pi/2$):** La salida es el **estado de Fock puro de dos fotones** $\ket{2_{\omega/2}}$ ($P(2) \to 1$, negatividad de Wigner máxima, $g^{(2)}(0) = \frac{1}{2}$ en vez de la estadística superpoissoniana $g^{(2)}(0) \ge 3$ del vacío comprimido).
- **En el Régimen B (cavidad adaptada por impedancia):** La salida es siempre un **par exacto de dos fotones** (cero vacío, cero $\ket{4}$), pero su **pureza espectral de Schmidt** $P_{\mathrm{spec}} = K^{-1}$ exhibe un compromiso fundamental controlado por $\sigma_p/\kappa_d$ (Suite 4):
  - Bombeo monocromático/estrecho ($\sigma_p/\kappa_d = 0.1$): eficiencia $\bar{\eta} = \mathbf{99.72\%}$, pero los dos fotones salen fuertemente **anticorrelacionados en frecuencia / entrelazados en tiempo–energía** ($P_{\mathrm{spec}} = 0.273$, número de Schmidt $K = 3.66$) porque $\omega_1 + \omega_2 = \omega_p$ se impone dentro de un ancho mucho menor que $\kappa_d$.
  - Bombeo ancho ($\sigma_p/\kappa_d = 1.0 \to 4.0$): el estado tiende a un **par separable puro** $(1/\sqrt{2})(\hat{a}_\phi^\dagger)^2\ket{0}$ ($P_{\mathrm{spec}} = 0.909 \to \mathbf{0.964}$, $K = 1.10 \to 1.04$), pero la eficiencia de conversión cae al desbordar el ancho de banda de adaptación ($\bar{\eta} = 64.3\%$ en $\sigma_p/\kappa_p = 1$).
- **Otras variables:** En polarización (tipo I vs. tipo II) y OAM ($\ell_s + \ell_i = \ell_p$), un campo $X$ radialmente simétrico conserva $\ell_p$ y puede generar pares entrelazados en OAM $\sum_\ell c_\ell \ket{\ell, \ell_p-\ell}$ salvo que un modo espacial de cavidad/guía (como un anillo RCF de `Paper PVB`) seleccione además el modo transversal.

### 3.3. Sensibilidad ante fotones entrantes no monocromáticos
Para un paquete de ondas gaussiano incidente de ancho espectral $\sigma_p$, la eficiencia integrada $\bar{\eta}_{1\to 2}(\sigma_p) = \int |\alpha_p(\delta_p)|^2 [1 - |r_p(\delta_p)|^2]\,\mathrm{d}\delta_p$ (Suite 4, con $C_{\mathrm{nl}} = 1$ y $\kappa_d/\kappa_p = 1$) vale:
- $\sigma_p/\kappa_p = 0.05 \implies \bar{\eta}_{1\to 2} = \mathbf{99.94\%}$
- $\sigma_p/\kappa_p = 0.10 \implies \bar{\eta}_{1\to 2} = \mathbf{99.72\%}$
- $\sigma_p/\kappa_p = 0.25 \implies \bar{\eta}_{1\to 2} = \mathbf{97.58\%}$
- $\sigma_p/\kappa_p = 0.50 \implies \bar{\eta}_{1\to 2} = \mathbf{87.81\%}$
- $\sigma_p/\kappa_p = 1.00 \implies \bar{\eta}_{1\to 2} = \mathbf{64.28\%}$

Por tanto, el criterio práctico de banda ancha para conversión $> 97\%$ es $\sigma_p \lesssim 0.25\,\kappa_p$ (y óptimamente $\kappa_d \approx \kappa_p\text{--}2\kappa_p$).

---

## Bloque 4: Estabilidad, consistencia y límites del modelo

### 4.1. Unitariedad, causalidad y relaciones de conmutación canónicas
- **Unitariedad:** El hamiltoniano trilineal $\hat{H} = \hat{H}_0 + \hat{H}_I$ es manifiestamente hermítico ($\hat{H}^\dagger = \hat{H}$). Dado que conmuta con el número total ponderado de excitaciones $\hat{N}_{\mathrm{tot}} = 2\hat{a}_p^\dagger\hat{a}_p + \sum_m \hat{a}_m^\dagger\hat{a}_m$ ($[\hat{H}, \hat{N}_{\mathrm{tot}}] = 0$), el espacio de Hilbert se descompone en **bloques de dimensión finita** para cada autovalor $N_{\mathrm{tot}}$. En consecuencia, $\hat{H}$ es **esencialmente autoadjunto** (sin patologías de explosión en tiempo finito que sí existen en hamiltonianos cúbicos de campos reales sin RWA!) y genera un grupo unitario $\hat{U}(t) = e^{-i\hat{H}t/\hbar}$ que preserva la norma a precisión de máquina ($|\braket{\psi(T)}{\psi(T)} - 1| \le 6.7\times 10^{-16}$, Suite 3) y las relaciones de conmutación canónicas $[\hat{a}_j(t), \hat{a}_k^\dagger(t)] = \hat{U}^\dagger [\hat{a}_j, \hat{a}_k^\dagger] \hat{U} = \delta_{jk}$.
- **Causalidad:** En el sistema abierto (cavidad + guía de ondas), la ecuación de Lindblad es completamente positiva y preserva la traza (CPTP; conservación de flujo auditada en Suite 4: $F_p + F_{2d} = 1.000002$). Todos los polos del coeficiente de reflexión $r_p(\delta_p)$ yacen estrictamente en el semiplano complejo inferior ($\operatorname{Im}(\delta_p) < 0$ para $\kappa_p,\kappa_d > 0$), satisfaciendo las relaciones de Kramers–Kronig y la causalidad retardada.

### 4.2. Procesos competitivos e inestabilidades a alta intensidad
1. **Desplazamiento Kerr cruzado inducido por el campo $X$:** Como $\chi^{(2)}_{\mathrm{eff}} = 3\chi^{(3)}\mathcal{E}_X$ proviene de un medio $\chi^{(3)}$, la misma amplitud $\mathcal{E}_X$ induce un desplazamiento de frecuencia $\Delta_K \propto \chi^{(3)}|\mathcal{E}_X|^2$. La Suite 6 demuestra que si no se precompensa en la sintonización del resonador, la eficiencia cae de $100\%$ a $\mathbf{94.12\%}$ en $|\Delta_K|/\kappa_d = 0.5$, $\mathbf{80.00\%}$ en $|\Delta_K|/\kappa_d = 1$ y $\mathbf{50.00\%}$ en $|\Delta_K|/\kappa_d = 2$. Como $\Delta_K$ es estático para un campo $X$ CW, puede compensarse ajustando la frecuencia de resonancia en frío; el límite real proviene de fluctuaciones de intensidad $\delta I_X/I_X$.
2. **Mezcla de cuatro ondas espontánea parásita ($2\omega_X \to \omega_s + \omega_i$):** Si el campo $X$ es óptico alterno ($\Omega_X \neq 0$) y $2\Omega_X \approx \omega_p$, dos fotones de $X$ pueden generar pares espontáneos de ruido incluso sin fotón incidente! **Criterio de supresión:** usar un campo $X$ estático DC ($\Omega_X = 0$) o bien elegir $\Omega_X$ lejos de $\omega_p/2$ (y con desajuste de fase masivo para $2\omega_X$).
3. **Ruptura del régimen determinista para entradas multifotón ($n_p \ge 2$):** En el bloque $n_p = 2$ ($\{\ket{2_p,0}, \ket{1_p,2}, \ket{0_p,4}\}$), los autovalores exactos del hamiltoniano trilineal son $\{-4g, 0, +4g\}$ (Suite 6) —**inconmensurables** con la frecuencia de Rabi $\sqrt{2}g$ del bloque $n_p = 1$! En el instante óptimo $t_{\pi/2} = \frac{\pi}{2\sqrt{2}g}$, una entrada $\ket{2_p,0}$ termina en una mezcla coherente $46.71\%\ket{2_p,0} + 23.23\%\ket{1_p,2} + 30.06\%\ket{0_p,4}$. Esto demuestra que el efecto «Trans-Am» actúa como un **filtro/divisor cuántico selectivo al número de fotones** (óptimo en $n_p = 1$), mientras que para $n_p \gg 1$ emergen colapsos y revivals no armónicos y efectos de ordenamiento temporal de Magnus (Christ *et al.* 2013; Quesada & Sipe 2014).

### 4.3. Dominio de validez de las aproximaciones
- **Aproximación de onda rotante (RWA):** Válida mientras $g_0 \ll \omega_p/2$ (en cQED, $g_0/\omega_0 \sim 10^{-3}$; en óptica, $\sim 10^{-8}$). Al entrar en el régimen ultrastrong ($g_0/\omega_0 \gtrsim 0.1$), los términos contrarrotantes rompen la conservación de $\hat{N}_{\mathrm{tot}}$ y generan fotones desde el vacío (efecto Casimir dinámico).
- **Aproximación semiclásica del campo $X$:** Válida mientras $\langle \hat{N}_X \rangle \gg 1$ y la depleción por conversión de un fotón sea $\sim 1/\langle \hat{N}_X \rangle \ll 1$.
- **Aproximación de Markov / input–output en cavidad:** Válida cuando $\kappa_p, \kappa_d \ll \omega_0$ y la función de acoplamiento guía–cavidad es plana sobre el ancho de banda $\sim \max(\kappa_p, \kappa_d, \sigma_p)$.

---

## Bloque 5: Contexto en la literatura y relevancia del artículo

### 5.1. Diferenciación frente al repositorio y la literatura general
- **Frente a `Walborn2010` y `Jabir2016` (repositorio):** Dichos trabajos estudian correlaciones espaciales en SPDC en el régimen perturbativo de baja ganancia con bombeo clásico no agotado. Nuestro manuscrito cierra la brecha hacia la **conversión determinista de un único fotón cuantizado** con purga espectral activa.
- **Frente a `Paper PVB/V15` (repositorio):** `Paper PVB` estudia marcos continuos de haces PVB, límites de Paley–Wiener y aplicaciones en RCF/turbulencia/CHSH, citando `Barral2017` sobre la insuficiencia de la óptica lineal. El presente estudio construye el **mecanismo no lineal complementario** capaz de generar pares degenerados puros $\ket{2_{\omega/2}}$ que luego pueden inyectarse en dichas fibras RCF o protocolos cuánticos.
- **Frente a la literatura general:** Brańczyk *et al.* (2011) y Dosseva *et al.* (2016) aplican apodización QPM para purificar *fotones anunciados* en SPDC débil ($P \ll 1$); Chekhova & Ou (2016) revisan interferómetros SU(1,1) de bombeo clásico; Walls & Barakat (1970) y Koshino (2009) estudian división determinista monomodo sin competencia espectral continua; Adler (1971) estudia división en vacío QED sin ingeniería de purga. **El hueco que llena este artículo** es la **unificación cuantitativa en un solo marco analítico** de: (i) ruptura de simetría tipo campo $X$, (ii) purga espectral multimodal alrededor de la degeneración (supergaussiana cuártica + cota $\zeta(4)$ en cavidad), y (iii) conversión determinista sin reconversión ($C_{\mathrm{nl}} = 1$) con caracterización exacta de pureza de Schmidt y selectividad multifotón.

### 5.2. Aporte principal del manuscrito
El aporte verificable central consiste en **tres criterios analíticos cerrados** que definen el diagrama de fase operativo del régimen tipo «Trans-Am»:
1. **Criterio de purga espectral:** $\rho \equiv |D_2|/\kappa_d \ge 10$ (cavidad) garantiza pureza degenerada $\mathcal{P}_{\mathrm{deg}} > 99.47\%$ ($\mathcal{L} < \frac{\pi^4}{180\rho^2}$); en onda viajera, $u_X(z)$ gaussiano con $\sigma_z = L/6$ suprime lóbulos laterales en $-56.07\,\mathrm{dB}$ con caída supergaussiana $e^{-\sigma_z^2\beta_2^2\delta\omega^4}$.
2. **Criterio de conversión determinista unidireccional:** $C_{\mathrm{nl}} \equiv \frac{4g_0^2}{\kappa_p\kappa_d} = 1$ (o $\mathcal{A} = \frac{\pi}{2\sqrt{2}}$ en pulso unitario cerrado), con ancho de banda $\sigma_p \lesssim 0.25\,\kappa_p$ y $\Delta_K/\kappa_d \ll 1$.
3. **Separación de plataformas:** Prueba cuantitativa de que el régimen es inalcanzable en vacío QED de laboratorio ($\kappa_{\mathrm{split}} \sim 10^{-78}\,\mathrm{m}^{-1}$), pero **inmediatamente verificable en circuitos superconductores cQED** ($C_{\mathrm{nl}} = 1$, $t_{\pi/2} \approx 35\,\mathrm{ns}$) y en el horizonte cercano de cavidades nanofotónicas de ultra-alto $Q$.
