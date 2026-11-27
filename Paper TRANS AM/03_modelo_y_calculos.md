# Fase 2 (Anexo Técnico) — Modelo Matemático Completo y Derivaciones Paso a Paso

**Proyecto:** `Paper TRANS AM`  
**Código de verificación:** [verify_trans_am.py](file:///c:/Users/sayal/OneDrive/Desktop/Repositorios/Paper%20orquesta/paper-orchestra/Paper%20TRANS%20AM/scripts/verify_trans_am.py)  
**Resultados auditados:** [verify_trans_am_results.json](file:///c:/Users/sayal/OneDrive/Desktop/Repositorios/Paper%20orquesta/paper-orchestra/Paper%20TRANS%20AM/scripts/verify_trans_am_results.json)

---

## 1. Del vértice cuártico al hamiltoniano cúbico efectivo inducido por el campo $X$

Partimos de la energía de interacción no lineal de menor orden permitida por la simetría de inversión/conjugación de carga en un medio centrosimétrico o vacío efectivo (en unidades SI):
$$H_{\mathrm{int}}^{(4)}(t) = -\frac{\varepsilon_0}{4}\int_V \mathrm{d}^3r\, \chi^{(3)}_{ijkl}\, E_i(\mathbf{r},t) E_j(\mathbf{r},t) E_k(\mathbf{r},t) E_l(\mathbf{r},t).$$
Descomponemos el campo total como $\mathbf{E}(\mathbf{r},t) = \mathbf{E}_X(\mathbf{r},t) + \hat{\mathbf{E}}_q(\mathbf{r},t)$, donde $\mathbf{E}_X$ es el campo de fondo clásico/semiclásico $X$ y $\hat{\mathbf{E}}_q = \hat{\mathbf{E}}_q^{(+)} + \hat{\mathbf{E}}_q^{(-)}$ es el campo electromagnético cuantizado en la convención de `Walborn2010`:
$$\hat{\mathbf{E}}_q^{(+)}(\mathbf{r},t) = \frac{i}{\sqrt{V}}\sum_{\mathbf{k},\sigma} \mathbf{e}_{\mathbf{k},\sigma}\sqrt{\frac{\hbar\omega_{\mathbf{k},\sigma}}{2\varepsilon_0 n^2(\mathbf{k},\sigma)}}\,\hat{a}_{\mathbf{k},\sigma}\,e^{i(\mathbf{k}\cdot\mathbf{r}-\omega_{\mathbf{k},\sigma}t)}.$$
Expandiendo $(E_X + \hat{E}_q)^4 = E_X^4 + 4 E_X^3 \hat{E}_q + 6 E_X^2 \hat{E}_q^2 + 4 E_X \hat{E}_q^3 + \hat{E}_q^4$, los términos físicamente relevantes para la óptica cuántica de un fotón incidente son:
1. **Término cúbico efectivo ($4 E_X \hat{E}_q^3$):** Produce $\chi^{(2)}_{\mathrm{eff},ijk}(\mathbf{r},t) = 3\chi^{(3)}_{ijkl}\,E_{X,l}(\mathbf{r},t)$ (el factor $4/4 = 1$ en $H_{\mathrm{int}}^{(4)}$, equivalente a $\frac{1}{3}$ del término simetrizado $\frac{1}{3}\varepsilon_0\chi^{(2)}_{\mathrm{eff}}\hat{E}_q^3$).
2. **Término de desplazamiento Kerr cruzado ($6 E_X^2 \hat{E}_q^2$):** Renormaliza linealmente las frecuencias modales en $\Delta\omega_K \propto -\frac{3}{2}\frac{\omega}{n^2}\chi^{(3)}|\mathcal{E}_X|^2$, que permanece constante si $E_X$ es estacionario.
3. **Término Kerr cuántico ($\hat{E}_q^4$):** De orden de un único fotón ($\propto \hbar\omega/(\varepsilon_0 V)$), despreciable salvo en cavidades ultrapequeñas donde añade un desplazamiento anharmónico $U_{\mathrm{Kerr}}\hat{a}_d^{\dagger 2}\hat{a}_d^2$ evaluado en la Sección 6.

Sustituyendo $E_X(z,t) = \mathcal{E}_X u_X(z) e^{i(K_X z - \Omega_X t)} + \mathrm{c.c.}$ y reteniendo los términos resonantes (RWA) en un canal transversal monomodo (o sector OAM fijo $\ell_p = \ell_s + \ell_i$), obtenemos el hamiltoniano efectivo de onda viajera (marco de interacción):
$$\hat{H}_I(t) = \frac{\hbar}{2}\iiint \mathrm{d}\omega_p\,\mathrm{d}\omega_s\,\mathrm{d}\omega_i\, \tilde{g}(\omega_p;\omega_s,\omega_i)\, \Phi_X\!\bigl(\Delta k_{\mathrm{eff}}\bigr)\, e^{i(\omega_s+\omega_i-\omega_p+\Omega_X)t}\,\hat{a}_p(\omega_p)\hat{a}_d^\dagger(\omega_s)\hat{a}_d^\dagger(\omega_i) + \mathrm{H.c.}$$
donde $\Phi_X(\Delta k) = \frac{1}{L_{\mathrm{eff}}}\int_{-L/2}^{L/2} u_X(z) e^{i\Delta k\, z}\,\mathrm{d}z$.

---

## 2. Expansión de dispersión y teorema de purga supergaussiana cuártica

Alrededor de $\omega_0 = \omega_p/2$, expandimos $k(\omega_0 \pm \delta\omega) = \sum_{n=0}^\infty \frac{\beta_n}{n!}(\pm\delta\omega)^n$:
$$k(\omega_0+\delta\omega) + k(\omega_0-\delta\omega) = 2k(\omega_0) + \beta_2(\omega_0)(\delta\omega)^2 + \frac{1}{12}\beta_4(\omega_0)(\delta\omega)^4 + \mathcal{O}(\delta\omega^6).$$
Con $K_X = k(\omega_p) - 2k(\omega_0)$, el desajuste de fase efectivo es puramente par:
$$\Delta k_{\mathrm{eff}}(\delta\omega) = -\beta_2(\omega_0)(\delta\omega)^2 - \frac{1}{12}\beta_4(\omega_0)(\delta\omega)^4 - \mathcal{O}(\delta\omega^6).$$
Para un perfil gaussiano $u_X(z) = \exp[-z^2/(2\sigma_z^2)]$ (límite analítico $\sigma_z \ll L$):
$$\Phi_{\mathrm{Gauss}}(\Delta k) = \frac{1}{\sqrt{2\pi}\sigma_z}\int_{-\infty}^{\infty} e^{-z^2/(2\sigma_z^2)} e^{i\Delta k\,z}\,\mathrm{d}z = \exp\!\left(-\frac{1}{2}\sigma_z^2 \Delta k^2\right).$$
Sustituyendo $\Delta k = -\beta_2(\delta\omega)^2$ y tomando el módulo cuadrado (verificado simbólicamente por SymPy en Suite 1):
$$|\Phi_{\mathrm{Gauss}}(\delta\omega)|^2 = \exp\!\left[-\sigma_z^2 \beta_2^2 (\delta\omega)^4\right] = \exp\!\left[-\left(\frac{\delta\omega}{\Delta\omega_G}\right)^4\right], \qquad \Delta\omega_G \equiv \frac{1}{\sqrt{\sigma_z |\beta_2|}}.$$
Al truncar $u_X(z)$ exactamente al intervalo finito $[-L/2, L/2]$ con $\sigma_z = L/6$ (Suite 2), el error máximo frente a la supergaussiana analítica es $6.23\times 10^{-3}$ y el piso de lóbulos laterales es **$-56.07\,\mathrm{dB}$** (frente a **$-13.26\,\mathrm{dB}$** para $u_X$ uniforme).

---

## 3. Dispersión de cavidad y cota analítica $\zeta(4)$ de pureza degenerada

En un resonador óptico de longitud de recorrido $\mathcal{L}_{\mathrm{cav}}$, las frecuencias resonantes satisfacen $k(\omega_m)\mathcal{L}_{\mathrm{cav}} = 2\pi(m_0 + m)$. Invirtiendo $k(\omega_0 + \Delta\omega_m) - k(\omega_0) = \frac{2\pi m}{\mathcal{L}_{\mathrm{cav}}}$ mediante la expansión de Taylor hasta segundo orden ($\beta_1 = 1/v_g$):
$$\beta_1 \Delta\omega_m + \frac{1}{2}\beta_2 (\Delta\omega_m)^2 \approx \frac{2\pi m}{\mathcal{L}_{\mathrm{cav}}} \implies \Delta\omega_m = \underbrace{\frac{2\pi v_g}{\mathcal{L}_{\mathrm{cav}}}}_{D_1} m - \frac{1}{2}\underbrace{\bigl(v_g \beta_2 D_1^2\bigr)}_{-D_2} m^2 + \mathcal{O}(m^3),$$
es decir, $\omega_m = \omega_0 + m D_1 + \frac{1}{2}m^2 D_2$ con $D_2 = -v_g \beta_2 D_1^2$. Por tanto, para todo par simétrico $(+m,-m)$:
$$\Delta_m \equiv (\omega_{+m} + \omega_{-m}) - 2\omega_0 = m^2 D_2.$$

---

## 4. Dinámica cuántica exacta en el subespacio de un fotón entrante

### 4.1. Sistema cerrado unitario (pulso $\pi/2$ y competencia de $M$ pares)
En la base de un fotón de bombeo $\{\ket{1_p,\mathrm{vac}},\, \ket{0_p,2_0},\, \ket{0_p,1_{+1},1_{-1}}, \dots, \ket{0_p,1_{+M},1_{-M}}\}$, el hamiltoniano en el marco rotante con $\omega_p = 2\omega_0$ es la matriz real simétrica de dimensión $(M+2)\times(M+2)$:
$$\frac{\hat{H}_{\mathrm{sub}}}{\hbar} = \begin{pmatrix} 0 & \sqrt{2}\,g_0 & g_1 & \cdots & g_M \\ \sqrt{2}\,g_0 & 0 & 0 & \cdots & 0 \\ g_1 & 0 & D_2 & \cdots & 0 \\ \vdots & \vdots & \vdots & \ddots & \vdots \\ g_M & 0 & 0 & \cdots & M^2 D_2 \end{pmatrix}.$$
Para $M = 0$ (límite $|D_2|/g \to \infty$), el bloque $2\times 2$ se exponentia exactamente:
$$\ket{\psi(t)} = \cos\!\bigl(\sqrt{2}\,g_0 t\bigr)\ket{1_p,0_0} - i\sin\!\bigl(\sqrt{2}\,g_0 t\bigr)\ket{0_p,2_0},$$
alcanzando $P(\ket{0_p,2_0}) = 1$ en $g_0 T = \mathcal{A}_* = \frac{\pi}{2\sqrt{2}} \approx 1.11072$.

Con $M$ pares competidores ($g_m = g_0 = g$), la teoría de perturbaciones dependiente del tiempo de primer orden sobre la amplitud $c_p(\tau) \approx \cos(\sqrt{2}g\tau)$ da en $t = T$:
$$|c_m(T)|^2 = \left|-i g \int_0^T e^{-i m^2 D_2 (T-\tau)}\cos(\sqrt{2}g\tau)\,\mathrm{d}\tau\right|^2 \underset{|D_2|\gg g}{\approx} \frac{g^2}{m^4 D_2^2},$$
por lo que la fuga total a canales no degenerados queda acotada por la función zeta de Riemann $\zeta(4) = \pi^4/90$:
$$P_{\mathrm{non-deg}}(T) \approx \frac{g^2}{D_2^2}\sum_{m=1}^{\infty}\frac{1}{m^4} = \frac{\pi^4}{90}\left(\frac{g}{D_2}\right)^2 \approx 1.0823\left(\frac{g}{D_2}\right)^2$$
(cota superior universal conservadora $4\zeta(4)(g/D_2)^2$). La diagonalización exacta (Suite 3, $M = 20$) confirma: para $D_2/g = 10$, $P(\ket{2_0}) = 0.98320$ y $P_{\mathrm{non-deg}} = 0.01226$ (asintótico $0.01082$); para $D_2/g = 20$, $P(\ket{2_0}) = 0.99638$ y $P_{\mathrm{non-deg}} = 0.00278$ (asintótico $0.00271$).

### 4.2. Comparación exacta con vacío comprimido de bombeo clásico (techo de $19.25\%$)
Para un estado de vacío comprimido monomodo $\hat{S}(r)\ket{0} = \frac{1}{\sqrt{\cosh r}}\sum_{n=0}^\infty \frac{\sqrt{(2n)!}}{2^n n!}(-\tanh r)^n\ket{2n}$, la probabilidad de obtener exactamente $2$ fotones ($n = 1$) es:
$$P_{\mathrm{sq}}(2) = \frac{1}{2}\frac{\tanh^2 r}{\cosh r} = \frac{1}{2}u(1 - u^2), \qquad u \equiv \operatorname{sech} r \in (0, 1].$$
Derivando respecto de $u$: $1 - 3u^2 = 0 \implies u_* = 1/\sqrt{3}$ ($r_* = \operatorname{arccosh}\sqrt{3} \approx 1.1462$), lo que fija un techo universal estricto:
$$\max_{r \ge 0} P_{\mathrm{sq}}(2) = \frac{1}{3\sqrt{3}} \approx 0.19245 \quad (19.25\%).$$
Análogamente, en SPDC no degenerada de bombeo clásico (vacío comprimido bimodo), $P_{\mathrm{TMSV}}(1_s,1_i) = \tanh^2 r / \cosh^2 r \le 1/4 = 25\%$. La cuantización trilineal rompe ambos techos y alcanza $100\%$.

---

## 5. Teoría exacta input–output en cavidad abierta y condición $C_{\mathrm{nl}} = 1$

Consideremos un resonador acoplado a una guía de entrada/salida de un solo lado con tasas de acoplamiento externas $\kappa_{p,\mathrm{ext}}, \kappa_{d,\mathrm{ext}}$ y pérdidas intrínsecas $\kappa_{p,\mathrm{int}}, \kappa_{d,\mathrm{int}}$ ($\kappa_{p,d} = \kappa_{p,d,\mathrm{ext}} + \kappa_{p,d,\mathrm{int}}$). Para un fotón incidente monocromático con desintonía $\delta_p = \omega_{\mathrm{in}} - \omega_p$, en el subespacio de excitación única antes de la emisión del primer fotón hijo, las amplitudes $c_p, c_{2d}, c_m$ obedecen el sistema lineal exacto de Heisenberg–Langevin / hamiltoniano no hermítico efectivo:
$$\left(\frac{\kappa_p}{2} - i\delta_p\right) c_p + i\sqrt{2}\,g_0 c_{2d} + i\sum_{m=1}^M g_m c_m = \sqrt{\kappa_{p,\mathrm{ext}}}\, s_{\mathrm{in}},$$
$$\bigl(\kappa_d - i\delta_p\bigr) c_{2d} + i\sqrt{2}\,g_0 c_p = 0, \qquad \bigl(\kappa_d - i(\delta_p - m^2 D_2)\bigr) c_m + i g_m c_p = 0.$$
*(Obsérvese que la tasa de decaimiento de amplitud del estado $\ket{0_p, 2_0}$ es $\frac{1}{2}(2\kappa_d) = \kappa_d$, y la del estado $\ket{0_p, 1_{+m}, 1_{-m}}$ es $\frac{1}{2}(\kappa_d + \kappa_d) = \kappa_d$.)*

Eliminando $c_{2d}$ y $c_m$ algebraicamente obtenemos la **autoenergía no lineal total**:
$$\Sigma_{\mathrm{tot}}(\delta_p) = \underbrace{\frac{2 g_0^2}{\kappa_d - i\delta_p}}_{\Sigma_0(\delta_p)} + \underbrace{\sum_{m=1}^M \frac{g_m^2}{\kappa_d - i(\delta_p - m^2 D_2)}}_{\Sigma_{\mathrm{non-deg}}(\delta_p)}.$$
Aplicando la relación exacta input–output $s_{\mathrm{out}} = s_{\mathrm{in}} - \sqrt{\kappa_{p,\mathrm{ext}}}\,c_p$:
$$r_p(\delta_p) = 1 - \frac{\kappa_{p,\mathrm{ext}}}{\frac{\kappa_p}{2} - i\delta_p + \Sigma_{\mathrm{tot}}(\delta_p)}.$$
En el límite ideal monomodo sin pérdidas ($\kappa_{p,\mathrm{ext}} = \kappa_p$, $\kappa_{d,\mathrm{ext}} = \kappa_d$, $\Sigma_{\mathrm{non-deg}} \to 0$) y en resonancia ($\delta_p = 0$), definiendo la **cooperatividad no lineal**:
$$C_{\mathrm{nl}} \equiv \frac{4 g_0^2}{\kappa_p \kappa_d},$$
resulta:
$$r_p(0) = \frac{C_{\mathrm{nl}} - 1}{C_{\mathrm{nl}} + 1}, \qquad \eta_{1\to 2}(0) = 1 - |r_p(0)|^2 = \frac{4 C_{\mathrm{nl}}}{(1 + C_{\mathrm{nl}})^2}.$$
Por tanto, $C_{\mathrm{nl}} = 1 \iff \eta_{1\to 2}(0) = 1$ (conversión determinista sin reflexión ni reconversión). Con modos no degenerados presentes ($\rho = D_2/\kappa_d$), las tasas de ramificación en resonancia son $\Gamma_0 = \operatorname{Re}\Sigma_0(0) = \frac{2g_0^2}{\kappa_d}$ y $\Gamma_m = \operatorname{Re}\Sigma_m(0) = \frac{g_m^2 \kappa_d}{\kappa_d^2 + m^4 D_2^2}$, dando la pureza de ramificación exacta:
$$\mathcal{P}_{\mathrm{deg}} = \frac{\Gamma_0}{\Gamma_0 + \sum_{m=1}^M \Gamma_m} = \frac{1}{1 + \frac{1}{2}\sum_{m=1}^M (1 + m^4\rho^2)^{-1}} > \frac{1}{1 + \frac{\pi^4}{180\rho^2}}.$$

### Pureza espectral de Schmidt del par emitido
El proceso en cascada $\ket{2_0} \xrightarrow{2\kappa_d} \ket{1_0} \xrightarrow{\kappa_d} \ket{0_0}$ produce para un paquete incidente $\alpha_p(\omega_1+\omega_2)$ una amplitud espectral conjunta de salida:
$$\Psi_{\mathrm{out}}(\omega_1,\omega_2) \propto \frac{\alpha_p(\omega_1+\omega_2)\,(\kappa_d - i(\omega_1+\omega_2))}{\bigl[\frac{\kappa_p}{2}-i(\omega_1+\omega_2)+\Sigma_0(\omega_1+\omega_2)\bigr]\bigl(\frac{\kappa_d}{2}-i\omega_1\bigr)\bigl(\frac{\kappa_d}{2}-i\omega_2\bigr)}.$$
Nótese que el denominador de emisión $(\frac{\kappa_d}{2}-i\omega_1)(\frac{\kappa_d}{2}-i\omega_2)$ es **perfectamente separable**, de modo que toda correlación espectral proviene exclusivamente del factor $\alpha_p(\omega_1+\omega_2)$ (conservación de energía del bombeo). La descomposición SVD exacta (Suite 4) muestra que al aumentar $\sigma_p/\kappa_d$ de $0.1$ a $4.0$, la pureza espectral crece de $P_{\mathrm{spec}} = 0.273$ ($K = 3.66$) a $P_{\mathrm{spec}} = 0.964$ ($K = 1.04$).

---

## 6. Escalas físicas y estabilidad multifotón / Kerr

1. **QED magnética de Adler (1971):** $\kappa_{\mathrm{split}} = \frac{\alpha^3}{60\pi^2}\bigl(\frac{26}{315}\bigr)^2 \frac{1}{\lambda_C}\bigl(\frac{B_X}{B_{\mathrm{cr}}}\bigr)^6\bigl(\frac{\hbar\omega}{m_ec^2}\bigr)^5$, con $B_{\mathrm{cr}} = \frac{m_e^2 c^2}{e\hbar} = 4.414\times 10^9\,\mathrm{T}$. Evaluado exactamente en Suite 5: $1.44\times 10^{-78}\,\mathrm{m}^{-1}$ (óptico $2\,\mathrm{eV}$ en $10\,\mathrm{T}$) vs. $3.32\times 10^{-9}\,\mathrm{m}^{-1}$ (rayos X $100\,\mathrm{keV}$ en $0.1\,B_{\mathrm{cr}}$).
2. **Circuito QED superconductor:** $g_0/2\pi = 5\,\mathrm{MHz}$, $\kappa_p/2\pi = \kappa_d/2\pi = 10\,\mathrm{MHz} \implies C_{\mathrm{nl}} = 1.00$ y $t_{\pi/2} = 35.36\,\mathrm{ns}$.
3. **Resonador nanofotónico integrado ($\mathrm{LiNbO}_3$/$\mathrm{AlGaAs}$):** $g_0/2\pi = 1\,\mathrm{MHz}$, $\kappa/2\pi = 20\,\mathrm{MHz} \implies C_{\mathrm{nl}} = 0.01$ ($\eta_{1\to 2} = 3.92\%$), escalando a $C_{\mathrm{nl}} = 1$ al mejorar $g_0/\kappa$ en un factor $10$.
4. **Dinámica de $n_p = 2$ fotones:** En la base $\{\ket{2_p,0},\ket{1_p,2},\ket{0_p,4}\}$, $H^{(2)}/\hbar = g\begin{psmallmatrix}0 & 2 & 0\\ 2 & 0 & 2\sqrt{3}\\ 0 & 2\sqrt{3} & 0\end{psmallmatrix}$ tiene autovalores exactos $\{-4g, 0, +4g\}$. En $t_{\pi/2} = \frac{\pi}{2\sqrt{2}g}$, $P(2_p,0)=0.4671$, $P(1_p,2)=0.2323$, $P(0_p,4)=0.3006$ (Suite 6).
5. **Desintonía Kerr residual $\Delta_K$:** Con $C_{\mathrm{nl}} = 1$, $\eta_{1\to 2}(\Delta_K) = \left[1 + \frac{1}{4}(\Delta_K/\kappa_d)^2\right]^{-1}$ (en el punto resonante donde $\Sigma_0 = \frac{2g_0^2}{\kappa_d + i\Delta_K}$): verificado exactamente en Suite 6 ($\Delta_K/\kappa_d = 0.5 \implies 0.94118$, $1.0 \implies 0.80000$, $2.0 \implies 0.50000$!).
