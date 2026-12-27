# Operational Thickness, High-Precision Lifshitz Dispersion Estimates, and Facet Resolvability for Equilibrium Ice Premelting Layers (`PC-1240`)

**Claim type:** Partial result (theoretical, electrodynamic, thermodynamic, and metrological framework + reproducible numerical cross-model computation + verbatim primary-source errata audit; does **not** supply new laboratory measurements on pristine single-crystal hexagonal ice Ih along the sublimation line).

**Problem statement (`PC-1240`):** Determine the equilibrium quasi-liquid-film thickness on clean, orientation-identified basal $\{0001\}$ and primary prism $\{10\bar{1}0\}$ faces of hexagonal ice Ih along the ice–vapor sublimation line as $T \to T_t^- = 273.16\,\mathrm{K}$, using a common operational thickness relating each probe's signal to that definition with uncertainty, and assess whether controlled measurements of vapor pressure, surface preparation, and temperature can establish the two curves, their limiting behavior, and any facet difference near $T_t$.

---

## Executive Answer & Scope Boundary

1. **What is established here (quantitatively):**
   - **Common operational thickness & Gibbs offset (Section 1):** Defining $h_{\mathrm{op}}(T, p_v) := \langle z_{\mathrm{lv}}(\mathbf{r}_\parallel) - z_{\mathrm{sl}}(\mathbf{r}_\parallel) \rangle$, the symmetric diffuse-interface identity shows that excess-mass thickness depends by a factor of $(\rho_l - \rho_v)/(\rho_l - \rho_i) = 12.0259$ on the choice of reference plane, placing the Gibbs equimolar dividing plane at $z_G - z_{\mathrm{sl}} = 1.090695\,h_{\mathrm{int}}$ ($9.1\%$ above $z_{\mathrm{lv}}$). Forward transfer kernels and explicit bias/uncertainty bounds are derived for ellipsometry/Brewster reflectometry, glancing-angle X-ray scattering, SFG/ATR-IR, AP-XPS, surface thermal fluctuation spectroscopy, AFM force curves, and heterogeneous droplet contamination.
   - **Dispersion forces & triple-point limit across five dielectric models (Section 2):** The positive ice/water/vapor Hamaker sign ($A_{\mathrm{iwa}}(0) > 0$, opposing complete surface melting; reported as $9.54\,\mathrm{zJ}$ Hayashi-CSF and $2.30\,\mathrm{zJ}$ DFT) and its minimal-model values ($h_e \approx 1.16\,\mathrm{nm}$, $g(h_e) = -0.135\,\mathrm{mJ\,m^{-2}}$, $\theta_e = 3.4^\circ$, $p_{\mathrm{sp}}/p_{\mathrm{wv}} \approx 1.0009$) were **already established by Luengo-Márquez, Izquierdo-Ruiz & MacDowell (2022, `arXiv:2205.04078v2`)**. **What our work adds** is reproducible high-precision **numerical estimates** — 160-bit Arb (`python-flint 0.9.0`) partial sums with extrapolated high-frequency tails (not proven tail enclosures) across Hayashi, Heller, and DFT, plus an IEEE-754 double-precision partial sum ($N = 10{,}000$) for Fiedler et al. (2020) × Ice-LM (correcting the linear $n=0$ approximation by $18.5\%$ for `w/a/w`) — a 40-dps `mpmath` single-mode quadrature check (`n=1, 760 nm`, relative error $3.754 \times 10^{-16}$), a spline-based Kramers–Kronig causality audit of the CSF ansatz ($1.911\%$ water / $1.772\%$ ice peak deviation, $A_{\mathrm{iwa}}^{\mathrm{KK}}(0) = 9.5602\,\mathrm{zJ}$), and ordinary-quadrature retarded sign-reversal estimates $h^* = 742.86\,\mathrm{nm}$ (Hayashi-CSF), $773.32\,\mathrm{nm}$ (Hayashi-KK), $806.13\,\mathrm{nm}$ (Heller), $906.02\,\mathrm{nm}$ (Fiedler×Ice), and $163.58\,\mathrm{nm}$ (DFT), all recomputed from scratch by `verify.py`. Across all five models, $A_{\mathrm{iwa}}(0)$ spans $2.3156$ (DFT) to $11.1607\,\mathrm{zJ}$ (Fiedler×Ice).
   - **UV sensitivity & uniaxial birefringence facet bound (Section 2.4–2.5):** A symmetric $\pm 4.946\%$ opposite error between $\varepsilon_w(i\xi)$ and $\varepsilon_i(i\xi)$ for $\hbar\xi \ge 7\,\mathrm{eV}$ flips $A_{\mathrm{iwa}}(0)$ negative, quantitatively explaining the sign reversal of Elbaum & Schick (1991). Exact uniaxial Lifshitz evaluation for birefringent ice Ih ($\Delta n = +0.0014$) yields $A_{\mathrm{iwa}}^{\mathrm{basal}} < A_{\mathrm{iwa}}^{\mathrm{prism}}$ by only $0.458\%$ ($0.946\%$ including static anisotropy), producing $\Delta h_{\mathrm{bp}} = +0.0013\,\mathrm{nm}$ ($1.3\,\mathrm{pm}$). Thus, **optical anisotropy cannot generate a measurable facet difference**; any resolvable difference must stem from short-range structural packing and facet roughening.
   - **Equilibrium curves, crossover, impurities & facet resolvability (Section 3):** Reproducing `arXiv:2205.04078v2`'s non-retarded Hayashi minimal-model benchmark ($1.1607\,\mathrm{nm}$, $-0.1363\,\mathrm{mJ\,m^{-2}}$, $3.440^\circ$, $p_{\mathrm{sp}}/p_{\mathrm{wv}} = 1.000895$ vs. published $\approx 1.16\,\mathrm{nm}$, $-0.135\,\mathrm{mJ\,m^{-2}}$, $3.4^\circ$, $1.0009$), **our work adds** the numerical retarded equilibrium ($1.1709\,\mathrm{nm}$, $-0.1198\,\mathrm{mJ\,m^{-2}}$, $3.225^\circ$, barrier $0.579\,\mathrm{pJ\,m^{-2}}$ at $1096.6\,\mathrm{nm}$), Heller/DFT spinodal windows (DFT: $1.5205\,\mathrm{nm}$, $1.348^\circ$, $p_{\mathrm{sp}}/p_{\mathrm{wv}} = 1.000118$, $\delta T_{\mathrm{sp}} = 12.22\,\mathrm{mK}$), exact Murphy–Koop (2005) deviations from Clausius–Clapeyron, coupling of `TIP4P/Ice` oscillatory potentials (`arXiv:2003.02945` Table S1) to DLP tails (predicting two nearly degenerate basal minima), the crossover exponent $\beta_{\mathrm{eff}} = -d\ln h / d\ln|\Delta T|$ sweeping $0.429$ ($-50\,\mathrm{K}$) $\to 0.279$ ($-10\,\mathrm{K}$) $\to 0.144$ ($-1\,\mathrm{K}$) $\to 8.9 \times 10^{-5}$ ($-0.1\,\mathrm{mK}$) (mimicking $(-\Delta T)^{-1/3}$ without diverging), and exact nonlinear 1:1 Poisson–Boltzmann double-layer bounds (replacing the invalid linearized estimate from the initial draft) — all recomputed from scratch by `verify.py`.
   - **Experimental answer:** **Yes in principle, not yet achieved in existing data.** Controlled experiments *can* determine both curves and resolve a facet difference of $\Delta h_{\mathrm{bp}} \sim 0.1\text{–}0.2\,\mathrm{nm}$ **only if** they simultaneously achieve (i) pristine vapor-grown single-crystal basal and prism facets with $< 0.01\,\mu\mathrm{mol\,m^{-2}}$ ionic contamination ($< 0.006\,\mathrm{ions\,nm^{-2}}$) and uncompensated surface charge kept well below the nonlinear 1:1 Poisson–Boltzmann thresholds ($|\sigma_s| < 0.27\,\mathrm{mC\,m^{-2}}$ symmetric / $< 0.55\,\mathrm{mC\,m^{-2}}$ neutral vapor for $< 0.1\,|\Pi_{\mathrm{vdW}}|$ at $2\,\mathrm{nm}$, full balance at $2.77$ / $6.00\,\mathrm{mC\,m^{-2}}$; $< 0.011$ / $< 0.022\,\mathrm{mC\,m^{-2}}$ for $< 0.1\,|\Pi_{\mathrm{vdW}}|$ at $10\,\mathrm{nm}$, full balance at $0.109$ / $0.220\,\mathrm{mC\,m^{-2}}$; primary-minimum unbinding at $3.63$ / $7.88\,\mathrm{mC\,m^{-2}}$), (ii) temperature stability and thermal-gradient suppression $\delta T \ll 10\,\mathrm{mK}$ (equivalently vapor-pressure control $\delta p_v/p_v \ll 10^{-4}$, i.e., $< 0.06\,\mathrm{Pa}$ near $T_t$), (iii) direct in situ surface imaging to bound condensed-droplet area fraction $f_d \ll 10^{-5}$ alongside quantitative depth profiling, and (iv) per-facet operational thickness uncertainty $\sigma_h \le 0.014\,\mathrm{nm}$ ($5\sigma$) or $0.024\,\mathrm{nm}$ ($3\sigma$) to resolve $\Delta h_{\mathrm{bp}} = 0.10\,\mathrm{nm}$ ($0.028\,\mathrm{nm}$ / $0.047\,\mathrm{nm}$ for $0.20\,\mathrm{nm}$).
2. **What remains open (why this is a partial result):** No new laboratory experiment is reported here; the true short-range structural potential $g_{\mathrm{sr}}(h)$ (including the $\sim 9\,\mathrm{nm}$ thick film reported under supersaturated droplets by Murata et al. 2016 and the mismatch between $\lesssim 1\,\mathrm{Pa}$ theoretical and several-Pa experimental kinetic-boundary separations), exact ice bulk/surface proton-defect charge regulation, and the discrepancy between $\sim 0.6^\circ\text{–}2.3^\circ$ vapor-condensed droplets and $\sim 12^\circ$ deposited millimeter droplets remain unresolved experimentally.

---

## 1. Common Operational Thickness and Probe-Transfer Relations

### 1.1 Exact Dividing-Surface Definition and Gibbs Excess Theorem

Following Benet et al. (2019) and Llombart et al. (2020), we represent the fluctuating premelted interface by two single-valued height fields parallel to the crystal plane $\mathbf{r}_\parallel = (x,y)$: the ice–film boundary $z_{\mathrm{sl}}(\mathbf{r}_\parallel)$ and the film–vapor boundary $z_{\mathrm{lv}}(\mathbf{r}_\parallel)$. The **common operational thickness** is

$$h_{\mathrm{op}}(T, p_v) := \bigl\langle z_{\mathrm{lv}}(\mathbf{r}_\parallel) - z_{\mathrm{sl}}(\mathbf{r}_\parallel) \bigr\rangle.$$

In molecular simulations, $h_{\mathrm{op}}$ is distinct from the mass-equivalent thickness $h_m = \frac{1}{2} N_{\mathrm{liq}} / (A \rho_l)$ (which divides total liquid-like molecule count by bulk liquid density $\rho_l$, ignoring packing voids and order-parameter cutoff bias, e.g. $\bar{q}_6$ vs. CHILL+ vs. PTM RMSD).

**Proposition 1 (Diffuse-Interface Gibbs Excess Identity).** Consider a planar three-phase density profile built from symmetric odd-sigmoid transitions of arbitrary finite widths $\xi_{\mathrm{sl}}, \xi_{\mathrm{lv}} > 0$ centered at $z_{\mathrm{sl}}$ and $z_{\mathrm{lv}}$ with $h_{\mathrm{int}} = z_{\mathrm{lv}} - z_{\mathrm{sl}}$:

$$\rho(z) = \rho_i + \frac{\rho_l - \rho_i}{2}\!\left[1 + \tanh\!\left(\frac{z - z_{\mathrm{sl}}}{\xi_{\mathrm{sl}}}\right)\right] + \frac{\rho_v - \rho_l}{2}\!\left[1 + \tanh\!\left(\frac{z - z_{\mathrm{lv}}}{\xi_{\mathrm{lv}}}\right)\right].$$

*Proof.* Because $1 + \tanh(u) - 2\Theta(u)$ is an odd, exponentially decaying function of $u$ on $(-\infty, \infty)$, its integral over $\mathbb{R}$ vanishes identically (explicitly, $\int_{-\infty}^0 \frac{1+\tanh(u)}{2}\,du = \int_0^\infty \frac{1-\tanh(u)}{2}\,du = \frac{\ln 2}{2}$). Therefore, the mass integral over $[-L, L]$ (as $L \to \infty$) equals that of the sharp-kink slab:

$$\int_{-L}^{L}\rho(z)\,dz = \rho_i(z_{\mathrm{sl}} + L) + \rho_l h_{\mathrm{int}} + \rho_v(L - z_{\mathrm{lv}}) + O(e^{-2h_{\mathrm{int}}/\xi}).$$

Comparing against a two-phase ice–vapor reference step placed at $z_0$ yields three exact operational consequences (evaluated at $\rho_l = 999.84\,\mathrm{kg\,m^{-3}}$, $\rho_i = 916.70\,\mathrm{kg\,m^{-3}}$, $\rho_v = 0.00485\,\mathrm{kg\,m^{-3}}$ at $T_t = 273.16\,\mathrm{K}$):

1. Excess mass relative to $z_0 = z_{\mathrm{sl}}$: $\Gamma_{\mathrm{ex}}(z_{\mathrm{sl}}) = (\rho_l - \rho_v) h_{\mathrm{int}}$.
2. Excess mass relative to $z_0 = z_{\mathrm{lv}}$: $\Gamma_{\mathrm{ex}}(z_{\mathrm{lv}}) = (\rho_l - \rho_i) h_{\mathrm{int}}$.
3. **Reference-plane amplification factor:** $\Gamma_{\mathrm{ex}}(z_{\mathrm{lv}})/\Gamma_{\mathrm{ex}}(z_{\mathrm{sl}}) = (\rho_l - \rho_i)/(\rho_l - \rho_v) = 0.083154$ (a **$12.0259\times$** difference).
4. **Gibbs equimolar dividing surface ($\Gamma_{\mathrm{ex}}(z_G) = 0$):**

$$z_G - z_{\mathrm{sl}} = \frac{\rho_l - \rho_v}{\rho_i - \rho_v}\,h_{\mathrm{int}} = 1.090695\,h_{\mathrm{int}}.$$

Because $\rho_l > \rho_i$ (water's density anomaly), the Gibbs equimolar plane lies **$9.07\%$ above** the film–vapor dividing surface $z_{\mathrm{lv}}$ (whereas for normal solids with $\rho_l < \rho_s$, it lies below). $\square$

### 1.2 Probe-Specific Forward Transfer Kernels and Bias/Uncertainty Budgets

| Probe (representative study) | Measured observable | Forward map to $h_{\mathrm{op}}$ | Dominant systematic bias / uncertainty |
| :--- | :--- | :--- | :--- |
| **Ellipsometry / Brewster reflectometry** (Beaglehole & Nason 1980; Furukawa et al. 1987; Elbaum et al. 1993) | Brewster ellipticity $\rho_B = \operatorname{Im}(r_p/r_s)\big|_{\theta_B}$ | Drude integral $\rho_B = \frac{\pi}{\lambda}\frac{\sqrt{\varepsilon_i+\varepsilon_v}}{\varepsilon_i-\varepsilon_v}\int \frac{(\varepsilon(z)-\varepsilon_i)(\varepsilon(z)-\varepsilon_v)}{\varepsilon(z)}\,dz = \frac{\pi}{\lambda}\frac{\sqrt{\varepsilon_i+\varepsilon_v}}{\varepsilon_i-\varepsilon_v} J_w h_{\mathrm{op}}$ | $n_w = 1.333, n_i = 1.309 \implies J_w = 0.02772$. A $\Delta n_{\mathrm{QLL}} = \pm 0.005$ shift biases $h$ by **$+22.2\% / -21.8\%$**. A diffuse ice–vapor roughness layer ($\varepsilon_{\mathrm{mid}} = \frac{1}{2}(\varepsilon_i+\varepsilon_v)$) has $J_{\mathrm{rough}} = -0.09380$, producing **$-3.3835\,\mathrm{nm}$ per nm** of effective mixing width (opposite sign!). |
| **Glancing-angle X-ray scattering** (Lied et al. 1994; Dosch et al. 1995, 1996) | Bragg/CTR intensity $I(\alpha_i)$ and liquid diffuse halo | Attenuation $I/I_0 \sim e^{-2h_{\mathrm{op}}/\Lambda(\alpha_i)}$ with evanescent depth $\Lambda(\alpha_i) = \lambda/(4\pi\operatorname{Im}\sqrt{\sin^2\alpha_i - \sin^2\alpha_c})$ | Sensitive to orientational/translational disorder depth (includes disordered ice Ih bilayers, shifting $z_{\mathrm{sl}}$ downward relative to $\rho_l$-based $h_{\mathrm{op}}$), surface miscut/steps, and X-ray beam heating/radiation damage. |
| **AP-XPS (O 1s core level)** (Bluhm et al. 2002) | Ratio $R = I_{\mathrm{QLL}}/I_{\mathrm{ice}}$ | Homogeneous overlayer: $R = \exp\!\bigl(h_{\mathrm{op}}/(\lambda_{\mathrm{IMFP}}\cos\theta)\bigr) - 1 \implies h_{\mathrm{op}} = \lambda_{\mathrm{eff}}\ln(1+R)$, $\sigma_h = \lambda_{\mathrm{eff}}\sigma_R/(1+R)$ | With $\lambda = 1.0\,\mathrm{nm}, \theta = 0^\circ$: $R = 0.649$ ($0.5\,\mathrm{nm}$), $1.718$ ($1.0\,\mathrm{nm}$), $6.389$ ($2.0\,\mathrm{nm}$), $147.4$ ($5.0\,\mathrm{nm}$). A $10\%$ relative error in $R$ yields $\sigma_h = 0.039, 0.063, 0.086, 0.099\,\mathrm{nm}$. At $\theta = 60^\circ$, $R = 2.20\times 10^4$ at $5\,\mathrm{nm}$ (signal saturates). Assumes sharp ice/QLL chemical shift & negligible electron-beam desorption. |
| **Sum-frequency generation (SFG)** (Sánchez et al. 2017; Nagata et al. 2019; `arXiv:2410.19980`) | Resonant $\chi^{(2)}_{\mathrm{eff}}(\omega)$ OH stretch | $\chi^{(2)} = \int \langle \alpha^{(2)}(z)\rangle_{\mathrm{orient}}\,dz$ (odd under inversion: cancels in centrosymmetric bulk liquid!) | Probes **broken-inversion-symmetry layers** (outermost ~1–2 bilayers at film–vapor plus thin ice–film interface), **saturating** once $h_{\mathrm{op}} \gtrsim 2\text{–}3$ bilayers; non-resonant interference, phase retrieval, and local-field corrections limit absolute thickness precision without MD spectral synthesis. |
| **ATR-IR spectroscopy** (Sadtchenko & Ewing 2002) | Spectral fraction $f_l$ of liquid-like OH band | $h_{\mathrm{op}} \approx -d_p \ln(1 - f_l)$ (or linear $f_l H_{\mathrm{film}}$ for thin films $H_{\mathrm{film}} \ll d_p$) | Measures **interfacial** + **surface** melting simultaneously on a solid substrate (e.g., Ge prism), confounding ice–Ge premelting with ice–vapor premelting unless separated by thickness variation. |
| **Surface thermal fluctuation spectroscopy** (Mitsui & Aoki 2019) | Capillary-wave damping spectrum $\Gamma(q)$ | Lubrication limit ($qh \ll 1$): $\Gamma(q) = \frac{\gamma_{\mathrm{lv}} h_{\mathrm{op}}^3}{3\eta_{\mathrm{eff}}} q^4$ | Measures $h_{\mathrm{op}}/\eta_{\mathrm{eff}}^{1/3}$: a $10\times$ viscosity error ($\eta_{\mathrm{eff}} \neq \eta_{\mathrm{bulk}}$) biases $h_{\mathrm{op}}$ by $10^{1/3} = 2.15\times$. Requires independent viscosity calibration and clean (no-impurity) surface. |
| **AFM force-distance curves** (Döppenschmidt & Butt 2000; Pittenger et al. 2001; Constantin et al. 2018) | Snap-in / jump-to-contact distance $d_{\mathrm{jump}}$ | $h_{\mathrm{AFM}} = h_{\mathrm{op}} + \delta h_{\mathrm{cap}} - \delta h_{\mathrm{indent}}$; Kelvin radius $r_K = \frac{\gamma_{\mathrm{lv}}}{\rho_l k_B T \ln(p_{\mathrm{wv}}/p_v)}$ | **Invasive:** Kelvin meniscus radius grows from $3.32\,\mathrm{nm}$ ($-20\,\mathrm{K}$) $\to 6.41\,\mathrm{nm}$ ($-10\,\mathrm{K}$) $\to 12.60\,\mathrm{nm}$ ($-5\,\mathrm{K}$) $\to \mathbf{62.22\,\mathrm{nm}}$ ($-1\,\mathrm{K}$) $\to \mathbf{620.47\,\mathrm{nm}}$ ($-0.1\,\mathrm{K}$). Tip-induced indentation, thermal gradients, and hydrophilic tip chemistry drove earlier tens-to-hundreds-of-nm artifacts (Constantin et al. 2018). |
| **Heterogeneous droplet bias (any laterally averaging probe)** (Sazaki et al. 2012; Elbaum et al. 1993) | Area-weighted apparent film height $h_{\mathrm{app}}$ | $h_{\mathrm{app}} = (1 - f_d) h_{\mathrm{op}} + f_d h_d$ | For true $h_{\mathrm{op}} = 1.0\,\mathrm{nm}$: $f_d = 10^{-5}, h_d = 10\,\mu\mathrm{m} \Rightarrow h_{\mathrm{app}} = 1.100\,\mathrm{nm}$; $f_d = 10^{-4} \Rightarrow 2.000\,\mathrm{nm}$; **$f_d = 10^{-3} \Rightarrow 10.999\,\mathrm{nm}$**; $f_d = 10^{-2} \Rightarrow 100.990\,\mathrm{nm}$. Only combined thickness + imaging (e.g., Elbaum et al. 1993) isolates uniform films. |

Note also that confocal/optical microscopy of **confined interfaces** (e.g. ice–silica at $10\,\mathrm{MPa}$ in Bore, Persson & Sveinsson 2026, `arXiv:2603.11539v4`, zero-velocity film $5.5\,\mathrm{\AA}$ down to $-89^\circ\mathrm{C}$ and $10\text{–}11\,\mathrm{\AA}$ within $1^\circ\mathrm{C}$ of $T_m$, with TIP4P/Ice + ClayFF thicker than DC-R$^2$SCAN MLIP by median factor $1.6$) measures *interfacial* premelting under external pressure and substrate chemistry, which Baran et al. (2025) prove differs systematically from free ice–vapor premelting except for very hydrophobic walls ($\theta \gtrsim 120^\circ$).

---

## 2. High-Precision Full-Spectrum Lifshitz–Dzyaloshinskii–Pitaevskii (DLP) Calculations

### 2.1 Exact Retarded and Non-Retarded Formulations

The van der Waals interface potential of a liquid film (medium $m$, thickness $h$) separating bulk phases $1$ and $2$ is $g_{1m2}(h) = -A_{1m2}(h)/(12\pi h^2)$, where the exact DLP Hamaker function (non-magnetic media $\mu_i = 1$) at Matsubara frequencies $\omega_n = 2\pi k_B T n / \hbar$ ($\hbar\omega_1 = 0.147901\,\mathrm{eV}$ at $T_t = 273.16\,\mathrm{K}$) is:

$$A_{1m2}(h) = -\frac{3}{2} k_B T \sum_{n=0}^{\infty}{}' \int_{r_n}^{\infty} x \left[\ln\!\bigl(1 - R_{1m2}^M(x,n) e^{-x}\bigr) + \ln\!\bigl(1 - R_{1m2}^E(x,n) e^{-x}\bigr)\right] dx,$$

with $r_n = 2\sqrt{\varepsilon_m(i\omega_n)}\,\omega_n h/c$, $x_i = \sqrt{x^2 + (\varepsilon_i - \varepsilon_m)(2\omega_n h/c)^2}$, $\Delta_{ij}^M = (x_i \varepsilon_j - x_j \varepsilon_i)/(x_i \varepsilon_j + x_j \varepsilon_i)$, $\Delta_{ij}^E = (x_i - x_j)/(x_i + x_j)$, and $R_{1m2}^{M,E} = \Delta_{1m}^{M,E}\Delta_{2m}^{M,E}$. The prime assigns weight $1/2$ to $n=0$.

In the **non-retarded limit** ($h \to 0$) and for the **$n=0$ static term** (exact for all $h$), the integral evaluates analytically to the trilogarithm $\mathrm{Li}_3(y) = \sum_{k=1}^\infty y^k/k^3$:

$$A_{1m2}(0) = \frac{3}{2} k_B T \sum_{n=0}^{\infty}{}' \mathrm{Li}_3\!\bigl(R_{1m2}(i\omega_n)\bigr), \qquad A_{\omega=0} = \frac{3}{4} k_B T\,\mathrm{Li}_3\!\bigl(\Delta_{1m}(0)\Delta_{2m}(0)\bigr).$$

For the pure-Lorentz / CSF models (`Hayashi-CSF`, `Heller-CSF`, `Ice-LM`, `DFT`), $\varepsilon_j(i\xi) - 1 \sim c_j/\xi^2$ at high $\xi$, so $R_{1m2}(i\omega_n) = O(n^{-4})$ and the truncated sum leaves an $O(N^{-3})$ tail. By contrast, in the **Fiedler 2020 × Ice-LM** model, Fiedler's two Debye terms decay only as $1/\xi$ ($\sum c_k \tau_k^{-1} = 3.2045 \times 10^{-3}\,\mathrm{eV}$ vs. Lorentz $\sum c_k \omega_k^2 = 473.36\,\mathrm{eV}^2$, crossing over at $\xi \approx 1.48 \times 10^5\,\mathrm{eV}$, $n \approx 10^6$), so asymptotically $R_{\mathrm{Fiedler}}(i\omega_n) = O(n^{-2})$ rather than $O(n^{-4})$. In all cases, the intervals quoted below for `Hayashi`, `Heller`, and `DFT` are **160-bit Arb partial sums (`python-flint 0.9.0`) with extrapolated high-frequency tail estimates** (from the final modes, **not** proven tail enclosures), while `Fiedler 2020 × Ice-LM` is evaluated as an **IEEE-754 double-precision partial sum** to $N = 10{,}000$ ($11.1607\,\mathrm{zJ}$; a diagnostic check at $N = 100{,}000$ gives $11.1609\,\mathrm{zJ}$).

### 2.2 Non-Retarded Hamaker Numerical Estimates Across Five Dielectric Models

Using the published oscillator parameterizations from `arXiv:2205.04078v2` (Tables II–V: Hayashi-CSF, Heller-CSF, Ice-LM, and PBE/GW-RPA DFT, with $\varepsilon_w(0) = 88.2$, $\varepsilon_i(0) = 91.5$) and `arXiv:1912.08118` Table II (Fiedler et al. 2020 cold water at $273.55\,\mathrm{K}$, strictly causal 2-Debye + 5-IR + 11-UV Lorentz model; correcting its table header unit typo $\gamma_j\,[\mathrm{eV}^{-1}] \to [\mathrm{eV}]$):

| Model ($T$) | $A_{\mathrm{waw}}$ (zJ) | $A_{\mathrm{iai}}$ (zJ) | $A_{\mathrm{iaw}}$ (zJ) | $A_{\mathrm{iwa}}$ (zJ) | $A_{\mathrm{wia}}$ (zJ) | $A_{\mathrm{iwi}}$ (zJ) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Hayashi-CSF ($273.15\,\mathrm{K}$, Arb + extrap.)** | $52.9539$ | $36.1547$ | $43.5789$ | **$9.5866$** | $-7.5933$ | $2.0372$ |
| Hayashi-CSF (`2205.04078` Table I) | $52.77$ | $36.07$ | $43.46$ | $9.54$ | $-7.58$ | $2.02$ |
| **Hayashi-CSF ($273.16\,\mathrm{K}$, Arb + extrap.)** | $52.9540$ | $36.1549$ | $43.5790$ | **$9.5866$** | $-7.5933$ | $2.0372$ |
| **Heller-CSF ($273.16\,\mathrm{K}$, Arb + extrap.)** | $50.1827$ | — | — | **$7.8726$** | $-6.5732$ | $1.3483$ |
| **Hayashi-KK × Ice-KK ($273.16\,\mathrm{K}$, float)** | — | — | — | **$9.5602$** | — | — |
| **DFT PBE/GW-RPA ($273.15\,\mathrm{K}$, Arb + extrap.)** | $34.9029$ | $30.4808$ | $32.6030$ | **$2.3156$** | $-2.1331$ | $0.1880$ |
| DFT (`2205.04078` Table I) | $34.93$ | $30.54$ | $32.66$ | $2.30$ | $-2.12$ | $0.19$ |
| **Fiedler 2020 × Ice-LM ($273.16\,\mathrm{K}$, float, $N=10^4$)** | $55.4367$ | — | — | **$11.1607$** | $-8.5919$ | $2.6299$ |

*(Note: Arb extrapolated tail estimates are $\le 4\times 10^{-4}\,\mathrm{zJ}$ for Hayashi/Heller/DFT at $N = 10{,}000$ in the off-repo script and $\le 2\times 10^{-2}\,\mathrm{zJ}$ at $N = 2{,}500$ in `verify.py`; these are heuristic extrapolations, not proven tail bounds. For `Fiedler 2020 × Ice-LM`, $N=10{,}000$ gives $11.1607\,\mathrm{zJ}$ vs. $11.1609\,\mathrm{zJ}$ at $N=100{,}000$.)*

**Key findings (credit vs. new contributions):**
- **Prior result reproduced (`arXiv:2205.04078v2`):** The positive sign $A_{\mathrm{iwa}}(0) > 0$ opposing complete surface melting (Hayashi-CSF $9.54\,\mathrm{zJ}$, DFT $2.30\,\mathrm{zJ}$ in `2205.04078v2` Table I) was already established by Luengo-Márquez, Izquierdo-Ruiz & MacDowell (2022). Our numerical summations reproduce these values within the static $n=0$ correction (`9.5866` vs. `9.54 zJ`, `2.3156` vs. `2.30 zJ`).
- **New additions here:** High-precision 160-bit Arb partial-sum estimates across Hayashi, Heller, and DFT plus the IEEE-754 float sum for Fiedler et al. (2020) × Ice-LM ($11.1607\,\mathrm{zJ}$, spanning $2.3156\text{–}11.1607\,\mathrm{zJ}$, a $4.82\times$ spread that remains the leading theoretical dispersion uncertainty in $g(h_e)$ and $\theta_e$), the exact $n=0$ $\mathrm{Li}_3$ correction, the spline-based Kramers–Kronig causality audit (Sec. 2.3), and the ordinary-quadrature retarded zero crossings $h^*$ (all recomputed in `verify.py`).
- **Exact $n=0$ $\mathrm{Li}_3$ vs. linear approximation:** For `w/a/w` at $273.16\,\mathrm{K}$, $A_{\omega=0}^{\mathrm{Li}_3} = 3.2024\,\mathrm{zJ}$ vs. linear $2.7031\,\mathrm{zJ}$ (**$18.5\%$ error** in Eq. (5) & (7) of `2205.04078v2`, shifting total `w/a/w` from $52.1436$ to $52.9540\,\mathrm{zJ}$). For `i/w/a`, $A_{\omega=0}^{\mathrm{Li}_3} = -0.050665\,\mathrm{zJ}$ vs. linear $-0.050778\,\mathrm{zJ}$ ($0.22\%$).
- **Empirical point-charge LJ comparison:** Using the sharp-kink formula $A_{1m2}^e = 4\pi^2 \varepsilon \sigma^6 (\rho_1 - \rho_m)(\rho_2 - \rho_m)$ at triple-point densities yields $A_{\mathrm{iwa}}^e = 3.8845$ (TIP4P), $3.9873$ (SPC/E), $4.6885$ (TIP4P/2005), $5.4180$ (TIP4P/Ice), and $5.7202\,\mathrm{zJ}$ (TIP4P-D) — reproducing `2205.04078v2` Table II ($3.83, 3.92, 4.62, 5.33, 5.65\,\mathrm{zJ}$) and demonstrating that **TIP4P/Ice underestimates full DLP dispersion ($9.5866\,\mathrm{zJ}$) by $43.5\%$** (electronic-only DLP: $9.6522\,\mathrm{zJ}$).

### 2.3 Retarded Hamaker Function $A_{\mathrm{iwa}}(h)$ and Sign-Reversal Estimates $h^*$

Using ordinary adaptive quadrature (`scipy.integrate.quad`, change of variable $x = r_n + t$, $t \in [0, 38]$, with the `n=1, 760 nm` mode cross-checked against 40-dps `mpmath` to relative error $3.754 \times 10^{-16}$ in `verify.py`):

- **Checkpoints for Hayashi-CSF `i/w/a` ($273.16\,\mathrm{K}$):** $9.5572$ ($0.1\,\mathrm{nm}$), $8.8822$ ($1\,\mathrm{nm}$), $4.2079$ ($10\,\mathrm{nm}$), $0.5011$ ($100\,\mathrm{nm}$), $+0.00511$ ($700\,\mathrm{nm}$), $-0.00188$ ($760\,\mathrm{nm}$), $-0.02110$ ($1000\,\mathrm{nm}$), $-0.050665\,\mathrm{zJ}$ ($10\,\mu\mathrm{m}$ static limit).
- **Numerical sign-reversal estimates $h^*$ ($A_{\mathrm{iwa}}(h^*) = 0$, all recomputed by `brentq` in `verify.py`):**
  - Hayashi-CSF: **$742.86\,\mathrm{nm}$** (note: `2205.04078v2` L845 writes $h > 10\,\mu\mathrm{m}$ after mentioning $1\,\mu\mathrm{m}$, whereas `2509.13221v2` Fig. 5 caption states $\approx 760\,\mathrm{nm}$!)
  - Hayashi-KK × Ice-KK (spline KK): **$773.32\,\mathrm{nm}$**
  - Heller-CSF: **$806.13\,\mathrm{nm}$**
  - Fiedler 2020 × Ice-LM: **$906.02\,\mathrm{nm}$**
  - DFT (PBE/GW-RPA): **$163.58\,\mathrm{nm}$**
  - Hayashi-CSF `w/i/a` (mirror surface freezing reversal): **$703.22\,\mathrm{nm}$**

**Kramers–Kronig (KK) causality audit of the CSF ansatz (`2205.04078v2` Eqs. (12)–(16)):** Recomputed from scratch in `verify.py` via log-frequency quadrature and a 60-node `CubicSpline`. Integrating the real-axis CSF $\varepsilon_2(\omega)$ through $\varepsilon_{\mathrm{KK}}(i\xi) = 1 + \frac{2}{\pi}\int_0^\infty \frac{\omega\varepsilon_2(\omega)}{\omega^2+\xi^2}\,d\omega$ shows maximum relative violation of **$1.911\%$ (water)** at Matsubara mode $n = 52$ ($7.69\,\mathrm{eV}$; continuous peak $1.913\%$ at $7.70\,\mathrm{eV}$) and **$1.772\%$ (ice)** at $8.10\,\mathrm{eV}$ ($1.722\%$ on the 15-mode Matsubara audit grid) — within the paper's "at most 3%" bound. Crucially, $\min_{1 \le n \le 300}[\varepsilon_w^{\mathrm{KK}}(i\omega_n) - \varepsilon_i^{\mathrm{KK}}(i\omega_n)] = +0.04004 > 0$, confirming the positive Hamaker constant ($A_{\mathrm{iwa}}^{\mathrm{KK}}(0) = 9.5602\,\mathrm{zJ}$, $-0.275\%$ shift) is **not** a causality artifact. Refractive indices at $\lambda = 1000\,\mathrm{nm}$ ($1.24\,\mathrm{eV}$) agree closely: $n_w = 1.3453$ (CSF) vs. $1.3447$ (KK); $n_i = 1.2875$ (CSF) vs. $1.2825$ (KK).

### 2.4 UV-Perturbation Sign-Reversal Threshold (Diagnosis of Elbaum & Schick 1991)

- **Symmetric opposite UV error** ($\varepsilon_w \to (1-\delta)\varepsilon_w$, $\varepsilon_i \to (1+\delta)\varepsilon_i$ for $\hbar\xi \ge 7\,\mathrm{eV}$): $A_{\mathrm{iwa}}(0)$ flips negative at just **$\delta = 4.946\%$**.
- Scaling water's total polarizability excess $(\varepsilon_w - 1)$ down across all $n \ge 1$: flips negative at scale **$0.7768$** ($-22.32\%$).
- Scaling water's UV excess ($\hbar\xi \ge 7\,\mathrm{eV}$) alone reveals a **non-monotonic double zero crossing** at scales **$0.5695$** and **$0.1499$** ($A_{\mathrm{iwa}}(0.7) = +2.0582\,\mathrm{zJ}$, $A_{\mathrm{iwa}}(0.3) = -1.3223\,\mathrm{zJ}$, $A_{\mathrm{iwa}}(0.0) = +3.1138\,\mathrm{zJ}$), because as $\varepsilon_w \to 1$ the air–water reflection factor $(1 - \varepsilon_w)/(1 + \varepsilon_w)$ vanishes, restoring dominance to the positive $n < 48$ modes.
- Scaling ice's UV excess up flips $A_{\mathrm{iwa}}(0)$ negative at scale **$1.5017$** ($+50.17\%$).

### 2.5 Exact Uniaxial Birefringence Bound on Basal vs. Primary Prism Dispersion

Hexagonal ice Ih is weakly uniaxial positive ($n_o = 1.3090$, $n_e = 1.3104$, $\alpha = (n_e^2 - n_o^2)/(n_o^2 - 1) = 0.005140$). Holding the orientational mean $(\varepsilon_\parallel + 2\varepsilon_\perp)/3$ fixed to isolate pure anisotropy in the non-retarded Lifshitz kernel:

- **Basal $\{0001\}$ ($\hat{c} \perp$ interface):** $\varepsilon_{\mathrm{eff}}^{\mathrm{basal}} = \sqrt{\varepsilon_\parallel \varepsilon_\perp}$.
- **Primary prism $\{10\bar{1}0\}$ ($\hat{c} \parallel$ interface):** azimuthally averaged over $\varepsilon_{\mathrm{eff}}^{\mathrm{prism}}(\varphi) = \sqrt{\varepsilon_\perp(\varepsilon_\parallel\cos^2\varphi + \varepsilon_\perp\sin^2\varphi)}$.

Because $\sqrt{1+\delta} - \langle\sqrt{1+\delta\cos^2\varphi}\rangle_\varphi = \frac{1}{4}\delta + O(\delta^2) > 0$, the basal face has a slightly higher effective permittivity, reducing $\varepsilon_w - \varepsilon_i^{\mathrm{eff}}$ and yielding:

- Isotropic static $\varepsilon_\parallel(0) = \varepsilon_\perp(0) = 91.5$: $A_{\mathrm{iwa}}^{\mathrm{basal}} = 9.5571\,\mathrm{zJ} < A_{\mathrm{iwa}}^{\mathrm{prism}} = 9.6009\,\mathrm{zJ}$ (**$+0.458\%$**).
- Anisotropic static ($\varepsilon_\parallel(0) = 105, \varepsilon_\perp(0) = 91.5$): $A_{\mathrm{iwa}}^{\mathrm{basal}} = 9.4629\,\mathrm{zJ} < A_{\mathrm{iwa}}^{\mathrm{prism}} = 9.5530\,\mathrm{zJ}$ (**$+0.946\%$**).
- On the minimal model ($B = 0.07\,\mathrm{J\,m^{-2}}, \kappa = 6.2\,\mathrm{nm^{-1}}$), this shifts equilibrium thickness by only **$\Delta h_{\mathrm{bp}}^{\mathrm{biref}} = +0.00127\,\mathrm{nm}$** ($1.3\,\mathrm{pm}$). **Conclusion:** electrodynamic anisotropy is $\sim 50\text{–}100\times$ too small to account for any experimentally observable facet difference.

---

## 3. Thermodynamics, Equilibrium Curves $h_e(T)$, Crossover, and Facet Resolvability

### 3.1 Murphy–Koop (2005) Drive vs. Linearized Clausius–Clapeyron

Along the sublimation line, exact thermodynamic driving pressure is $\Delta p(T) = \rho_l k_B T \ln\bigl(p_{\mathrm{ice}}(T)/p_{\mathrm{liq}}(T)\bigr) \le 0$. Murphy & Koop (2005) yields $T_{\mathrm{eq}} = 273.159996\,\mathrm{K}$ ($p_t = 611.657\,\mathrm{Pa}$). Compared against linearized Clausius–Clapeyron $\Delta p_{\mathrm{CC}} = \rho_l \Delta h_{\mathrm{fus}}(T - T_t)/T_t$, the relative error grows from **$0.156\%$** at $-0.1\,\mathrm{K}$ and **$0.437\%$** at $-1\,\mathrm{K}$ to **$3.43\%$** at $-10\,\mathrm{K}$, **$8.46\%$** at $-23.2\,\mathrm{K}$, **$16.1\%$** at $-38.2\,\mathrm{K}$, and **$55.8\%$** at $-73.2\,\mathrm{K}$.

### 3.2 Minimal Model (Non-Retarded vs. Exact Retarded) and Spinodal Window

For $g(h) = B e^{-\kappa h} - A(h)/(12\pi h^2)$ with $B = 0.07\,\mathrm{J\,m^{-2}}, \kappa = 6.2\,\mathrm{nm^{-1}}, \gamma_{\mathrm{lv}} = 75.64\,\mathrm{mJ\,m^{-2}}$:

| Case | $A_{\mathrm{iwa}}(0)$ (zJ) | $h_e(T_t)$ (nm) | $g(h_e)$ ($\mathrm{mJ\,m^{-2}}$) | $\theta_e$ (deg) | $h_{\mathrm{sp}}$ (nm) | $\Pi(h_{\mathrm{sp}})$ (bar) | $p_{\mathrm{sp}}/p_{\mathrm{wv}}$ | $\delta T_{\mathrm{sp}}$ (mK) | $\xi_{\mathrm{heal}}$ (nm) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Published (`2205.04078v2`) | $9.54$ | $1.1620$ | $-0.1354$ | $3.429$ | $1.4431$ | $-1.1194$ | $1.000888$ | $91.68$ | $8.05$ |
| Hayashi-CSF (non-retarded) | $9.5866$ | **$1.1607$** | $-0.1363$ | **$3.440$** | $1.4417$ | $-1.1277$ | **$1.000895$** | **$92.36$** | $8.02$ |
| **Hayashi-CSF (exact retarded)** | $A(h)$ | **$1.1709$** | **$-0.1198$** | **$3.225$** | — | — | — | — | — |
| Heller-CSF (non-retarded) | $7.8726$ | $1.2143$ | $-0.1040$ | $3.005$ | $1.4983$ | $-0.8407$ | $1.000667$ | $68.86$ | $9.32$ |
| DFT PBE/GW-RPA | $2.3156$ | $1.5205$ | $-0.0209$ | $1.348$ | $1.8218$ | $-0.1492$ | **$1.000118$** | **$12.22$** | $22.63$ |

**Attribution to `arXiv:2205.04078v2` vs. new additions:** The non-retarded Hayashi minimal-model row reproduces values already reported in Luengo-Márquez, Izquierdo-Ruiz & MacDowell (2022, `arXiv:2205.04078v2`, using $A_{\mathrm{iwa}}(0) = 9.54\,\mathrm{zJ}$ and $\gamma_{\mathrm{wv}} = 75.7\,\mathrm{mJ\,m^{-2}}$): $h_e \approx 1.16\,\mathrm{nm}$, $g(h_e) = -0.135\,\mathrm{mJ\,m^{-2}}$, $\theta_e = 3.4^\circ$, $h_{\mathrm{sp}} = 1.44\,\mathrm{nm}$, $\Pi(h_{\mathrm{sp}}) = -1.12\,\mathrm{bar}$, and $p_{\mathrm{sp}}/p_{\mathrm{wv}} \approx 1.0009$ (our `9.5866 zJ` and `75.64 mJ/m^2` inputs yield $1.1607\,\mathrm{nm}$, $-0.1363\,\mathrm{mJ\,m^{-2}}$, $3.440^\circ$, and $1.000895$; the `Published` row recomputes the `9.54 zJ` case with `75.64 mJ/m^2`). **What our work adds** in this section (all recomputed from scratch in `verify.py`) is (i) the numerical retarded equilibrium shift from a 45-point log-spaced spline of ordinary-quadrature $A_{\mathrm{iwa}}(h)$ — retardation at $h_e = 1.1709\,\mathrm{nm}$ already reduces $|g(h_e)|$ by **$12.1\%$** ($-0.1363 \to -0.1198\,\mathrm{mJ\,m^{-2}}$) and lowers $\theta_e$ from $3.440^\circ$ to $3.225^\circ$, and the retarded sign reversal of $A_{\mathrm{iwa}}(h)$ creates a tiny free-energy barrier maximum at $h_{\mathrm{barrier}} = 1096.6\,\mathrm{nm}$ of height $g_{\mathrm{barrier}} = 0.579\,\mathrm{pJ\,m^{-2}}$ — (ii) the comparative Heller-CSF and DFT minimal-model spinodal windows (shrinking $p_{\mathrm{sp}}/p_{\mathrm{wv}}$ from $1.000895$ down to $1.000118$, $\delta T_{\mathrm{sp}} = 12.22\,\mathrm{mK}$ under DFT), and (iii) the healing lengths $\xi_{\mathrm{heal}}$ and explicit $\delta T_{\mathrm{sp}}$ conversion across $0.012\%\text{–}0.090\%\,\mathrm{RH}$ ($0.07\text{–}0.55\,\mathrm{Pa}$).

### 3.3 Coupling `TIP4P/Ice` Basal & Primary Prism Data (`arXiv:2003.02945`) to DLP Tails

1. **Raw simulation facet difference ($N = 5120$, 13 matched $T \in [210, 271]\,\mathrm{K}$, Tables V–VI of `2003.02945`):**
   - Mean $h_{\mathrm{basal}} - h_{\mathrm{prism}} = \mathbf{+0.0585\,\mathrm{nm}}$ (range $[-0.027, +0.119]\,\mathrm{nm}$, crossing negative at $210$ and $271\,\mathrm{K}$).
   - Finite-size RMS difference ($N = 5120$ vs. $1280$): **$0.0472\,\mathrm{nm}$** (basal) and **$0.0545\,\mathrm{nm}$** (prism) — **comparable to the mean facet difference itself**.
2. **Table S1 renormalized potentials coupled to DLP $A_{\mathrm{iwa}}(0)$** (correcting the $A_1 \leftrightarrow A_2$ label swap documented in Section 5):

| Facet / fit (`2003.02945` Table S1) | $A_{\mathrm{iwa}} = 9.5866\,\mathrm{zJ}$ (Hayashi) | $A_{\mathrm{iwa}} = 5.4180\,\mathrm{zJ}$ (TIP4P/Ice) | $A_{\mathrm{iwa}} = 2.3156\,\mathrm{zJ}$ (DFT) |
| :--- | :--- | :--- | :--- |
| Basal (`R`, oscillatory) | **Two nearly degenerate minima:** $1.3932\,\mathrm{nm}$ ($-0.1122\,\mathrm{mJ\,m^{-2}}, 3.121^\circ$) & $1.1851\,\mathrm{nm}$ ($-0.1119\,\mathrm{mJ\,m^{-2}}, 3.117^\circ$) | $1.4238\,\mathrm{nm}$ ($-0.0564, 2.213^\circ$) & $1.6277\,\mathrm{nm}$ ($-0.0491, 2.065^\circ$) | $1.6805\,\mathrm{nm}$ ($-0.0191, 1.289^\circ$) + 2 shallow minima |
| Basal (monotonic only) | $1.3032\,\mathrm{nm}$ ($-0.1121\,\mathrm{mJ\,m^{-2}}, 3.119^\circ$) | $1.4488\,\mathrm{nm}$ ($-0.0530, 2.145^\circ$) | $1.6529\,\mathrm{nm}$ ($-0.0180, 1.251^\circ$) |
| Primary prism (`R`, oscillatory) | **$1.1579\,\mathrm{nm}$** ($-0.1367\,\mathrm{mJ\,m^{-2}}, 3.445^\circ$) | $1.3121\,\mathrm{nm}$ ($-0.0631, 2.341^\circ$) | $1.5195\,\mathrm{nm}$ ($-0.0210, 1.349^\circ$) |
| Primary prism (monotonic only) | $1.1594\,\mathrm{nm}$ ($-0.1366\,\mathrm{mJ\,m^{-2}}, 3.444^\circ$) | $1.3106\,\mathrm{nm}$ ($-0.0631, 2.340^\circ$) | $1.5189\,\mathrm{nm}$ ($-0.0210, 1.349^\circ$) |

Notice that under Hayashi DLP, the two basal minima differ by only $\Delta g = 0.246\,\mu\mathrm{J\,m^{-2}}$, placing the predicted equilibrium facet difference in $\Delta h_{\mathrm{bp}}(T_t) \in [+0.027, +0.235]\,\mathrm{nm}$ (monotonic-only: $+0.144\,\mathrm{nm}$), bounded cleanly below $\sim 0.25\,\mathrm{nm}$ and consistent with contact angles $3.12^\circ\text{–}3.45^\circ$ (vs. vapor-condensed experimental reports $0.6^\circ\text{–}2.3^\circ$).

### 3.4 Asymptotic Crossover: Why Logarithmic + vdW Mimics a $(-\Delta T)^{-1/3}$ Power Law

Solving $\Pi(h) = |\Delta p(T)|$ on the physical branch ($h > h_{\mathrm{peak}} = 0.2155\,\mathrm{nm}$, where $\Pi_{\max} = 632.67\,\mathrm{bar}$ for the minimal model) yields the apparent power-law exponent $\beta_{\mathrm{eff}}(T) := -d\ln h / d\ln|\Delta T|$:

| $|\Delta T|$ (K) | $h_{\mathrm{min}}(T)$ (nm) | $h_{\mathrm{sr\text{-}only}}(T)$ (nm) | $\beta_{\mathrm{eff}}$ | vdW / $|\Delta p|$ | $\partial h / \partial(1\%\,\mathrm{RH})$ (nm) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| $50.0$ | $0.3004$ | $0.3530$ | $0.4294$ | $0.386$ | $0.0045$ |
| $20.0$ | $0.4371$ | $0.4753$ | **$0.3515$** | $0.267$ | $0.0085$ |
| $10.0$ | $0.5429$ | $0.5814$ | **$0.2789$** | $0.269$ | $0.0161$ |
| $1.0$ | $0.8683$ | $0.9480$ | $0.1443$ | $0.639$ | $0.1299$ |
| $0.1$ | $1.0850$ | $1.3190$ | $0.0529$ | $3.267$ | $0.5933$ |
| $0.01$ | $1.1507$ | $1.6904$ | $0.0083$ | $27.38$ | $0.9887$ |
| $0.001$ | $1.1596$ | $2.0624$ | $0.0009$ | $268.6$ | $1.0630$ |
| $0.0001$ | $1.1606$ | $2.4401$ | $0.00009$ | $2786$ | $1.0711$ |

Over the classic experimental window $-20\,\mathrm{K} \le \Delta T \le -5\,\mathrm{K}$, $\beta_{\mathrm{eff}}$ sits directly near $1/3$ ($0.227\text{–}0.351$) even though the film **saturates strictly at $h_e(T_t) = 1.1607\,\mathrm{nm}$**! Simultaneously, vapor-pressure sensitivity diverges from $0.0085\,\mathrm{nm}/(1\%\,\mathrm{RH})$ at $-20\,\mathrm{K}$ to **$1.07\,\mathrm{nm}/(1\%\,\mathrm{RH})$** near $T_t$.

### 3.5 Impurity, Electrostatic, Kinetic, and Experimental Resolvability Bounds

- **Wettlaufer (1999) colligative impurity bound:** $h_{\mathrm{imp}} = R T_t^2 \Gamma_s / (\rho_{l,\mathrm{mol}}\Delta h_{\mathrm{fus}}|\Delta T|)$. Surface salt density $\Gamma_s = 0.01\,\mu\mathrm{mol\,m^{-2}}$ ($0.006\,\mathrm{ions\,nm^{-2}}$) produces $1.86\,\mathrm{nm}$ at $-0.01\,\mathrm{K}$; $\Gamma_s = 0.1\,\mu\mathrm{mol\,m^{-2}}$ ($0.06\,\mathrm{ions\,nm^{-2}}$) inflates $h$ to **$18.60\,\mathrm{nm}$** at $-0.01\,\mathrm{K}$; $\Gamma_s = 1.0\,\mu\mathrm{mol\,m^{-2}}$ yields $186.0\,\mathrm{nm}$.
- **Electrostatic double-layer bound (exact nonlinear 1:1 Poisson–Boltzmann; retraction of initial linearized estimate):**
  - *Failure of linearized Debye–Hückel (DH):* At pure-water self-dissociation ($T_t = 273.16\,\mathrm{K}$, $K_w = 1.14 \times 10^{-15}\,\mathrm{M}^2$, $\mathrm{pH} = 7.47$, bulk ion density $n_0 = c N_A = 2.033 \times 10^{19}\,\mathrm{m^{-3}}$ per species, $\varepsilon_r = 88.2$, $\lambda_D = \kappa_D^{-1} = 1679.7\,\mathrm{nm}$, $k_B T_t / e = 23.54\,\mathrm{mV}$, characteristic charge $\sigma_0 = \varepsilon_0 \varepsilon_r \kappa_D k_B T_t / e = 0.01094\,\mathrm{mC\,m^{-2}}$), the initial draft's linearized DH formula $\Pi_{\mathrm{DH}} = \sigma_s^2 / [2\varepsilon_0\varepsilon_r \sinh^2(\kappa_D h / 2)]$ gave $\sigma_s = 5.932\,\mu\mathrm{C\,m^{-2}}$ at $h = 2\,\mathrm{nm}$ and $2.653\,\mu\mathrm{C\,m^{-2}}$ at $10\,\mathrm{nm}$. Those charges imply dimensionless surface potentials $y_s = e\psi_s / (k_B T_t) = (\sigma_s/\sigma_0)\coth(\kappa_D h/2) = \mathbf{910.51}$ ($21.4\,\mathrm{V}$) at $2\,\mathrm{nm}$ and $\mathbf{81.44}$ ($1.92\,\mathrm{V}$) at $10\,\mathrm{nm}$, catastrophically violating $|y| \ll 1$. The previously quoted `< 0.003 mC/m^2` bound and unqualified claim that charge regulation dominates above $2\,\mathrm{nm}$ are therefore **retracted**.
  - *Exact nonlinear 1:1 Poisson–Boltzmann solution:* Solving $y''(z) = \kappa_D^2 \sinh y(z)$ for fixed surface charge $|\sigma_s|$ with midplane symmetry $y'(0) = 0, y(0) = y_m > 0$ gives the exact osmotic disjoining pressure $\Pi_{\mathrm{PB}} = 2 n_0 k_B T_t (\cosh y_m - 1)$, so any target pressure $\Pi_{\mathrm{PB}}$ fixes $y_m = \operatorname{arccosh}\bigl(1 + \Pi_{\mathrm{PB}}/(2 n_0 k_B T_t)\bigr)$. Letting $k = e^{-y_m}$ and $u = \frac{1}{4}\kappa_D h_{\mathrm{eff}} e^{y_m/2}$, the exact first integral integrates via Jacobi elliptic functions (`mpmath`, cross-checked to $< 10^{-8}$ relative error by independent `DOP853` ODE shooting in `verify.py`):

$$t_s = \frac{\operatorname{cn}(u \mid k^2)}{\operatorname{dn}(u \mid k^2)}, \qquad y_s = y_m - 2\ln t_s, \qquad |\sigma_s| = \sigma_0 \sqrt{2(\cosh y_s - \cosh y_m)},$$

  with $h_{\mathrm{eff}} = h$ for **symmetric** walls ($\sigma_1 = \sigma_2 = \sigma_s$) and $h_{\mathrm{eff}} = 2h$ for an **asymmetric** film with a charged ice–film wall and an uncharged film–vapor wall ($y' = 0$ at the vapor interface). Evaluating against non-retarded $|\Pi_{\mathrm{vdW}}(h)| = A_{\mathrm{iwa}}/(6\pi h^3)$ with $A_{\mathrm{iwa}} = 9.5866\,\mathrm{zJ}$ yields:

| $h$ (nm) | $|\Pi_{\mathrm{vdW}}|$ (bar) | $|\sigma_s|$ sym, $1\times$ ($\mathrm{mC\,m^{-2}}$) | $y_s$ sym ($\psi_s$, mV) | $|\sigma_s|$ sym, $0.1\times$ ($\mathrm{mC\,m^{-2}}$) | $|\sigma_s|$ asym, $1\times$ ($\mathrm{mC\,m^{-2}}$) | $|\sigma_s|$ asym, $0.1\times$ ($\mathrm{mC\,m^{-2}}$) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $1.1607$ | $3.2524$ | $8.3751$ | $15.390$ ($362.3$) | $0.8053$ | $19.4335$ | $1.6314$ |
| $2.0$ | $0.6357$ | **$2.7689$** | $13.702$ ($322.5$) | $0.2707$ | **$6.0011$** | $0.5455$ |
| $5.0$ | $0.04069$ | $0.4364$ | $10.909$ ($256.8$) | $0.04327$ | $0.8998$ | $0.08680$ |
| $10.0$ | $0.005086$ | **$0.1086$** | $8.815$ ($207.5$) | $0.01084$ | **$0.2205$** | $0.02171$ |
| $20.0$ | $0.0006357$ | $0.02714$ | $6.730$ ($158.4$) | $0.002766$ | $0.05468$ | $0.005536$ |
| $50.0$ | $4.069\times 10^{-5}$ | $0.004486$ | $4.011$ ($94.4$) | $0.000572$ | $0.008999$ | $0.001145$ |

  - *Key physical checks and revised conclusion:* Because $\Pi_{\mathrm{vdW}}/(2 n_0 k_B T_t) \gg 1$ in pure water, counter-ions dominate co-ions (the counter-ion-only solution agrees with full 1:1 PB to $2.5 \times 10^{-6}$ at $2\,\mathrm{nm}$ and $3.0 \times 10^{-4}$ at $10\,\mathrm{nm}$; the Gouy–Chapman ceiling $C_{\mathrm{DL}}/h^2$ is $5.338\,\mathrm{bar}$ at $2\,\mathrm{nm}$ and $0.2135\,\mathrm{bar}$ at $10\,\mathrm{nm}$), and the thin-gap ideal-counter-ion law $\Pi_{\mathrm{CI}} \approx 2|\sigma_s| k_B T_t / (e h)$ locates the secondary barrier maximum at $h_{\mathrm{bar}} \approx \sqrt{A e / (12\pi |\sigma_s| k_B T_t)}$ (symmetric: $10.39$ vs. exact $10.42\,\mathrm{nm}$ at $0.1\,\mathrm{mC\,m^{-2}}$; $1.975$ vs. $1.966\,\mathrm{nm}$ at $2.769\,\mathrm{mC\,m^{-2}}$). With exact **retarded** Hayashi-CSF $A_{\mathrm{iwa}}(h)$, symmetric balance decreases slightly to $2.3143\,\mathrm{mC\,m^{-2}}$ at $2\,\mathrm{nm}$ ($A_{\mathrm{ret}} = 8.0452\,\mathrm{zJ}$) and $0.04755\,\mathrm{mC\,m^{-2}}$ at $10\,\mathrm{nm}$ ($A_{\mathrm{ret}} = 4.2079\,\mathrm{zJ}$). On the minimal model at $T_t$, the old $0.003\,\mathrm{mC\,m^{-2}}$ shifts $h_e = 1.1607\,\mathrm{nm}$ by only $+0.10\,\mathrm{pm}$ (and $0.10\,\mathrm{mC\,m^{-2}}$ by only $+3.5\,\mathrm{pm}$); complete **unbinding** of the primary minimum ($\Pi_{\mathrm{min}}(h) + \Pi_{\mathrm{PB}}(h) > 0$ for all $h$) requires **$|\sigma_s| = 3.6341\,\mathrm{mC\,m^{-2}}$** ($0.0227\,e\,\mathrm{nm^{-2}}$, symmetric) or **$7.8801\,\mathrm{mC\,m^{-2}}$** ($0.0492\,e\,\mathrm{nm^{-2}}$, neutral vapor). Thus, **microcoulomb-scale stray charges do not compete with dispersion forces at $1\text{–}10\,\mathrm{nm}$**: electrostatic repulsion becomes comparable to $|\Pi_{\mathrm{vdW}}|$ only at $\sim 2.8\,\mathrm{mC\,m^{-2}}$ (symmetric; $\sim 6.0\,\mathrm{mC\,m^{-2}}$ neutral vapor) at $2\,\mathrm{nm}$ ($467\times$ above the retracted linear estimate) and $\sim 0.11\,\mathrm{mC\,m^{-2}}$ ($\sim 0.22\,\mathrm{mC\,m^{-2}}$) at $10\,\mathrm{nm}$ ($40.9\times$ above the linear estimate). Whether real ice–film/vapor interfaces reach those charge densities depends on the open proton-defect / salt charge-regulation boundary condition (Baran & MacDowell 2026; MacDowell 2026).
- **Kinetic condensation boundary (`2509.13221v2` Eqs. (17)–(19)):** With $r = (\rho_s k_{\mathrm{sl}})/(\rho_l k_{\mathrm{lv}})$, $\ln(p_{\mathrm{kc}}/p_{\mathrm{liq}}) = r \ln(p_{\mathrm{liq}}/p_{\mathrm{ice}})$, giving $p_{\mathrm{kc}} - p_{\mathrm{liq}} = 0.55\,\mathrm{Pa}$ ($r=0.1$), $5.53\,\mathrm{Pa}$ ($r=1.0$), and $28.2\,\mathrm{Pa}$ ($r=5.0$) at $-1^\circ\mathrm{C}$.
- **Facet-resolvability power budget ($\sigma_{\mathrm{diff}} = \sqrt{2}\sigma_{\mathrm{single}}$):** To resolve $\Delta h_{\mathrm{bp}} = 0.10\,\mathrm{nm}$ requires $\sigma_{\mathrm{single}} \le 0.0236\,\mathrm{nm}$ ($3\sigma$) or **$0.0141\,\mathrm{nm}$ ($5\sigma$)**; for $\Delta h_{\mathrm{bp}} = 0.20\,\mathrm{nm}$, $\le 0.0471\,\mathrm{nm}$ ($3\sigma$) or $0.0283\,\mathrm{nm}$ ($5\sigma$); for $\Delta h_{\mathrm{bp}} = 0.50\,\mathrm{nm}$, $\le 0.1179\,\mathrm{nm}$ ($3\sigma$) or $0.0707\,\mathrm{nm}$ ($5\sigma$).

---

## 4. Exact Algebraic & Analytic Check Summary

All algebraic identities were independently verified in SymPy and numerically in `verify.py`:
- **Lipowsky toy model (`2509.13221v2` Eq. (4)):** Exact ODE solution of $f(\phi) = (1-\phi^2)^2(t+\phi^2) = \frac{1}{2}C(\phi')^2$ holds with $\kappa^2 = 2(t+1)/C$, and $1 - \tanh^2(\kappa h/2) = 3t/(4t+1)$ gives exact closed-form $h(t) = -\kappa^{-1}\ln t + \kappa^{-1}\ln(4/3) + O(t)$.
- **Coupled SG+CW fluctuation matrix (`2509.13221v2` Eq. (12)):** Exact $2\times 2$ Gaussian inverse of $M = \begin{pmatrix} w + g'' + \tilde{\gamma}_{\mathrm{sl}} q^2 & -g'' \\ -g'' & g'' + \gamma_{\mathrm{lv}} q^2 \end{pmatrix}$ matches Eq. (12) identically (fixing `z_sl -> z_lv` in Eq. (11)).
- **Baran et al. (2025) Table I audit:** Recomputing $h_e$ from published $(C, \kappa, A)$ reproduces all six entries within $0.01\text{–}0.80\,\mathrm{\AA}$ (`0_basal`: $12.27$ vs. $12$; `0_pI`: $9.69$ vs. $9.7$; `f=1`: $31.51$ vs. $31$; `f=2`: $44.43$ vs. $44$; `f=3`: $45.50$ vs. $45$; `f=4`: $100.80$ vs. $100\,\mathrm{\AA}$).

---

## 5. Verbatim Primary-Source Errata Audit

All entries verified directly against downloaded primary arXiv `.tex` sources (deleted from repository before publication):

| Source (line) | Verbatim printed form | Exact discrepancy / correction |
| :--- | :--- | :--- |
| `2205.04078v2` L845 | `beyond the micrometer (h > 10 \mu m)` | Retarded zero crossing of Hayashi-CSF is $h^* = 742.86\,\mathrm{nm}$ (Hayashi-KK: $773.32\,\mathrm{nm}$), not $>10\,\mu\mathrm{m}$. |
| `2205.04078v2` L1112 | `that A^e_{wia} > 0` | Sign/label swap: $A^e_{\mathrm{iwa}} > 0$ and $A^e_{\mathrm{wia}} < 0$. |
| `2205.04078v2` L1479 | `-\gamma_{iv}=\gamma_{iw}+\gamma_{wv}+g(h_e)` | Sign typo: should be $+\gamma_{iv} = \gamma_{iw} + \gamma_{wv} + g(h_e)$. |
| `2205.04078v2` Eq. (5), (7) | Linear $R_0$ and omitted prime on $\sum$ | Exact $n=0$ term carries $\frac{1}{2}\mathrm{Li}_3(R_0)$; linear error is $18.5\%$ on static `w/a/w` ($2.7031$ vs. $3.2024\,\mathrm{zJ}$). |
| `2410.21893` L538 (cf. L500) | `V_w = (\partial V/\partial T)_p` | Symbol overloaded: Eq. (19) defines $V_w$ as $(\partial V/\partial T)_p$, making $-V_w(p'-p)$ in Eq. (18) the intended Maxwell-relation term, so only reuse of the symbol $V_w$ (molar volume in Eq. (17) / L493 & Table I) is flawed. |
| `2410.21893` L755 | `h \propto (T_m - T)^{1/3}` | Exponent sign typo: should be $(T_m - T)^{-1/3}$. |
| `2509.13221v2` L486 | `quantitatively correct down to 10^\circ C` | Missing minus sign: should be $-10^\circ\mathrm{C}$ (CC error $3.43\%$ at $-10\,\mathrm{K}$). |
| `2509.13221v2` L560 | `g_{sr}(h) = B_2 e^{-\kappa_2 h} - B_1 e^{\kappa_1 h} \cos(q_o h - \alpha)` | Missing minus sign in exponent: should be $e^{-\kappa_1 h}$. |
| `2509.13221v2` L1039 | `\frac{1}{2}\gamma_{lv}(\nabla z_{sl})^2 + g(h)` | Subscript typo: should be $(\nabla z_{\mathrm{lv}})^2$. |
| `2509.13221v2` L1180 | `- (p_s - p_v) z_{sl} - (p_l - p_v) z_{lv}` | Missing $-z_{\mathrm{sl}}$ in liquid term; should be $-(p_l - p_v)(z_{\mathrm{lv}} - z_{\mathrm{sl}})$ to recover Eq. (19) identically (verified in SymPy; literal form adds spurious $+\frac{k_s}{k_l+k_s}(p_l - p_v)$). |
| `2509.13221v2` L1353 | `75 + 30 = 105 mN/J` | Unit typo: should be `mN/m` (= `mJ/m^2`). |
| `2003.02945` L506 vs. Table S1 | `g_R(h)=A_2 e^{-\kappa h}-A_1 e^{-\kappa_R h}\cos(k_{z,R} h)` | Labels $A_1, A_2$ swapped relative to Table S1 (where $A_1 \approx 0.07\text{–}0.11\,\mathrm{J\,m^{-2}}$ is monotonic, $A_2 \approx 10^{-4}\text{–}4\times 10^{-3}$ oscillatory) and Table S1 phase $\theta$ omitted from main Eq. (`grn`). |
| `1912.08118` L159, L193 | `\gamma_j [eV^{-1}]` | Unit typo in Tables I–II headers: damping constants $\gamma_j$ have units of `eV`, not `eV^-1`. |

---

## 6. Verified Primary References

All references below were opened as arXiv `.tex`/abstracts or verified via Crossref API:

1. J. Luengo-Márquez, F. Izquierdo-Ruiz, and L. G. MacDowell (2022), *Intermolecular forces at ice and water interfaces: Premelting, surface freezing, and regelation*, J. Chem. Phys. **157**, 044704, https://arxiv.org/abs/2205.04078v2, https://doi.org/10.1063/5.0097378
2. Ł. Baran, P. Llombart, and L. G. MacDowell (2025), *Understanding Interfacial Ice Premelting: Structure, Adhesion, and Nucleation*, J. Phys. Chem. C **129**, 4614–4631, https://arxiv.org/abs/2410.21893, https://doi.org/10.1021/acs.jpcc.4c07328
3. L. G. MacDowell (2026), *The key physics of ice premelting*, J. Chem. Phys. **164**, 030901, https://arxiv.org/abs/2509.13221v2, https://doi.org/10.1063/5.0302303
4. S. L. Bore, B. N. J. Persson, and H. A. Sveinsson (2026), *Why Ice Is So Slippery*, Phys. Rev. Lett. **137**, 216201, https://arxiv.org/abs/2603.11539v4, https://doi.org/10.1103/9wv5-ypdm
5. J. Fiedler, M. Boström, C. Persson, I. Brevik, R. Corkery, S. Y. Buhmann, and D. F. Parsons (2020), *Full-Spectrum High-Resolution Modeling of the Dielectric Function of Water*, J. Phys. Chem. B **124**, 3103–3113, https://arxiv.org/abs/1912.08118, https://doi.org/10.1021/acs.jpcb.0c00410
6. Y. Li, K. A. Milton, I. Brevik, O. I. Malyi, P. Thiyam, C. Persson, D. F. Parsons, and M. Boström (2022), *Premelting and formation of ice due to Casimir-Lifshitz interactions: Impact of improved parameterization for materials*, Phys. Rev. B **105**, 014203, https://arxiv.org/abs/2110.12912, https://doi.org/10.1103/PhysRevB.105.014203
7. P. Llombart, E. G. Noya, D. N. Sibley, A. J. Archer, and L. G. MacDowell (2020), *Rounded Layering Transitions on the Surface of Ice*, Phys. Rev. Lett. **124**, 065702, https://arxiv.org/abs/2003.02945, https://doi.org/10.1103/PhysRevLett.124.065702
8. P. Llombart, E. G. Noya, and L. G. MacDowell (2020), *Surface phase transitions and crystal habits of ice in the atmosphere*, Sci. Adv. **6**, eaay9322, https://arxiv.org/abs/2004.10465, https://doi.org/10.1126/sciadv.aay9322
9. J. Benet, P. Llombart, E. Sanz, and L. G. MacDowell (2019), *Structure and fluctuations of the premelted liquid film of ice at the triple point*, Mol. Phys. **117**, 2846–2864, https://arxiv.org/abs/2003.01829, https://doi.org/10.1080/00268976.2019.1583388
10. Ł. Baran and L. G. MacDowell (2026), *Impact of sodium and calcium chloride uptake on the interfacial behavior of ice: Premelting, structure, and dynamics*, J. Colloid Interface Sci. **721**, 140764, https://arxiv.org/abs/2512.21929, https://doi.org/10.1016/j.jcis.2026.140764
11. M. Elbaum and M. Schick (1991), *Application of the theory of dispersion forces to the surface melting of ice*, Phys. Rev. Lett. **66**, 1713–1716, https://doi.org/10.1103/PhysRevLett.66.1713
12. M. Elbaum, S. G. Lipson, and J. G. Dash (1993), *Optical study of surface melting on ice*, J. Cryst. Growth **129**, 491–505, https://doi.org/10.1016/0022-0248(93)90483-d
13. A. Lied, H. Dosch, and J. H. Bilgram (1994), *Surface melting of ice Ih single crystals revealed by glancing angle x-ray scattering*, Phys. Rev. Lett. **72**, 3554–3557, https://doi.org/10.1103/PhysRevLett.72.3554
14. H. Dosch, A. Lied, and J. H. Bilgram (1995), *Glancing-angle X-ray scattering studies of the premelting of ice surfaces*, Surf. Sci. **327**, 145–164, https://doi.org/10.1016/0039-6028(94)00801-9
15. H. Dosch, A. Lied, and J. H. Bilgram (1996), *Disruption of the hydrogen-bonding network at the surface of Ih ice near surface premelting*, Surf. Sci. **366**, 43–50, https://doi.org/10.1016/0039-6028(96)00805-9
16. H. Bluhm, D. F. Ogletree, C. S. Fadley, Z. Hussain, and M. Salmeron (2002), *The premelting of ice studied with photoelectron spectroscopy*, J. Phys.: Condens. Matter **14**, L227–L233, https://doi.org/10.1088/0953-8984/14/8/108
17. V. Sadtchenko and G. E. Ewing (2002), *Interfacial melting of thin ice films: An infrared study*, J. Chem. Phys. **116**, 4686–4697, https://doi.org/10.1063/1.1449947
18. T. Mitsui and K. Aoki (2019), *Fluctuation spectroscopy of surface melting of ice with and without impurities*, Phys. Rev. E **99**, 010801, https://doi.org/10.1103/PhysRevE.99.010801
19. J. Gelman Constantin, M. M. Gianetti, M. P. Longinotti, and H. R. Corti (2018), *The quasi-liquid layer of ice revisited: the role of temperature gradients and tip chemistry in AFM studies*, Atmos. Chem. Phys. **18**, 14965–14978, https://doi.org/10.5194/acp-18-14965-2018
20. A. Döppenschmidt and H.-J. Butt (2000), *Measuring the Thickness of the Liquid-like Layer on Ice Surfaces with Atomic Force Microscopy*, Langmuir **16**, 6709–6714, https://doi.org/10.1021/la990799w
21. M. A. Sánchez et al. (2016/2017), *Experimental and theoretical evidence for bilayer-by-bilayer surface melting of crystalline ice*, Proc. Natl. Acad. Sci. USA **114**, 227–232, https://doi.org/10.1073/pnas.1612893114
22. K.-i. Murata, H. Asakawa, K. Nagashima, Y. Furukawa, and G. Sazaki (2016), *Thermodynamic origin of surface melting on ice crystals*, Proc. Natl. Acad. Sci. USA **113**, E6741, https://doi.org/10.1073/pnas.1608888113
23. G. Sazaki, S. Zepeda, S. Nakatsubo, M. Yokomine, and Y. Furukawa (2012), *Quasi-liquid layers on ice crystal surfaces are made up of two different phases*, Proc. Natl. Acad. Sci. USA **109**, 1052–1055, https://doi.org/10.1073/pnas.1116685109
24. B. Slater and A. Michaelides (2019), *Surface premelting of water ice*, Nat. Rev. Chem. **3**, 172–188, https://doi.org/10.1038/s41570-019-0080-8
25. Y. Nagata, T. Hama, E. H. G. Backus, M. Mezger, D. Bonn, M. Bonn, and G. Sazaki (2019), *The Surface of Ice under Equilibrium and Nonequilibrium Conditions*, Acc. Chem. Res. **52**, 1006–1015, https://doi.org/10.1021/acs.accounts.8b00615
26. D. M. Murphy and T. Koop (2005), *Review of the vapour pressures of ice and supercooled water for atmospheric applications*, Q. J. R. Meteorol. Soc. **131**, 1539–1565, https://doi.org/10.1256/qj.04.94
27. S. G. Warren and R. E. Brandt (2008), *Optical constants of ice from the ultraviolet to the microwave: A revised compilation*, J. Geophys. Res. **113**, D14220, https://doi.org/10.1029/2007jd009744
28. H. Hayashi and N. Hiraoka (2015), *Accurate Measurements of Dielectric and Optical Functions of Liquid Water and Liquid Benzene in the VUV Region (1–100 eV) Using Small-Angle Inelastic X-ray Scattering*, J. Phys. Chem. B **119**, 5609–5623, https://doi.org/10.1021/acs.jpcb.5b01567
29. J. S. Wettlaufer (1999), *Impurity Effects in the Premelting of Ice*, Phys. Rev. Lett. **82**, 2516–2519, https://doi.org/10.1103/PhysRevLett.82.2516
30. Y. Furukawa, M. Yamamoto, and T. Kuroda (1987), *Ellipsometric study of the transition layer on the surface of an ice crystal*, J. Cryst. Growth **82**, 665–677, https://doi.org/10.1016/s0022-0248(87)80012-x
31. D. Beaglehole and D. Nason (1980), *Transition layer on the surface on ice*, Surf. Sci. **96**, 357–363, https://doi.org/10.1016/0039-6028(80)90313-1
32. J. Benet, P. Llombart, E. Sanz, and L. G. MacDowell (2016), *Premelting-Induced Smoothening of the Ice-Vapor Interface*, Phys. Rev. Lett. **117**, 096101, https://doi.org/10.1103/PhysRevLett.117.096101
33. D. N. Sibley, P. Llombart, E. G. Noya, A. J. Archer, and L. G. MacDowell (2021), *How ice grows from premelting films and water droplets*, Nat. Commun. **12**, 239, https://doi.org/10.1038/s41467-020-20318-6
34. M. L. Berrens, M. F. Calegari Andrade, J. T. Fourkas, T. A. Pham, and D. Donadio (2024), *Molecular Fingerprints of Ice Surfaces in Sum Frequency Generation Spectra: a First Principles Machine Learning Study*, https://arxiv.org/abs/2410.19980
