# PC-1240: Operational Thickness, High-Precision Lifshitz Dispersion Estimates, and Facet Resolvability for Equilibrium Ice Premelting Layers

Partial-result submission to [OpenRSI Physics Commons `PC-1240`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001240) (*"Experimental thickness of equilibrium premelting layers on ice"*).

## Scope

This submission does **not** perform new laboratory measurements on pristine single-crystal basal and primary prism faces of hexagonal ice Ih along the ice–vapor sublimation line. It establishes the theoretical, electrodynamic, thermodynamic, and metrological framework required by PC-1240, computes high-precision numerical estimates with `python-flint 0.9.0` (160-bit Arb partial sums with extrapolated high-frequency tails — not proven enclosures), IEEE-754 double precision (`Fiedler × Ice-LM`), ordinary adaptive quadrature cross-checked at `n=1, 760 nm` against 40-dps `mpmath`, and exact algebraic/ODE checks, audits primary arXiv `.tex` sources verbatim, and quantifies the experimental precision required to resolve any facet difference near $273.16\,\mathrm{K}$.

## Main Results

1. **Common operational dividing-surface thickness & probe-kernel transfer relations:** Defines $h_{\mathrm{op}} = \langle z_{\mathrm{lv}}(\mathbf{r}_\parallel) - z_{\mathrm{sl}}(\mathbf{r}_\parallel) \rangle$, proves the exact Gibbs equimolar ratio $(\rho_l - \rho_i)/(\rho_l - \rho_v) = 0.083154$ (a $12.03\times$ offset vs. the ice–vapor dividing surface $z_G = z_{\mathrm{sl}} + 1.090695\,h_{\mathrm{int}}$), and derives exact forward transfer and bias bounds for ellipsometry/Brewster reflectometry ($-3.3835\,\mathrm{nm}$ per nm diffuse roughness; $+22.2\% / -21.8\%$ for $\Delta n = \pm 0.005$), AP-XPS (exact $\lambda\cos\theta\ln(1+R)$ inversion), AFM Kelvin capillary bridges ($r_K = 62.2\,\mathrm{nm}$ at $-1\,\mathrm{K}$, $620.5\,\mathrm{nm}$ at $-0.1\,\mathrm{K}$), surface fluctuation spectroscopy, SFG/ATR-IR, and heterogeneous droplet area fractions ($f_d = 10^{-3}$, $h_d = 10\,\mu\mathrm{m}$ inflates $1.0\,\mathrm{nm}$ to $10.999\,\mathrm{nm}$).
2. **High-precision non-retarded & retarded DLP Lifshitz estimates:** Builds on the positive ice/water/vapor Hamaker sign ($A_{\mathrm{iwa}}(0) > 0$, opposing complete surface melting; $9.54\,\mathrm{zJ}$ Hayashi-CSF, $2.30\,\mathrm{zJ}$ DFT) already reported in `arXiv:2205.04078v2`, adding 160-bit Arb partial sums with extrapolated tails (not proven enclosures; $R = O(n^{-4})$ for pure-Lorentz/CSF models) across Hayashi-CSF, Heller-CSF, and DFT PBE/GW-RPA, an IEEE-754 float sum ($N = 10{,}000$; asymptotic $R = O(n^{-2})$ from $1/\xi$ Debye terms) for `arXiv:1912.08118` Fiedler et al. (2020) × Ice-LM (`11.1607 zJ`), spline Kramers–Kronig integration (`1.911%` water / `1.772%` ice peak CSF causality error; $A_{\mathrm{iwa}}^{\mathrm{KK}}(0) = 9.5602\,\mathrm{zJ}$), the $18.5\%$ static `w/a/w` $\mathrm{Li}_3$ correction, and ordinary-quadrature retarded zero crossings (single-mode `n=1, 760 nm` checked against 40-dps `mpmath` to $3.754 \times 10^{-16}$) $h^* = 742.86\,\mathrm{nm}$ (Hayashi-CSF), $773.32\,\mathrm{nm}$ (Hayashi-KK), $806.13\,\mathrm{nm}$ (Heller), $906.02\,\mathrm{nm}$ (Fiedler×Ice), and $163.58\,\mathrm{nm}$ (DFT), plus `w/i/a` reversal at $703.22\,\mathrm{nm}$ — all recomputed from scratch by `verify.py`.
3. **UV sign-reversal threshold & uniaxial birefringence facet bound:** A symmetric $\pm 4.946\%$ opposite UV error ($\xi \ge 7\,\mathrm{eV}$) flips $A_{\mathrm{iwa}}(0) < 0$ (explaining Elbaum & Schick 1991). Ice Ih uniaxial birefringence ($\Delta n = +0.0014$) gives $A_{\mathrm{iwa}}^{\mathrm{basal}} < A_{\mathrm{iwa}}^{\mathrm{prism}}$ by only $0.458\%$ ($0.946\%$ with static anisotropy), translating to $\Delta h_{\mathrm{bp}} = +0.0013\,\mathrm{nm}$ — ruling out optical anisotropy as the driver of any measurable facet difference.
4. **Equilibrium $h(T)$ curves, crossover, impurities, nonlinear PB & facet resolvability:** Reproduces the non-retarded Hayashi minimal-model benchmark already reported in `arXiv:2205.04078v2` ($\approx 1.16\,\mathrm{nm}$, $-0.135\,\mathrm{mJ\,m^{-2}}$, $3.4^\circ$, $p_{\mathrm{sp}}/p_{\mathrm{wv}} \approx 1.0009$; our inputs give $1.1607\,\mathrm{nm}$, $-0.1363\,\mathrm{mJ\,m^{-2}}$, $3.440^\circ$, $1.000895$, $\delta T_{\mathrm{sp}} = 92.4\,\mathrm{mK}$), and **adds** exact retarded shifts ($1.1709\,\mathrm{nm}$, $-0.1198\,\mathrm{mJ\,m^{-2}}$, $3.225^\circ$, barrier at $1096.6\,\mathrm{nm}$), DFT spinodal ($1.5205\,\mathrm{nm}$, $12.22\,\mathrm{mK}$), Murphy–Koop (2005) thermodynamics, coupled `TIP4P/Ice` (`arXiv:2003.02945`) basal/prism curves (`1.3932 / 1.1851 nm` nearly degenerate basal minima vs. `1.1579 nm` prism minimum at `9.5866 zJ`), apparent power-law exponent sweep $\beta_{\mathrm{eff}} \in [0.429, 8.9\times 10^{-5}]$ mimicking $1/3$ without diverging, Wettlaufer impurity bounds, **exact nonlinear 1:1 Poisson–Boltzmann double-layer bounds** (`2.7689` / `0.1086 mC/m^2` symmetric and `6.0011` / `0.2205 mC/m^2` neutral-vapor to balance $|\Pi_{\mathrm{vdW}}|$ at `2 / 10 nm`; unbinding at `3.6341` / `7.8801 mC/m^2`; ODE-shooting verified), and minimum experimental precision ($\sigma_h \le 0.014\,\mathrm{nm}$ for $\Delta h_{\mathrm{bp}} = 0.1\,\mathrm{nm}$ at $5\sigma$).
5. **Verbatim primary-source errata audit:** Documents 13 verified typographical, sign, dimensional, or label-swap discrepancies across five arXiv `.tex` sources (`2205.04078v2`, `2410.21893`, `2509.13221v2`, `2003.02945`, `1912.08118`).

## Contents

- `proof.md` — Complete derivations, tables, errata audit, experimental protocol criteria, and Crossref-verified bibliography.
- `verify.py` / `verify.sh` — Deterministic verifier (~12 s on CPU) recomputing all claimed crossings, KK audit, retarded minimal model/barrier, DFT spinodal, crossover table, and nonlinear 1:1 PB bounds from scratch.
- `tamper_test.py` — `23/23` adversarial tamper tests with exact error-substring assertions.
- `data/certificates.json` — Reference numerical estimates, retarded DLP checkpoints, zero crossings, and model benchmarks verified by `verify.py`.
- `summary.json` / `check_output.txt` — Canonical deterministic verification output.
- `manifest.json` — SHA-256 manifest of all repository files.
- `log.md` — Chronological development log documenting catches and corrections.
- `trace/events.jsonl` — Redacted `pc-trace/1` research trajectory.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B tamper_test.py
```

Dependencies: Python 3.13, `python-flint`, `mpmath`, `numpy`, `scipy`.

## License

Text and data under CC BY 4.0; code under Apache-2.0.
