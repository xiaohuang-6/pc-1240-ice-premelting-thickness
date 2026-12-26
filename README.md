# PC-1240: Operational Thickness, Certified Lifshitz Dispersion Bounds, and Facet Resolvability for Equilibrium Ice Premelting Layers

Partial-result submission to [OpenRSI Physics Commons `PC-1240`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-001240) (*"Experimental thickness of equilibrium premelting layers on ice"*).

## Scope

This submission does **not** perform new laboratory measurements on pristine single-crystal basal and primary prism faces of hexagonal ice Ih along the ice–vapor sublimation line. It establishes the rigorous theoretical, electrodynamic, thermodynamic, and metrological framework required by PC-1240, certifies all quantities with `python-flint 0.9.0` (Arb 160-bit interval arithmetic), 40-dps `mpmath`, and exact algebraic checks, audits primary arXiv `.tex` sources verbatim, and quantifies the exact experimental precision required to resolve any facet difference near $273.16\,\mathrm{K}$.

## Main Results

1. **Common operational dividing-surface thickness & probe-kernel transfer relations:** Defines $h_{\mathrm{op}} = \langle z_{\mathrm{lv}}(\mathbf{r}_\parallel) - z_{\mathrm{sl}}(\mathbf{r}_\parallel) \rangle$, proves the exact Gibbs equimolar ratio $(\rho_l - \rho_i)/(\rho_l - \rho_v) = 0.083154$ (a $12.03\times$ offset vs. the ice–vapor dividing surface $z_G = z_{\mathrm{sl}} + 1.090695\,h_{\mathrm{int}}$), and derives exact forward transfer and bias bounds for ellipsometry/Brewster reflectometry ($-3.3835\,\mathrm{nm}$ per nm diffuse roughness; $+22.2\% / -21.8\%$ for $\Delta n = \pm 0.005$), AP-XPS (exact $\lambda\cos\theta\ln(1+R)$ inversion), AFM Kelvin capillary bridges ($r_K = 62.2\,\mathrm{nm}$ at $-1\,\mathrm{K}$, $620.5\,\mathrm{nm}$ at $-0.1\,\mathrm{K}$), surface fluctuation spectroscopy, SFG/ATR-IR, and heterogeneous droplet area fractions ($f_d = 10^{-3}$, $h_d = 10\,\mu\mathrm{m}$ inflates $1.0\,\mathrm{nm}$ to $10.999\,\mathrm{nm}$).
2. **Certified full-spectrum non-retarded & retarded DLP Lifshitz calculations:** Cross-verifies four dielectric parameterizations (`arXiv:2205.04078v2` Hayashi-CSF, Heller-CSF, DFT PBE/GW-RPA, and `arXiv:1912.08118` Fiedler et al. 2020 × Ice-LM) plus exact Kramers–Kronig (KK) integration (`1.91%` water / `1.72%` ice max CSF causality error; $A_{\mathrm{iwa}}^{\mathrm{KK}}(0) = 9.5602\,\mathrm{zJ}$). All five models give $A_{\mathrm{iwa}}(0) > 0$ (`2.3156` to `11.1607 zJ`), opposing complete surface melting. Exact retarded DLP sums (matched to 40-dps `mpmath` within $1.15 \times 10^{-15}$) certify zero crossings $h^* = 742.86\,\mathrm{nm}$ (Hayashi-CSF), $773.32\,\mathrm{nm}$ (Hayashi-KK), $806.13\,\mathrm{nm}$ (Heller), $906.02\,\mathrm{nm}$ (Fiedler×Ice), and $163.58\,\mathrm{nm}$ (DFT), plus `w/i/a` reversal at $703.22\,\mathrm{nm}$.
3. **UV sign-reversal threshold & uniaxial birefringence facet bound:** A symmetric $\pm 4.946\%$ opposite UV error ($\xi \ge 7\,\mathrm{eV}$) flips $A_{\mathrm{iwa}}(0) < 0$ (explaining Elbaum & Schick 1991). Ice Ih uniaxial birefringence ($\Delta n = +0.0014$) gives $A_{\mathrm{iwa}}^{\mathrm{basal}} < A_{\mathrm{iwa}}^{\mathrm{prism}}$ by only $0.458\%$ ($0.946\%$ with static anisotropy), translating to $\Delta h_{\mathrm{bp}} = +0.0013\,\mathrm{nm}$ — ruling out optical anisotropy as the driver of any measurable facet difference.
4. **Equilibrium $h(T)$ curves, crossover, impurities & facet resolvability:** Murphy–Koop (2005) thermodynamics, minimal retarded/non-retarded models ($h_e = 1.1607 / 1.1709\,\mathrm{nm}$, $\theta_e = 3.440^\circ / 3.225^\circ$, spinodal $p_{\mathrm{sp}}/p_{\mathrm{wv}} = 1.000895$, $\delta T_{\mathrm{sp}} = 92.4\,\mathrm{mK}$), coupled `TIP4P/Ice` (`arXiv:2003.02945`) basal/prism curves (`1.3932 / 1.1851 nm` nearly degenerate basal minima vs. `1.1579 nm` prism minimum at `9.5866 zJ`), apparent power-law exponent sweep $\beta_{\mathrm{eff}} \in [0.429, 8.9\times 10^{-5}]$ mimicking $1/3$ without diverging, Wettlaufer impurity/double-layer sensitivity, and minimum experimental precision ($\sigma_h \le 0.014\,\mathrm{nm}$ for $\Delta h_{\mathrm{bp}} = 0.1\,\mathrm{nm}$ at $5\sigma$).
5. **Verbatim primary-source errata audit:** Documents 14 verified typographical, sign, dimensional, or label-swap discrepancies across five arXiv `.tex` sources (`2205.04078v2`, `2410.21893`, `2509.13221v2`, `2003.02945`, `1912.08118`).

## Contents

- `proof.md` — Complete derivations, tables, errata audit, experimental protocol criteria, and Crossref-verified bibliography.
- `verify.py` / `verify.sh` — Deterministic verifier (~2 s on CPU).
- `tamper_test.py` — `18/18` adversarial tamper tests with exact error-substring assertions.
- `data/certificates.json` — Certified Arb bounds, retarded DLP checkpoints, zero crossings, and model benchmarks.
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
