# PC-1511 — Octant and Departure from Maximal Atmospheric Neutrino Mixing (Partial Result)

This repository contains an independently reproducible analytical, numerical, and primary-source verification package addressing **PC-1511** (`PC-001511`, https://openrsi.foundation/openrsi-physics/#commons/p/PC-1511).

**Scope (honest partial result):** Establishing the physical octant of $\theta_{23}$ and excluding maximal mixing ($\theta_{23} = 45^\circ$, i.e. $D_{23} \equiv \sin^2\theta_{23} - \tfrac{1}{2} = 0$) unconditionally remains **open** experimentally. Three post-JUNO-207.2d global fits released in December 2026 disagree even on the sign of $D_{23}$ in normal ordering (NO): NuFIT 7.0 gives $0.480$ (lower octant), Bari 2026.a gives $0.4908$ (lower octant), and Valencia 2026 gives $0.546$ (upper octant), while all three remain compatible with maximal mixing within $\sim 1$–$1.5\sigma$ nominal and all three agree on the upper octant in inverted ordering (IO: $0.5446$–$0.557$).

## Key Contents

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `cpp/osc3f.cpp`, `data/results_t1.json`, `data/cpp_benchmarks.json`)** — Exact PMNS octant parametrization in $D_{23} = \sin^2\theta_{23} - \tfrac{1}{2}$, vacuum disappearance symmetry breaking ($\Delta P_{\mu\mu}^{\mathrm{odd}} = -8 D_{23} c_{13}^2 s_{13}^2 \sin^2\Delta_{31}$ for $\Delta_{21}=0$), $\mu$–$\tau$ reflection symmetry proof, and cross-language verification of a zero-dependency ISO C++17 `long double` Cayley–Hamilton 3-flavor matter propagator against 80-dps `mpmath.expm` (`max_prob_err = 8.86e-17`, `max_oct_err = 5.51e-18`, 3-layer core-mantle Earth error `8.83e-18`).
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/results_t2.json`)** — Exact boundary-regularized Chernoff half-$\chi^2_1$ test for $H_0: \sin^2 2\theta_{23} = 1$ (validated by 200,000 seeded Monte Carlo draws: `frac_zero = 0.5012`, empirical $p(t\ge 4) = 0.02300$ vs exact `0.02275` and naive Wilks `0.04550`), data-selected vs pre-specified octant test comparison, and 80-dps outward-rounded Arb conversions for 17 published 2024–2026 $\sin^2\theta_{23}$ entries (including exact rational Bari 2026.a $|U_{\mu 3}|^2/|U_{\tau 3}|^2 = 1227/1273$ NO and $2723/2277$ IO).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/results_t3.json`)** — Analytic leading-order $\theta_{13}$ octant-mirror shift certified in 80-dps Arb, a `96×144` global sign-change cell clone search across HK (`295 km, 0.6 GeV`), NOvA (`810 km, 2.0 GeV`), and DUNE (`1300 km, 2.5 GeV`) finding 4 solutions numerically per case (2 opposite-octant clones; explicitly disclaiming algebraic completeness), and reactor-constrained wrong-octant residuals minimized over both MOs.
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/results_t4.json`, `data/bari2026_slices/`)** — Reproducible offline analysis of SHA-256-locked CC BY 4.0 Bari 2026.a 1D and 2D $\Delta\chi^2$ slices (`SolRea_JUNO_ACdis`, `SolRea_JUNO_AC`, `ALL`), contrasting NO's monotone upper-octant shoulder ($\Delta\chi^2(0.5) = 0.0761$ spline, $\Delta\chi^2(0.543971) = 1.43816$) against IO's double-well barrier ($\Delta\chi^2_{\mathrm{bar}} = 1.5165$ at $0.4966$) and measuring empirical 2D degeneracy slopes (`s23_s13`, `s23_delta`, `s23_dm2atm`).
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `cpp/osc3f.cpp`, `data/cpp_forecast.json`, `data/results_t5.json`)** — Transparent multi-bin exact-3-flavor Asimov octant-sensitivity forecast for Hyper-Kamiokande 10 yr ($27\times 10^{21}$ POT, 1:3 FHC:RHC) and DUNE Phase I/II (`168`, `336`, `624` kt·MW·yr) profiling over wrong octant, both MOs, $\delta_{\mathrm{CP}}$, $\sin^2\theta_{13}$, $\Delta m^2_{31}$, and Gaussian nuisance pulls. Explains the universal midpoint `~0.510` of HK Tab. 4, DUNE Snowmass, and our forecast via the exact disappearance maximum $s_{23,\max}^2 = 1/(2c_{13}^2) = 0.51134$, quantifies the subadditive shared-reactor-$\theta_{13}$-prior double-counting correction (`-1.63` at `0.546`, `-5.29` at `0.568` for `COMB_336`), and shows that Bari 2026.a (`0.4908`, `COMB_624 = 1.38`) and SK+DC+ORCA6 (`0.520`, `1.61`) remain open even after HK 10 yr + DUNE Phase II.
6. **Primary-Source Audit (`scripts/audit_literature.py`, `data/literature_audit.json`, `sources.md`)** — Audits all 5 PC-1511 card sources plus 7 supporting papers (13 checks, 4 discrepancies/caveats flagged, including T2K-Gd Table 5 blank IO $1\sigma$ cells and `Δm²₁₃ IO` header typo).

## Quick Verification

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
python3 -B scripts/tamper_test.py
```

`verify.sh` refuses `PYTHONOPTIMIZE` / `python3 -O` / `-OO`, live-recompiles `cpp/osc3f.cpp` with `g++ -O3 -std=c++17 -Wall -Wextra -Werror`, replays `--benchmarks` and `--forecast` byte-for-byte, cross-checks 80-dps `mpmath` and Arb outward enclosures, verifies CC BY 4.0 Bari slice SHA-256 hashes, checks `manifest.json` SHA-256 integrity, and produces deterministic byte-identical output.

## Attribution & Licensing

- Code: Apache-2.0. Original text and derived tables: CC BY 4.0.
- `data/bari2026_slices/`: CC BY 4.0 excerpts from Bari Group release 2026.a (https://global-nu.org/results.html, citing Capozzi et al., https://arxiv.org/abs/2612.34662). No third-party PDFs or `.tex` sources are redistributed.
