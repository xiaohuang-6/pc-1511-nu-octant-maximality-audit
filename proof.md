# Analytical Proofs, Certified Results, and Primary-Source Audit — PC-1511

This document presents the five disjoint results and the primary-source audit supporting our partial submission to **PC-1511** (*Octant and departure from maximal atmospheric neutrino mixing*, `PC-001511`). Throughout, raw $\Delta\chi^2$ values are distinguished strictly from uncalibrated Gaussian $\sqrt{\Delta\chi^2}$ proxies.

---

## Theorem 1 — Exact PMNS Octant Parametrization, Disappearance Symmetry Breaking, and $\mu$–$\tau$ Reflection Symmetry

Define the departure parameter
$$D_{23} \equiv \sin^2\theta_{23} - \frac{1}{2} \in \left(-\frac{1}{2},\,\frac{1}{2}\right),$$
so that $\sin^2\theta_{23} = \tfrac{1}{2} + D_{23}$, $\cos^2\theta_{23} = \tfrac{1}{2} - D_{23}$, and octant reflection $\theta_{23} \mapsto \tfrac{\pi}{2} - \theta_{23}$ acts as $\mathcal{O}: D_{23} \mapsto -D_{23}$.

**Statements (verified symbolically in SymPy, `scripts/prove_theorem_1.py`):**

1. **Flavor ratio & two-flavor amplitude:**
   $$\frac{|U_{\mu 3}|^2}{|U_{\tau 3}|^2} = \tan^2\theta_{23} = \frac{1 + 2D_{23}}{1 - 2D_{23}}, \qquad \sin^2 2\theta_{23} = 1 - 4D_{23}^2.$$
   Hence $\sin^2 2\theta_{23}$ is strictly even under $\mathcal{O}$ and achieves its unique physical maximum $\sin^2 2\theta_{23}=1$ on the boundary $D_{23}=0$.
2. **Exact leading disappearance center shift and odd term:**
   In three-flavor mixing, $|U_{\mu 3}|^2 = c_{13}^2(\tfrac{1}{2} + D_{23})$. The effective $\nu_\mu\to\nu_\mu$ atmospheric amplitude is
   $$\sin^2 2\theta_{\mu\mu}^{\mathrm{eff}} \equiv 4|U_{\mu 3}|^2(1 - |U_{\mu 3}|^2),$$
   whose octant-odd part is $\tfrac{1}{2}[\sin^2 2\theta_{\mu\mu}^{\mathrm{eff}}(D_{23}) - \sin^2 2\theta_{\mu\mu}^{\mathrm{eff}}(-D_{23})] = +4 D_{23} c_{13}^2 s_{13}^2$. Crucially, $\sin^2 2\theta_{\mu\mu}^{\mathrm{eff}}$ is maximized at $|U_{\mu 3}|^2 = \tfrac{1}{2}$, i.e.
   $$s_{23,\max}^2 = \frac{1}{2c_{13}^2} = \frac{1}{2(1 - s_{13}^2)} \approx 0.511341 \quad (s_{13}^2 = 0.02218),$$
   *not* at $s_{23}^2 = 0.5000$.
3. **Exact vacuum $\Delta_{21}\to 0$ octant asymmetry and compensation:**
   For $P_{\mu\mu}^{\mathrm{vac}} = 1 - 4(u_1 u_2 \sin^2\Delta_{21} + u_1 u_3 \sin^2\Delta_{31} + u_2 u_3 \sin^2\Delta_{32})$ with $u_i \equiv |U_{\mu i}|^2$, the full SymPy expression agrees with the closed bilinear identity to residual `0.0` (`50`-digit exact rational check). In the $\Delta_{21}\to 0$ limit, $f(D)=(1-u_3)u_3$ satisfies $f(D)-f(-D) = +2 D c_{13}^2 s_{13}^2$, yielding (residual `3.47e-164`):
   $$P_{\mu\mu}(D_{23}) - P_{\mu\mu}(-D_{23}) = -8 D_{23} c_{13}^2 s_{13}^2 \sin^2\Delta_{31},$$
   $$P_{\mu e}(D_{23}) - P_{\mu e}(-D_{23}) = +8 D_{23} c_{13}^2 s_{13}^2 \sin^2\Delta_{31}, \qquad P_{\mu\tau}(D_{23}) - P_{\mu\tau}(-D_{23}) = 0.$$
   For general $\Delta_{21}\neq 0$, the exact $\cos\delta_{\mathrm{CP}}$-dependent odd parts of $u_1 u_2$, $u_1 u_3$, and $u_2 u_3$ are factored verbatim in `data/results_t1.json`. Meanwhile, $J_{\mathrm{CP}}^2 = c_{12}^2 s_{12}^2 c_{13}^4 s_{13}^2(\tfrac{1}{4}-D_{23}^2)\sin^2\delta_{\mathrm{CP}}$ is strictly even under $\mathcal{O}$.
4. **$\mu$–$\tau$ reflection symmetry:**
   $|U_{\mu 3}|^2 - |U_{\tau 3}|^2 = 2 D_{23} c_{13}^2$. At $D_{23}=0$, $|U_{\mu 1}|^2 - |U_{\tau 1}|^2 = +2 c_{12} s_{12} s_{13} \cos\delta_{\mathrm{CP}}$ and $|U_{\mu 2}|^2 - |U_{\tau 2}|^2 = -2 c_{12} s_{12} s_{13} \cos\delta_{\mathrm{CP}}$. For $c_{12}s_{12}s_{13} \neq 0$, $|U_{\mu i}|=|U_{\tau i}|$ for all $i\in\{1,2,3\}$ holds if and only if $D_{23}=0$ and $\cos\delta_{\mathrm{CP}}=0$ ($\delta_{\mathrm{CP}}=\pm\pi/2$).

**Cross-language numerical certification (`cpp/osc3f.cpp` vs 80-dps `mpmath.expm`):**

Across 16 vacuum/matter benchmarks (NO/IO, $\nu/\bar\nu$, HK `295 km`, NOvA `810 km`, DUNE 1st/2nd max `1300 km`, atmospheric `3000–6000 km`) plus a symmetric 3-layer core-mantle Earth profile (`3000-4000-3000 km`, $\rho=[4.5, 11.0, 4.5]\,\mathrm{g/cm}^3$ at $6\,\mathrm{GeV}$):
- Max probability discrepancy: `8.860e-17`
- Max octant-difference $\Delta P_{\alpha\beta}^{\mathrm{oct}}$ discrepancy: `5.511e-18`
- 3-layer Earth discrepancy: `8.832e-18`
- Max unitarity residual: `7.589e-19`; max CPT residual: `7.047e-19`
- Vacuum closed bilinear residual (80 dps): `1.005e-81`

Representative matter benchmarks at $D_{23}=0.05$, $\delta_{\mathrm{CP}}=1.186\pi$, NO $\nu$: HK (`295 km, 0.6 GeV`) gives $\Delta P_{\mu\mu}^{\mathrm{oct}} = -0.009119$, $\Delta P_{\mu e}^{\mathrm{oct}} = +0.009256$; NOvA (`810 km, 2.0 GeV`) gives $-0.008702$, $+0.009400$; DUNE 1st max (`1300 km, 2.5 GeV`) gives $-0.012188$, $+0.012583$; DUNE 2nd max (`0.85 GeV`) gives $-0.006215$, $+0.007745$ ($|\Delta P_{\mu e}/\Delta P_{\mu\mu}|=1.246$); ATM (`6000 km, 6.0 GeV`) gives $-0.059349$, $+0.059958$.

---

## Theorem 2 — One-Parameter Disappearance Chernoff Toy Calibration, Appearance Interior-Point Restriction, and 80-dps Arb Interval Conversions

1. **One-parameter two-flavor disappearance toy — physical-boundary null $H_0: \sin^2 2\theta_{23} = 1$ ($y \le 1$):**
   For a Gaussian estimator $\hat y \sim \mathcal{N}(1,\sigma_y^2)$ constrained to the physical domain $y = \sin^2 2\theta_{23} \le 1$ in the **one-parameter two-flavor disappearance toy**, the profile likelihood-ratio statistic $t = \max(0, (1-\hat y)/\sigma_y)^2$ follows the Chernoff mixture $\tfrac{1}{2}\delta_0 + \tfrac{1}{2}\chi^2_1$. For every $t>0$ in this toy,
   $$p_{\mathrm{Chernoff}}(t) = \frac{1}{2}\operatorname{erfc}\!\left(\sqrt{\frac{t}{2}}\right) = \frac{1}{2}\,p_{\mathrm{Wilks}}(t).$$
   Seeded Monte Carlo (`seed=15112026`, `n=200000`) confirms `frac_zero = 0.501215`, empirical $p(t\ge 4) = 0.022995$ vs exact `0.022750` (naive Wilks `0.045500`), and $p(t\ge 9) = 0.001175$ vs exact `0.001350` (Wilks `0.002700`).
   **Domain restriction (crucial):** The rule $p_{\mathrm{Chernoff}} = \tfrac{1}{2}p_{\mathrm{Wilks}}$ applies **only** to this one-parameter two-flavor disappearance toy. It **does not apply** to tests of maximal mixing $H_0: \theta_{23}=45^\circ$ ($D_{23}=0$, $\sin^2\theta_{23}=0.5$) in analyses that **include appearance data** ($\nu_\mu\to\nu_e$, $\bar\nu_\mu\to\bar\nu_e$, or atmospheric/matter channels). Because appearance breaks the $D_{23}\leftrightarrow -D_{23}$ degeneracy linearly in $D_{23}$, $\sin^2\theta_{23}=0.5$ is an **interior point** of $(0,1)$, so under regular Wilks asymptotics $t\sim \chi^2_1$ (two-sided, $p = p_{\mathrm{Wilks}}(t)$); applying the halved Chernoff factor would **understate the $p$-value by about a factor of two** (seeded interior-point MC control $\hat D\sim\mathcal{N}(0,\sigma_D^2)$: `interior_frac_zero = 0.0`, empirical $p(t\ge 4) = 0.045125$ vs Wilks `0.045500`, ratio to Chernoff `1.9835×`; empirical $p(t\ge 9) = 0.002465$ vs Wilks `0.002700`). Moreover, even in pure disappearance extended to three flavors (Theorem 1), the leading amplitude $4|U_{\mu 3}|^2(1-|U_{\mu 3}|^2)$ reaches its physical boundary at $|U_{\mu 3}|^2=\tfrac{1}{2}$, i.e. $s_{23,\max}^2 = 1/(2c_{13}^2) = 0.51134156$ (for $s_{13}^2=0.02218$) rather than `0.5000`.
2. **Pre-specified vs data-selected octant test:**
   Under least-favorable boundary $D_{23}=0$ with $\hat D \sim \mathcal{N}(0,\sigma_D^2)$, a pre-specified one-sided test ($H_0: D_{23}\le 0$) yields half-$\chi^2_1$ ($p_{\mathrm{emp}}(t\ge 4)=0.022970$), whereas selecting whichever octant achieves the lower $\chi^2$ and reporting $|\hat D|^2/\sigma_D^2$ yields two-sided $\chi^2_1$ ($p_{\mathrm{emp}}(t\ge 4)=0.045175$). Real multi-parameter neutrino fits additionally include discrete mass-ordering modes and profiled nuisance parameters, so raw $\Delta\chi^2$ should not be converted blindly into Gaussian $\sigma$.
3. **Exact rational ratios and 80-dps Arb outward-rounded conversions (`17` published entries):**
   - Bari 2026.a `ALL` NO (`0.4908`): exact $|U_{\mu 3}|^2/|U_{\tau 3}|^2 = 1227/1273 \approx 0.963864$, $D_{23} = -0.0092$, $\theta_{23} \approx 44.47284^\circ$, $\sin^2 2\theta_{23} \approx 0.9996614$ (only $3.39\times 10^{-4}$ below unity).
   - Bari 2026.a `ALL` IO (`0.5446`): exact $|U_{\mu 3}|^2/|U_{\tau 3}|^2 = 2723/2277 \approx 1.195871$, $D_{23} = +0.0446$, $\theta_{23} \approx 47.55879^\circ$, $\sin^2 2\theta_{23} \approx 0.9920433$.
   - All 17 published entries (`bfp`, `lo1`, `hi1`, and `lo3`, `hi3` where quoted) are enclosed outward in 80-dps Arb and independently re-verified inside `scripts/check_all.py`.

---

## Theorem 3 — Appearance Octant–$\theta_{13}$–$\delta_{\mathrm{CP}}$–MO Degeneracy Manifold

At leading order, matching $\sin^2\theta_{23}\sin^2 2\theta_{13} = (1-\sin^2\theta_{23})\sin^2 2\theta_{13}'$ yields the exact mirror shift
$$s_{13}'^2 = \frac{1 - \sqrt{1 - 4 r s_{13}^2(1-s_{13}^2)}}{2}, \qquad r = \frac{s_{23}^2}{1-s_{23}^2}.$$
Certified in 80-dps Arb from $s_{13}^2 = 0.02218$ ($\sigma_{\mathrm{Bari}} = 0.00055$): $s_{23}^2 = 0.45 \to -7.470\sigma$, $0.47 \to -4.659\sigma$, $0.48 \to -3.168\sigma$, $0.4908 \to -1.490\sigma$, $0.52 \to +3.445\sigma$, $0.546 \to +8.402\sigma$, $0.568 \to +13.089\sigma$.

A `96×144` global sign-change cell scan on $(s_{13}^2,\delta_{\mathrm{CP}})\in[0.005,0.08]\times[-\pi,\pi)$ (plus generating-point seeding, checking both octants and both mass orderings) finds **4 distinct solutions numerically per benchmark** (1 generating point + 1 same-octant clone + 2 opposite-octant clones; algebraic completeness is not claimed):

| Benchmark | Found (flip-oct) | Flip-oct clones $(s_{13}^2, \delta_{\mathrm{CP}})$ [NO] | Min flip-oct residual ($\pm 2\sigma_{s_{13}}$, both MOs) |
|---|---|---|---|
| HK `295 km, 0.6 GeV`, $s_{23}^2=0.546$ | 4 (2) | $(0.02620,-31.20^\circ)$, $(0.02674,-149.45^\circ)$ | `7.150e-3` (NO) |
| HK `295 km, 0.6 GeV`, $s_{23}^2=0.480$ | 4 (2) | $(0.02007,-35.55^\circ)$, $(0.02046,-145.12^\circ)$ | `1.717e-3` (NO) |
| NOvA `810 km, 2.0 GeV`, $s_{23}^2=0.546$ | 4 (2) | $(0.02360,-36.72^\circ)$, $(0.02695,-149.38^\circ)$ | `7.607e-4` (NO) |
| DUNE `1300 km, 2.5 GeV`, $s_{23}^2=0.546$ | 4 (2) | $(0.02669,-148.33^\circ)$, $(0.02738,-30.80^\circ)$ | `7.694e-3` (NO) |
| DUNE `1300 km, 2.5 GeV`, $s_{23}^2=0.4908$ | 4 (2) | $(0.02138,-146.11^\circ)$, $(0.02192,-32.81^\circ)$ | `6.101e-9` (NO, pull `0.47σ`) |

At $s_{23}^2=0.4908$, an exact opposite-octant clone sits inside the Bari $1\sigma$ reactor $\theta_{13}$ band (`pull = 0.47σ`, residual `6.94e-18`), directly illustrating why single-energy appearance cannot separate $0.4908$ from its mirror.

---

## Theorem 4 — Reproducible Analysis of Bari 2026.a (CC BY 4.0) 1D & 2D $\Delta\chi^2$ Tables

Using SHA-256-locked CC BY 4.0 excerpts (`data/bari2026_slices/`, table interpolation precision $\sim 0.01$ in $\Delta\chi^2$ per Bari README; raw $\Delta\chi^2$ reported without uncalibrated $\sigma$ claims):

| Dataset | $\Delta\chi^2_{\mathrm{IO-NO}}$ | NO best $s_{23}^2$ | NO $\Delta\chi^2(0.5)$ | NO UO monotone? | IO best $s_{23}^2$ | IO $\Delta\chi^2(0.5)$ | IO wells ($\Delta\chi^2_{\mathrm{UO}}-\Delta\chi^2_{\mathrm{LO}}$) |
|---|---|---|---|---|---|---|---|
| `SolRea+JUNO+ACdis` | `+3.9665` | `0.4849` | `0.1506` | No | `0.5611` | `2.6826` | 2 (`-0.2472`) |
| `SolRea+JUNO+AC` | `+3.9916` | `0.4849` | `0.2123` | **Yes** | `0.5614` | `3.7979` | 2 (`-2.9146`) |
| `ALL` (+Atmos) | `+15.3390` | `0.4907` | `0.0761` | **Yes** | `0.5447` | `1.5066` | 2 (`-1.4724`) |

- In `ALL` NO, adding accelerator appearance eliminates the shallow upper-octant local dip into a monotone rising shoulder ($\Delta\chi^2_{\mathrm{NO}}(0.543971)=1.43816$), with cubic-spline $1\sigma=[0.4702,0.5383]$ and $3\sigma=[0.4438,0.5735]$ matching Bari Table II.
- In `ALL` IO, a genuine double-well persists: secondary LO minimum at `0.4838` ($\Delta\chi^2=1.4722$), barrier at `0.4966` ($\Delta\chi^2=1.5165$), primary UO minimum at `0.5447`.
- Empirical 2D ridge secant slopes from $s_{23}^2=0.48$ to $0.55$ in `ALL`:
  - `s23_s13`: NO `-0.00194` ($\Delta\hat s_{13}^2 = -0.00014$), IO `-0.00231` ($\Delta\hat s_{13}^2 = -0.00016$) — negative sign agrees with Theorem 3.
  - `s23_delta`: NO `-1.38716` ($\Delta\hat\delta/\pi = -0.09702$), IO `+0.06789` ($\Delta\hat\delta/\pi = +0.00475$).
  - `s23_dm2atm`: NO `+0.02060`, IO `+0.03459`.

---

## Theorem 5 — Combined DUNE + Hyper-Kamiokande Asimov Octant-Sensitivity Forecast

Our zero-dependency ISO C++17 multi-bin exact-3-flavor Asimov Poisson engine (`cpp/osc3f.cpp --forecast`, `fast double` vs `long double` max error `2.55e-15`) models:
- **Hyper-K 10 yr** (`295 km`, $\rho=2.6\,\mathrm{g/cm}^3$, $2.7\times 10^{22}$ POT, 1:3 FHC:RHC; calibrated to visually inspected `arXiv:2505.15019` Table 2 & Fig. 2, PDF p. 9, **with survival oscillations included** at Tab. 1 parameters: `HK_FHC_app` 16 bins `0.25–1.15 GeV` = `2785.3` [`510.6` bkg], `HK_RHC_app` = `1542.7` [`749.5` bkg incl. `229.2` wrong-sign $\nu_\mu\to\nu_e$], `HK_FHC_dis` 28 bins `0.25–2.95 GeV` = `8845.1` [`8355.4` RS $\nu_\mu$ + `489.7` WS/other], `HK_RHC_dis` 28 bins `0.25–2.95 GeV` = `12027.1` col-sum / `12027.2` printed [`7759.9` RS $\bar\nu_\mu$ + `4267.2` WS/other]; unoscillated RS yields `23898.3` FHC and `25137.4` RHC; wrong-sign/minor components sit in `bkg` templates rather than separately oscillated).
- **DUNE** (`1300 km`, $\rho=2.848\,\mathrm{g/cm}^3$, 1:1 FHC:RHC, **25 bins spanning `0.5–10.0 GeV`** matching `arXiv:2006.16043` Figs. 10–11; Phase I `168`, 7 yr staged `336`, 10 yr staged `624`, 15 yr staged `1104` kt·MW·yr per Table 5). Calibrated at exact Table 8 NO parameters ($\theta_{12}=0.5903$, $\theta_{23}=0.866$, $\theta_{13}=0.150$, $\Delta m^2_{21}=7.39\times 10^{-5}\,\mathrm{eV}^2$, $\Delta m^2_{32}=2.451\times 10^{-3}\,\mathrm{eV}^2$, `336 kt·MW·yr`) with **exact RS+WS oscillating sums inside each unmagnetized LArTPC bin**:
  - Table 6 ($\delta_{\mathrm{CP}}=-\pi/2$): `DUNE_FHC_app` = `1395.0` RS + `14.0` WS = `1409.0` sig, `362` bkg (`1771.0` total); `DUNE_RHC_app` = `164.0` RS + `95.0` WS = `259.0` sig, `216` bkg (printed total; cols sum `213`; `475.0` total).
  - Independent Table 6 cross-check ($\delta_{\mathrm{CP}}=0$, uncalibrated): `FHC_app` predicts `1185.6` RS + `19.8` WS = `1205.4` (vs `1174`, `+2.7%`); `RHC_app` predicts `232.6` RS + `85.1` WS = `317.7` (vs `317`, `+0.2%`).
  - Table 7 ($\delta_{\mathrm{CP}}=0$): `DUNE_FHC_dis` = `7235.0` RS + `542.0` WS + `275` non-$\mu$ bkg (`8052.0` total); `DUNE_RHC_dis` = `2656.0` RS + `1590.0` WS + `142` non-$\mu$ bkg (`4388.0` total).
  *(No energy-resolution smearing kernel, multi-ring decomposition, or ND covariance matrix is included; this is an effective binned-Poisson model.)*
- **Full minimization:** Wrong-octant $\Delta\chi^2_{\mathrm{WO}}$ is minimized over wrong-octant $s_{23}^2$ (multi-basin polish: boundary `0.50`, best interior wrong-octant basin, and alternate mirror/$\delta$ basin), **both** mass orderings (NO and IO), $\delta_{\mathrm{CP}}\in[0,2\pi)$, $\sin^2\theta_{13}$ (Bari prior $0.02218\pm 0.00055$), $\Delta m^2_{31}$, and 12 Gaussian nuisance pulls (norm, $\nu_e/\bar\nu_e$ cross-section ratio, background, energy scale). All values are **raw Asimov $\Delta\chi^2_{\mathrm{WO}}$**; $\sqrt{\Delta\chi^2_{\mathrm{WO}}}$ is *not* a calibrated frequentist $p$-value.

### Wrong-octant $\Delta\chi^2_{\mathrm{WO}} \ge 9$ blind bands ($\delta_{\mathrm{CP}} = 1.186\pi$, NO true)

| Systematic tier | HK 10 yr | DUNE 336 (7 yr) | DUNE 624 (10 yr) | COMB HK+DUNE 336 | COMB HK+DUNE 624 |
|---|---|---|---|---|---|
| `stat_only` (0%) | `[0.4769, 0.5414]` | `[0.4764, 0.5489]` | `[0.4833, 0.5412]` | `[0.4852, 0.5364]` | `[0.4867, 0.5346]` |
| `improved` (2.7% HK / 2.0% DU) | `[0.4729, 0.5483]` | `[0.4721, 0.5528]` | `[0.4803, 0.5452]` | `[0.4827, 0.5410]` | `[0.4847, 0.5384]` |
| `conservative` (4.9% HK / 3.5% DU) | `[0.4654, 0.5552]` | `[0.4670, 0.5576]` | `[0.4764, 0.5491]` | `[0.4795, 0.5448]` | `[0.4824, 0.5417]` |

**Key physical findings:**

1. **Comparison with published benchmarks & origin of the `~0.511` midpoint:** Visually verified Hyper-K Tab. 4 (`arXiv:2505.15019` p. 13) gives `[0.48, 0.54]` (`stat_only`), `[0.47, 0.55]` (`improved`), `[0.46, 0.56]` (`T2K 4.9%`) at $3\sigma$, and `[0.46, 0.56]`, `[0.45, 0.57]`, `[0.43, 0.59]` at $5\sigma$; our HK effective model matches every $3\sigma$ boundary within `0.002–0.005` (`improved` $5\sigma$: **`[0.4490, 0.5700]`** vs `[0.45, 0.57]`). For DUNE, visually inspected `arXiv:2006.16043` Fig. 20 (PDF p. 29, 10 yr staged = `624 kt·MW·yr`, using wider $\sin^2 2\theta_{13}=0.088\pm 0.003$, i.e. $\sigma(s_{13}^2)\approx 0.00078$) gives `3σ` `~[0.468, 0.548]` and $\sqrt{\Delta\chi^2}\approx 4.6\text{–}4.8$ (`Δχ² ≈ 21–23`) at `0.568`; our calibrated `DUNE 624` gives `[0.4803, 0.5452]` (`improved`) / `[0.4764, 0.5491]` (`conservative`) and `25.54` (`improved`) at `0.568` (slightly tighter with Bari's narrower $\sigma(s_{13}^2)=0.00055$ and no energy-resolution smearing). Snowmass (`arXiv:2203.06100` p. 10) quotes `~[0.47, 0.55]` following its `~1000 kt·MW·yr` discussion (15 yr staged = `1104 kt·MW·yr` in Table 5), not `336 kt·MW·yr` — we retract the earlier statement equating `DUNE 336` to Snowmass. **Every blind band centers near `0.509–0.513`**, matching Theorem 1's exact disappearance center $s_{23,\max}^2 = 1/(2c_{13}^2) = 0.51134$ (placing $0.52$ only `0.0087` from the disappearance maximum vs `0.0313` for $0.48$!). *(Note: in an illustrative fixed-$\theta_{13}$ single-bin 80-dps `mpmath` check at $2.45\,\mathrm{GeV}, 1300\,\mathrm{km}$, UO-true gives `44.9145` vs LO-true `43.0086` due to $+\delta/(3m)$ Poisson skewness — confirming the upward blind-band shift comes from $+s_{13}^2/(2c_{13}^2)$, not fixed-$\theta_{13}$ Poisson skewness.)*
2. **Sign-changing joint synergy (LO degeneracy breaking vs UO shared-reactor-prior subadditivity):** At $s_{23}^2 = 0.546$ (UO, `improved`), HK gives `7.72` and DUNE 336 gives `6.11` (naive sum `13.83`), yet the joint fit gives `12.64` (`synergy = -1.19`); at $s_{23}^2=0.568$, naive sum `39.89` overestimates joint `36.11` by **`3.79` units of $\Delta\chi^2$**. Scanning $\sigma(s_{13}^2)$ at `0.546` proves the cause: at fixed $\theta_{13}$ (`0.00000`) synergy is `+1.59`; at `0.00030` `+0.28`; at `0.00055` `-1.19`; at `0.00110` `-1.99`; and at `0.010` (free $\theta_{13}$) combined sensitivity collapses from `12.64` to `2.55` (`5.0×` loss). Conversely, in the lower octant at $s_{23}^2 = 0.480$ (`δ_CP=1.186π`), HK (`4.21`) and DUNE 336 (`5.98`) exhibit **positive** degeneracy-breaking synergy (`COMB_336 = 11.36`, `synergy = +1.18`, up to `+1.46` at `δ_CP=0`), because combining both baselines eliminates the competing mirror clone at `s23^2 ≈ 0.544`.
3. **December 2026 best-fit outlook (`improved`, $\delta_{\mathrm{CP}}=1.186\pi$, both MOs profiled):**
   - `T2K-Gd FC NO (0.568)`: `HK = 22.99`, `DUNE_336 = 16.90`, `COMB_336 = 36.11`, `COMB_624 = 42.67` (`DUNE_1104 = 36.64`, `COMB_1104 = 51.59`; decisively above `25`).
   - `Valencia 2026 NO (0.546)`: `HK = 7.72`, `DUNE_336 = 6.11`, `COMB_336 = 12.64`, `COMB_624 = 15.25` (above `9`, below `25`; $\delta_{\mathrm{CP}}$ sweep: `12.64`–`16.28` in `336`, `15.25`–`19.80` in `624`; `DUNE_1104 = 13.84`, `COMB_1104 = 18.89`).
   - `NuFIT 7.0 NO (0.480)`: `HK = 4.21`, `DUNE_336 = 5.98`, **`COMB_336 = 11.36`**, **`COMB_624 = 13.88`** ($\delta_{\mathrm{CP}}$ sweep: **`11.36`–`13.40`** in `336`, `13.88`–`18.52` in `624`; `DUNE_1104 = 13.31`, `COMB_1104 = 17.27`). With both HK (Tab. 2/Fig. 2) and DUNE (Tab. 6–8/Figs. 10–11) calibrated and multi-basin optimization enabled, `0.480` clears `Δχ²_WO = 9` in `COMB_336` across all scanned `δ_CP` values (`narrow HK` sensitivity check: `COMB_336 = 11.85`, `COMB_624 = 14.46`).
   - `SK+DC+ORCA6 NO (0.520)`: `HK = 0.76`, `DUNE_336 = 0.82`, `COMB_336 = 1.46`, `COMB_624 = 1.89` (sweep `1.45`–`1.92` / `1.88`–`2.49`; remains open).
   - `Bari 2026.a NO (0.4908)`: `HK = 0.58`, `DUNE_336 = 1.18`, `COMB_336 = 1.75`, `COMB_624 = 2.59` (sweep `1.74`–`1.89` / `2.57`–`2.79`; remains open even in Phase II! Narrow HK rescale check: `COMB_336 = 4.77`, `COMB_624 = 5.61`).

---

## Primary-Source Audit Summary (`data/literature_audit.json`, `14` checks, `5` flagged)

1. **T2K-Gd (`arXiv:2611.32106v2`, visually inspected PDF p. 16):** Table 5 prints column header `Δm²₁₃ IO` for `2.486 × 10⁻³ eV²` (actually `|Δm²₃₁| IO`), and both IO `1σ C.L.` cells (`δ_CP` and `sin²θ₂₃`) are blank (global FC excludes IO at $>1\sigma$).
2. **Bari 2026.a (`arXiv:2612.34662v1`, Tab. II vs CSV):** `δ/π` $2\sigma$ lower bound prints `0.920` vs CSV `0.920501`, and `N_sigma^alpha = 3.9` prints nominal `sqrt(15.339)` without non-Wilks/discrete-mode calibration.
3. **SK+DeepCore+ORCA6 (`arXiv:2610.12208v2`, Tab. I):** Fixes `sin²θ₁₃ = 0.022` (unprofiled); combined $\chi^2 = 1736.8$ exceeds sum of individual fits `1706.9` by `+29.9`; caption gives `T = -11.03` vs rounded `11.0`.
4. **DUNE (`arXiv:2006.16043`, PDF pp. 20–21, 29):** Table 6 RHC background columns sum to `145+40+22+6 = 213` vs printed total `216` (3-event rounding caveat in both $\delta_{\mathrm{CP}}=0$ and $-\pi/2$ columns); Snowmass p. 10 `~[0.47, 0.55]` follows its `~1000 kt·MW·yr` discussion (15 yr staged = `1104` in Table 5), not `336`.
5. **December 2026 global-fit NO octant divergence (`post-card-check: 2026-11-30`):** NuFIT 7.0 (`0.480`) and Bari 2026.a (`0.4908`) sit in the lower octant, whereas Valencia 2026 (`0.546`), SK+DC+ORCA6 (`0.52`), and T2K-Gd (`0.536` Bayes / `0.568` FC) sit in the upper octant (global-fit span `0.066`, total NO span `0.088`). All three December 2026 global fits agree on the upper octant in IO (`0.5446`–`0.557`).
