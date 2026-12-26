# PC-3134 Technical Analysis: Solver Audit, RK3 & Tangent-Space Fixes, Forensic Findings, Stationarity Audit, and Extended Relaxation Study

## 1. Problem statement and shared `fam00` lineage

`PC-3134` (*Lagrangian theory of Lorentz-force back-reaction in a high-Pm small-scale dynamo*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-3134`) asks how magnetic Lorentz-force feedback alters finite-time Lagrangian stretching statistics between the kinematic and saturated regimes of a nonhelically forced, zero-mean-field incompressible MHD dynamo at $\mathrm{Pm} = \nu/\eta \gg 1$, and how that change links quantitatively to the saturated energy ratio $E_b/E_k$. This open question was posed in Falkovich, Gawędzki & Vergassola (`cond-mat/0105199`, *Rev. Mod. Phys.* 73, 913, 2001), revisited in the soft-matter/polymer context by Benzi & Ching (`1810.11271`, *Annu. Rev. Condens. Matter Phys.* 9, 163, 2018), and restated as open in Rincon (`1903.07829`, *J. Plasma Phys.* 84, 205850401, 2019, Sec. 3.5).

**Shared `fam00` lineage disclosure.** The archived `PC-3134` solver `data/solve.cpp.gz` decompresses to 14,881 bytes with SHA-256 `098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`, byte-identical to the shared `fam00` pseudospectral 3D Galerkin turbulence code audited in `PC-10640` (#7319), `PC-7947` (#7332), `PC-12231` (#7333), `PC-11217` (#7342), `PC-6740` (#7347), and `PC-2729` (#7353). Our `data/solve_fixed.cpp.gz` adapts the verified 3rd-order Williamson RK3 dissipative-integral fix from `PC-11217` to the incompressible MHD + Lagrangian-stretching regime of `PC-3134`.

## 2. Solver audit and fixes (`data/solve_fixed.cpp.gz`)

### 2.1 Verified core discretization
The periodic $[0, 2\pi]^3$ incompressible MHD equations with componentwise $2/3$ dealiasing ($\max(|k_x|,|k_y|,|k_z|) \le k_{\max} = \lfloor(n-1)/3\rfloor$), solenoidal projections on $\mathbf{u}$ and $\mathbf{B}$, exact $k_z=0$ Hermitian symmetry, conservative momentum flux $-(\mathbf{u}\cdot\nabla)\mathbf{u} + (\mathbf{B}\cdot\nabla)\mathbf{B}$, induction flux $+\nabla\times(\mathbf{u}\times\mathbf{B})$, and Williamson 3-stage low-storage RK3 ($A=[0,-5/9,-153/128]$, $B=[1/3,15/16,8/15]$) are mathematically sound:
- Sign checks confirm $r_i = -\partial_j(u_i u_j - B_i B_j)$ and $r_{3+i} = -\partial_j(u_j B_i - u_i B_j) = (\nabla\times(\mathbf{u}\times\mathbf{B}))_i$.
- `selftest_output.txt` verifies ideal-MHD energy conservation scaling as $O(\Delta t^3)$ (`dE/E0 = -1.869929e-6` at $\Delta t=0.01$, `-2.347465e-7` at $\Delta t=0.005$, ratio **`7.965734`**), `herm = 1.43e-17`, `div_u = 1.84e-16`, `div_b = 3.37e-17`, and Parseval dissipation/work errors `<= 6.41e-15`.

### 2.2 Defect #1 (shared `fam00`): 1st-order forward-Euler cumulative budgets — FIXED
In `solve.cpp`, cumulative viscous, Ohmic, and drag losses (`vis`, `res`, `fric`) are updated only at `stage == 0` via forward Euler (`dt * s_0`), mismatching the 3rd-order RK3 state update. `solve_fixed.cpp.gz` integrates `vis`, `res`, `fric`, and cumulative Lorentz stretching work `int_work` with the matching Williamson RK3 coefficients, closing separate kinetic and magnetic budgets:
$$E_{\mathrm{err,kin}} = E_k(t)-E_k(0)-W_{\mathrm{in}}+\int W_{\mathrm{stretch}}\,dt + \mathcal{D}_\nu + \mathcal{D}_{\mathrm{drag}}, \qquad E_{\mathrm{err,mag}} = E_b(t)-E_b(0)-\int W_{\mathrm{stretch}}\,dt + \mathcal{D}_\eta.$$

| Test (`n`, forcing, `maxdt`) | FE `budget_error` | FE ratio | RK3 `budget_error` | RK3 ratio | Gain |
|---|---:|---:|---:|---:|---:|
| `n=32`, `eps=0`, `0.02` | `+3.1287e-4` | — | `-4.6538e-6` | — | `67.2×` |
| `n=32`, `eps=0`, `0.01` | `+1.5818e-4` | `1.978` | `-5.8162e-7` | **`8.001`** | `272.0×` |
| `n=32`, `eps=0`, `0.005` | `+7.9305e-5` | `1.995` | `-7.2636e-8` | **`8.007`** | **`1091.8×`** |
| `n=32`, `eps=0.25`, `0.02` | `-3.3350e-4` | — | `-4.5834e-4` | — | `0.73×` |
| `n=32`, `eps=0.25`, `0.01` | `-1.3434e-6` | `248.2` | `-5.0308e-5` | **`9.111`** | cancellation |
| `n=32`, `eps=0.25`, `0.005` | `-2.2535e-5` | **`0.060`** | `-6.6141e-6` | **`7.606`** | `3.41×` |
| `n=48`, `eps=0`, `0.025` | `+1.7405e-4` | — | `-2.2832e-6` | — | **`76.23×`** |

At `n = 48` (`eps = 0`), kinetic budget error drops **`661.0×`** (`+3.0571e-4` to `-4.6253e-7`), magnetic budget error drops **`72.32×`** (`-1.3167e-4` to `-1.8207e-6`), and the state trajectories are bit-for-bit identical (`|dEk| = |dEb| = 0.0`). On forced `n = 32`, forward Euler's `+O(dt)` integral error accidentally cancelled the under-resolved RK3 state error at `dt = 0.01`, jumping **16.8× worse** upon halving `dt -> 0.005`. Across the 512 original runs, `max|budget_error| = 7.202e-3`; across the 100 original resolved runs, `max|budget_error| <= 1.09e-4` (excluding under-resolved/high-Re controls `16, 34, 40, 41, 44`).

### 2.3 Defect #2 (shared `fam00`): `round(|k|)` shell-binning bias
Computing $2\nu\sum_k k^2 E_u(k)$ from `solve.cpp`'s integer-rounded `Eu_k` bins undercounts exact Parseval viscous dissipation $\varepsilon_\nu = 2\nu\sum_{\mathbf{k}} w_{\mathbf{k}} |\mathbf{k}|^2 (|\hat{\mathbf{u}}_{\mathbf{k}}|^2/2)$ because $\sum_{\mathbf{k}} \mathrm{round}(|\mathbf{k}|)^2 E_{\mathbf{k}} < \sum_{\mathbf{k}} |\mathbf{k}|^2 E_{\mathbf{k}}$ at low wavenumbers:
- Original `PC-3134` (`kf = 2.5`, 16 groups): `eps_bin_u / (dvis/dt)` lies in **`[0.95828, 0.97520]`** (`2.5%–4.2%` undercount).
- Fixed `PC-3134` (`kf = 1.5`): same-instant `eps_bin_u / eps_nu` lies in **`[0.8796, 0.9332]`** (`6.7%–12.0%` undercount); `eps_bin_b / eps_eta` lies in `[0.9636, 0.9940]`.
- In `orig_results`, kinematic `cases 0, 1` show `eps_bin_b / (dres/dt) = 1.071–1.114` because `Eb` grows exponentially inside each $\Delta t = 1.25$ interval so the end-of-interval snapshot exceeds the interval average.

### 2.4 Convention #3 (shared `fam00`): `Pi_below_forcing = -trueLow`
`Pi_below_forcing = -trueLow` measures nonlinear kinetic-energy flux *leaving* $|\mathbf{k}| < k_f - 0.6$ (`k^2 in {1,2,3}` at `kf = 2.5`). It is negative across all 16 original groups (`-0.00554` to `-0.00119`), reflecting weak upscale backscatter balancing low-$k$ drag and viscous damping.

### 2.5 PC-3134 Lagrangian upgrade: exact tangent-space FTLE & Benettin-QR solver
`solve.cpp` tracks 512 twin pairs separated by $d_0 = 10^{-4}$ grid units along $\hat{\mathbf{x}}$ using 1st-order Euler on stage 0 and trilinear velocity interpolation, which lacks divergence-freeness and introduces piecewise-constant gradient errors inside cells and kinks across faces. `selftest_output.txt` quantifies the max relative error against direct Fourier summation across 64 random points:
- `n = 24`: trilinear FD **`35.7%`** vs $4\times 4\times 4$ cubic-Lagrange exact spectral $\nabla\mathbf{u}$ `3.56%` (**`10.0×`** better)
- `n = 32`: trilinear FD **`22.2%`** vs cubic `4.87%` (**`4.56×`** better)
- `n = 48`: trilinear FD **`7.57%`** vs cubic `1.17%` (**`6.47×`** better)

`solve_fixed.cpp.gz` evolves (with RK3 matching all 3 fluid stages and exact trace removal on $\mathbf{A} = \nabla\mathbf{u}$):
1. Interval $3\times 3$ deformation gradient $\mathbf{F}_{\mathrm{int}}$ ($\dot{\mathbf{F}} = \mathbf{A}\mathbf{F}$, reset to $\mathbf{I}$ per sample) for Cauchy–Green finite-time Lyapunov exponents $\Lambda_i(\Delta t) = \frac{1}{2\Delta t}\ln \mu_i(\mathbf{F}_{\mathrm{int}}^\top \mathbf{F}_{\mathrm{int}})$;
2. Continuous Benettin-QR orthonormal frame $\mathbf{Q}\in\mathrm{SO}(3)$ (initialized isotropically) for asymptotic Lyapunov exponents $\lambda_1 \ge \lambda_2 \ge \lambda_3$ ($\sum\lambda_i = 0$ to `<= 5.17e-7` across all 100 original runs and `<= 4.41e-8` across all 60 extended runs);
3. Paired original stage-0 Euler trilinear twin pairs (`orig_tr`) on identical initial positions.

On the 9 primary resolved cases in the original archive, paired `orig_tr_mean` differs from cumulative Benettin `lyap1` by **`-2.68%` to `+7.72%`** (`case 10: -2.68%`, `case 11: -1.87%`, `case 12: +1.77%`, `case 20: +3.41%`, `case 22: +6.03%`, `case 30: +2.16%`, `case 31: -1.21%`, `case 32: +7.72%`, `case 42: +5.05%`), while missing $\lambda_2, \lambda_3$, maximal Cauchy–Green stretching $\Lambda_1$, and $\tau_\eta$ normalization. *(Note: the earlier draft cited `0.6%–2.6%`, which compared against `ben_L1_mean` including the `t = t_stat` sample rather than cumulative `lyap1`; corrected here.)*

*(Implementation note: `solve_fixed.cpp.gz` draws isotropic initial frames `Q0` from `rng` after `perturb()`, shifting subsequent stochastic kick draws relative to `solve.cpp`; identical-trajectory equality is verified on `eps = 0, n = 48`.)*

## 3. Forensic audit of the original 512-run ensemble (`orig_results_0..3.json.gz`)

All `512/512` runs finished (`failed = 0`, `reached_target = true`, `div_max <= 1.116e-15`, `max|budget_error| = 7.202e-3`). However, the resistive (Batchelor) wavenumber $k_{\eta,B} = \mathrm{Pm}^{1/2} (\varepsilon_\nu/\nu^3)^{1/4}$ is **never resolved (`0/16` groups satisfy $k_{\max}/k_{\eta,B} \ge 1.2$):**

| `case` (`n`) | `Pm` | `seedB` | `Eb/Ek` | `Re_L / Rm_L` | `k_max/k_eta` | `k_max/k_eta_b` | `tail_k2Eb` | `strW` | `q50` | `q50 tau_eta` | `gamma_early` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 (72) | 4 | `1e-4` | 0.00037 | 32.6 / 130.2 | 1.196 | 0.598 | 1.0000 | 0.0004 | 0.624 | 0.1406 | 0.320 |
| 0 (96) | 4 | `1e-4` | 0.00030 | 32.5 / 130.1 | 1.606 | 0.803 | 0.9781 | 0.0003 | 0.630 | 0.1408 | 0.308 |
| 1 (72) | 8 | `1e-4` | 0.02105 | 32.2 / 257.3 | 1.210 | 0.428 | 1.0000 | 0.0148 | 0.617 | 0.1421 | 0.478 |
| 1 (96) | 8 | `1e-4` | 0.00864 | 32.4 / 259.0 | 1.617 | 0.572 | 1.0000 | 0.0080 | 0.622 | 0.1408 | 0.428 |
| 2 (72) | 16 | `1e-4` | 0.19005 | 30.1 / 481.1 | 1.244 | 0.311 | 1.0000 | 0.0501 | 0.560 | 0.1362 | 0.729 |
| 2 (96) | 16 | `1e-4` | 0.08754 | 31.4 / 503.2 | 1.662 | 0.415 | 1.0000 | 0.0381 | 0.585 | 0.1396 | 0.579 |
| 3 (72) | 32 | `1e-4` | 0.33744 | 28.3 / 904.6 | 1.230 | 0.217 | 1.0000 | 0.0408 | 0.553 | 0.1316 | 0.976 |
| 3 (96) | 32 | `1e-4` | 0.26803 | 29.2 / 933.3 | 1.674 | 0.296 | 1.0000 | 0.0520 | 0.543 | 0.1316 | 0.816 |
| 4 (72) | 4 | `0.15` | 0.30582 | 27.5 / 110.1 | 1.363 | 0.682 | 0.9484 | 0.1029 | 0.448 | 0.1310 | — |
| 4 (96) | 4 | `0.15` | 0.30655 | 27.4 / 109.8 | 1.861 | 0.931 | 0.5278 | 0.1101 | 0.441 | 0.1325 | — |
| 5 (72) | 8 | `0.15` | 0.42966 | 26.0 / 208.4 | 1.331 | 0.470 | 1.0000 | 0.0890 | 0.447 | 0.1246 | — |
| 5 (96) | 8 | `0.15` | 0.46097 | 25.5 / 204.1 | 1.848 | 0.654 | 0.9244 | 0.1071 | 0.406 | 0.1201 | — |
| 6 (72) | 16 | `0.15` | 0.52893 | 25.1 / 402.4 | 1.277 | 0.319 | 1.0000 | 0.0630 | 0.467 | 0.1198 | — |
| 6 (96) | 16 | `0.15` | 0.57636 | 24.5 / 392.3 | 1.776 | 0.444 | 1.0000 | 0.0844 | 0.410 | 0.1120 | — |
| 7 (72) | 32 | `0.15` | 0.58703 | 24.7 / 790.6 | 1.237 | 0.219 | 1.0000 | 0.0376 | 0.491 | 0.1181 | — |
| 7 (96) | 32 | `0.15` | 0.66048 | 24.0 / 766.5 | 1.702 | 0.301 | 1.0000 | 0.0554 | 0.434 | 0.1090 | — |

Three major artifacts compromise quantitative inference from the original archive:
1. **Resistive truncation inflates kinematic growth rates:** Chopping off resistive modes above $k_{\max}$ weakens Ohmic damping and inflates `gamma_early` at `n = 72` relative to `n = 96` by **`+11.7%` (`Pm=8`), `+25.9%` (`Pm=16`), and `+19.5%` (`Pm=32`)**, while `seedB = 1e-4` runs at `Pm = 4, 8` remain unsaturated at `t = 35` (`0/32` reach `Eb > 0.05`).
2. **Resistive truncation collapses Ohmic dissipation and creates a spurious `q50(Pm)` turnaround:** At fixed `k_max`, lowering $\eta$ by $8\times$ (`Pm = 4 -> 32`) caps $k_b \le k_{\max}$ and forces $\varepsilon_\eta \approx \mathrm{strW}$ down from `0.110 -> 0.055` (`n = 96`) and `0.103 -> 0.038` (`n = 72`), diverting power back into $\varepsilon_u$ so raw `q50` falsely rises at `n = 72` (`0.448 -> 0.491`).
3. **Strong grid sensitivity:** Between `n = 72` and `n = 96`, `strW` shifts by `+20.2%`, `+33.9%`, `+47.4%` and `q50` drops `-9.2%`, `-12.1%`, `-11.5%` in `cases 5–7`. *(For completeness, in the original under-resolved `seedB = 0.15` `cases 4–7` over `t = [18.75, 35.00]`, window-half `Eb/Ek` drift was `+6.31%` at `case 4, n=72` and `-1.28%` to `+2.02%` across the remaining 7 groups.)*

## 4. Original 100-run DNS-resolved ensemble & Revision-1 stationarity audit

### 4.1 Ensemble design and invariants
The original 100 `solve_fixed.cpp.gz` runs (`failed = 0`, `reached_target = 100/100`) span:
- **Series A (`kf = 1.5, drag = 0.0, eps = 0.12, nu = 0.030`):** `Pm = 1, 2, 4` (`n = 64`, 8 non-kinematic + 4 kinematic each; `T = 20, t_stat = 6`), `Pm = 4, 8` (`n = 96`, 4 + 4 each; `T = 14, t_stat = 4`), and under-resolved `n = 48` `Pm = 4` (`case 16`).
- **Series B (`kf = 1.5, drag = 0.0, eps = 0.12, nu = 0.045`):** `Pm = 4, 8` (`n = 64`, `T = 18, t_stat = 6`), `Pm = 16` (`n = 96`, `T = 14, t_stat = 4`, `k_max/k_eta_b = 1.44`, `tail_k2Eb = 0.0535`), paired kinematic controls, and under-resolved `n = 48` `Pm = 16` (`case 34`, `k_max/k_eta_b = 0.69`).
- **Series C:** Higher-$\mathrm{Re}_L$ `Pm = 4` (`nu = 0.020, n = 96, T = 14, t_stat = 4, k_max/k_eta_b = 1.63`, plus `n = 48` `case 44`), and original `PC-3134` `case 4/0` parameters (`nu = 0.012, kf = 2.5, drag = 0.2, eps = 0.25, n = 96`, `k_max/k_eta_b = 0.89`, kinematic `gamma = +0.3140 ± 0.0169`).

Verified invariants across all 100 runs: `max_herm_err = 1.43e-16`, `max_div_u = 7.77e-16`, `max_div_b = 2.55e-16`, `max_parseval_u = 2.46e-13`, `max_parseval_b = 8.62e-14`, `max_parseval_work = 8.49e-14`, `max|sum_k TL_k + work_x| = 0.00`, `max|zeta_{B,w} - work_x/(2Eb)| = 1.14e-13`, `max|lambda_1+lambda_2+lambda_3| = 5.17e-7`, `max_detF_err = 9.19e-4`, resolved `max|budget_error| = 1.09e-4`.

### 4.2 Kinematic growth rates (subcritical `Pm = 1` check)
Fitting $\ln E_b(t)$ linearly across the averaging window of each paired kinematic control (`seedB = 1e-6`) reveals that `case 13` (`Pm = 1, nu = 0.030, Rm_L = 30.2`) is **subcritical**:

| Kin case (`n`) | `Pm` | `nu` | `kf` | `Rm_L` | `gamma_Eb` (mean ± SE) | Neg / tot | `zeta_{B,w}/lambda_1` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 13 (64) | 1 | 0.030 | 1.5 | 30.2 | **`-0.0576 ± 0.0178`** | **4/4** | 1.4275 |
| 14 (64) | 2 | 0.030 | 1.5 | 60.4 | `+0.0386 ± 0.0206` | 1/4 | 1.4404 |
| 15 (64) | 4 | 0.030 | 1.5 | 120.8 | `+0.1141 ± 0.0189` | 0/4 | 1.4536 |
| 35 (64) | 4 | 0.045 | 1.5 | 78.2 | `+0.0848 ± 0.0107` | 0/4 | 1.5419 |
| 21 (96) | 4 | 0.030 | 1.5 | 121.3 | `+0.1310 ± 0.0200` | 0/4 | 1.4914 |
| 43 (96) | 4 | 0.020 | 1.5 | 181.9 | `+0.1925 ± 0.0165` | 0/4 | 1.5171 |
| 23 (96) | 8 | 0.030 | 1.5 | 242.6 | `+0.2041 ± 0.0206` | 0/4 | 1.5031 |
| 33 (96) | 16 | 0.045 | 1.5 | 311.1 | `+0.2187 ± 0.0175` | 0/4 | 1.4957 |
| 41 (96) | 4 | 0.012 | 2.5 | 181.0 | `+0.3140 ± 0.0169` | 0/4 | 1.5056 |

*(In `case 14`, `Pm = 2, nu = 0.030`, one of four realizations is slightly negative, indicating the dynamo is only weakly supercritical near `Rm_L ≈ 60`.)*

### 4.3 Stationarity audit of the 9 primary non-kinematic cases (original archive)
In the original 100-run archive, **`Eb/Ek` declines between the first and second halves of the averaging window in `43/48` runs** across the 9 primary non-kinematic cases, and `Eb` itself has a statistically significant negative drift ($t$-statistic `-2.41` to `-23.69`) in 8 of the 9 cases (all except `case 32`, which spans only `t = [4, 14]` across 4 runs with `±8.66%` SE on drift). Consequently, **none of these 9 archived windows can be labeled saturated or steady-state**.

| Case (`n`) | `Pm` | `nu` | `Rm_L` | `t` window | `dec/tot` | `h1 → h2` | `d_grp` | `d_run ± SE` (min, max) | `Eb` drift `t` | Label (original archive) |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---|
| 10 (64) | 1 | 0.030 | 28.9 | `[6, 20]` | 8/8 | 0.079 → 0.039 | `-50.32%` | `-50.72% ± 7.34%` (`-75.3, -18.5`) | `-6.38` | subcritical decaying |
| 11 (64) | 2 | 0.030 | 54.5 | `[6, 20]` | 7/8 | 0.193 → 0.141 | `-26.89%` | `-27.24% ± 8.07%` (`-53.7, +7.8`) | `-3.53` | transient decaying |
| 12 (64) | 4 | 0.030 | 101.4 | `[6, 20]` | 8/8 | 0.355 → 0.276 | `-22.34%` | `-21.58% ± 4.05%` (`-39.8, -0.8`) | `-6.57` | transient decaying |
| 30 (64) | 4 | 0.045 | 68.1 | `[6, 18]` | 4/4 | 0.324 → 0.245 | `-24.25%` | `-24.75% ± 8.92%` (`-44.0, -1.2`) | `-2.41` | transient decaying |
| 20 (96) | 4 | 0.030 | 100.8 | `[4, 14]` | 4/4 | 0.410 → 0.317 | `-22.79%` | `-22.64% ± 4.94%` (`-34.1, -10.9`) | `-23.69` | transient decaying |
| 42 (96) | 4 | 0.020 | 151.7 | `[4, 14]` | 3/4 | 0.452 → 0.385 | `-14.85%` | `-13.56% ± 6.16%` (`-27.9, +1.6`) | `-4.02` | transient decaying |
| 31 (64) | 8 | 0.045 | 125.5 | `[6, 18]` | 4/4 | 0.526 → 0.444 | `-15.58%` | `-15.63% ± 3.34%` (`-23.4, -8.2`) | `-12.58` | transient decaying |
| 22 (96) | 8 | 0.030 | 190.3 | `[4, 14]` | 3/4 | 0.601 → 0.536 | `-10.77%` | `-9.99% ± 6.44%` (`-24.7, +4.7`) | `-2.67` | transient decaying |
| 32 (96) | 16 | 0.045 | 240.7 | `[4, 14]` | 2/4 | 0.754 → 0.748 | `-0.85%` | `+1.30% ± 8.66%` (`-13.8, +24.7`) | `+0.14` | unverified (`T=14`, 4 reps) |

### 4.4 Exact non-stationary magnetic energy balance & all-9 consistency check
In general (without assuming stationarity), exact incompressible MHD induction gives
$$\frac{dE_b}{dt} = W_{\mathrm{stretch}} - \varepsilon_\eta = 2\zeta_{B,w} E_b - \varepsilon_\eta \quad\Longrightarrow\quad \frac{E_b}{E_k} = \frac{\varepsilon_\eta + dE_b/dt}{2 E_k \zeta_{B,w}} = \frac{\varepsilon_\eta}{2 E_k \lambda_1}\left(\frac{\lambda_1}{\zeta_{B,w}}\right)\left(1 + \frac{dE_b/dt}{\varepsilon_\eta}\right).$$
Therefore, evaluating $\varepsilon_\eta / (2 E_k \lambda_1)$ from numerically **measured** $\varepsilon_\eta$, $E_k$, and $\lambda_1$ is strictly a **consistency check** of two joint assumptions — stationarity ($dE_b/dt = 0$, i.e., $W_{\mathrm{stretch}}/\varepsilon_\eta = 1$) and $\zeta_{B,w}/\lambda_1 = 1$ — **not** a prediction of $E_b/E_k$.

Moreover, `solve_fixed.cpp` resets cumulative `t_ben_cum` at `t = t_stat`, so `lyap_mean[0]` integrates over `[t_stat, t_end]`, whose sample endpoints are `t > t_stat` (excluding the `t = t_stat` snapshot). Below we report **all 9 primary cases** for both the original `t >= t_stat` window (matching `summary.json["fixed_ensemble"]`) and the matched-endpoint `t > t_stat` window:

| Case (`n`) | `Pm` | `nu` | `Eb/Ek` (`t>=t_stat`) | `ee/(2Ek*l1)` (`err%`, `t>=t_stat`) | `ee/(2Ek*zBw)` (`err%`) | `zBw/l1` (`t>=t_stat`) | Matched `t>t_stat`: `W/ee` | `zBw/l1` (`t>t_stat`) | `ee/(2Ek*l1)` `err%` (`t>t_stat`) | `ee/(2Ek*zBw)` `err%` (`t>t_stat`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 (64) | 1 | 0.030 | 0.0591 | 0.0826 (`+39.95%`) | 0.0610 (`+3.26%`) | 1.3594 ± 0.0221 | 0.903 | 1.3803 | `+44.44%` | `+5.34%` |
| 11 (64) | 2 | 0.030 | 0.1674 | 0.2098 (`+25.35%`) | 0.1713 (`+2.31%`) | 1.2316 ± 0.0169 | 0.941 | 1.2430 | `+27.39%` | `+3.33%` |
| 12 (64) | 4 | 0.030 | 0.3152 | 0.3661 (`+16.15%`) | 0.3357 (`+6.51%`) | 1.1009 ± 0.0272 | 0.927 | 1.1068 | `+17.51%` | `+7.41%` |
| 30 (64) | 4 | 0.045 | 0.2790 | 0.3439 (`+23.27%`) | 0.2884 (`+3.38%`) | 1.1932 ± 0.0283 | 0.931 | 1.2003 | `+25.45%` | `+4.56%` |
| 20 (96) | 4 | 0.030 | 0.3636 | 0.3988 (`+9.68%`) | 0.3797 (`+4.43%`) | 1.0524 ± 0.0249 | 0.927 | 1.0490 | `+10.93%` | `+5.83%` |
| 42 (96) | 4 | 0.020 | 0.4189 | 0.4410 (`+5.28%`) | 0.4228 (`+0.93%`) | 1.0451 ± 0.0171 | 0.964 | 1.0338 | `+6.61%` | `+3.15%` |
| 31 (64) | 8 | 0.045 | 0.4791 | 0.5149 (`+7.47%`) | 0.5090 (`+6.25%`) | 1.0173 ± 0.0259 | 0.937 | 1.0198 | `+8.73%` | `+7.19%` |
| 22 (96) | 8 | 0.030 | 0.5688 | 0.5632 (`-0.99%`) | 0.5639 (`-0.86%`) | 1.0054 ± 0.0206 | 0.973 | 0.9858 | `+0.41%` | `+2.38%` |
| 32 (96) | 16 | 0.045 | 0.7512 | 0.7321 (`-2.54%`) | 0.7337 (`-2.34%`) | 0.9987 ± 0.0267 | 0.959 | 0.9511 | `-0.78%` | `+4.23%` |

Note the revealing cancellation in `case 32` (`Pm = 16, n = 96`) on the matched `t > 4` window: `W/eps_eta = 0.959` (so $\varepsilon_\eta / (2 E_k \zeta_{B,w})$ **overestimates** $E_b/E_k$ by `+4.23%`), while $\zeta_{B,w}/\lambda_1 = 0.9511$ (**not** `0.9987`, because the `t = 4` snapshot was still climbing with `W/eps_eta = 1.403` and `zBw/ben_L1 = 0.906` relative to the post-`t=4` deceleration), so the two opposite ~4–5% offsets cancel to `-0.78%`. We therefore present $\zeta_{B,w}/\lambda_1 \approx 1$ strictly as an empirical observation in the two highest-`Rm_L` short-window runs (`case 22`, `case 32`) — **not** as an established monotonic limit.

### 4.5 Exact dimensionless stretching-rate decomposition (paired kinematic vs short-window non-kinematic)
Using the symmetric strain tensor $S_{ij} = \frac{1}{2}(\partial_j u_i + \partial_i u_j)$ with eigenvalues $s_1 \ge s_2 \ge s_3$ and eigenvectors $\mathbf{e}_i$, multiplying by $\tau_\eta = \sqrt{\nu/\varepsilon_\nu}$ yields the exact dimensionless identity
$$\zeta_{B,w}\tau_\eta \equiv \frac{\langle \mathbf{B}\cdot\mathbf{S}\cdot\mathbf{B}\rangle}{\langle B^2\rangle}\,\tau_\eta = \frac{W_{\mathrm{stretch}}\tau_\eta}{2 E_b} = \sum_{i=1}^3 \bigl\langle (s_i\tau_\eta)\,(\hat{\mathbf{b}}\cdot\mathbf{e}_i)^2 \bigr\rangle_B.$$
In kinematic runs (`cases 13, 35, 21, 43, 33`), $\lambda_1 : \lambda_2 : \lambda_3 \approx 1 : (0.19\text{--}0.23) : (-1.19\text{ to }-1.23)$ (`0.246` on `kf = 2.5` `case 41`) with $\lambda_1 \tau_\eta = 0.135\text{--}0.156$, consistent with isotropic turbulence benchmarks (Girimaji & Pope 1990; Bec et al. 2006; Johnson & Meneveau 2015).

Comparing paired kinematic vs original short-window non-kinematic runs separates **two** distinct (non-overlapping) effects — *removing* raw $\langle s_1\rangle_B$ reduction as a separate mechanism because $s_1$ scales as $\tau_\eta^{-1}$ and therefore duplicates $\tau_\eta$ lengthening:
1. **Power diversion ($\tau_\eta$ lengthening):** Ohmic dissipation absorbs $f_{\mathrm{ohm}} = 33.5\%\text{--}49.5\%$ across the five paired groups (`16.6%–49.5%` including `cases 10–12`), lengthening $\tau_\eta = \sqrt{\nu/\varepsilon_\nu}$ by **`+20.2%` to `+32.3%`**. At `Pm = 16, n = 96` (`case 33 → 32`), raw $\lambda_1$ drops `-40.9%` (`0.2606 → 0.1541`), whereas $\lambda_1\tau_\eta$ drops `-24.5%` (`0.1561 → 0.1178`). Once multiplied by $\tau_\eta$, the previously cited `-17.6%` to `-23.3%` drop in raw $\langle s_1\rangle_B$ disappears: **$\langle s_1\rangle_B\tau_\eta$ shifts by only `-1.14%` to `+5.56%`** (and volume-weighted $\langle s_1\rangle_{\mathrm{vol}}\tau_\eta$ rises `+2.83%` to `+5.99%`), actually slightly opposing the stretching reduction in four of the five groups.
2. **Dimensionless quenching dominated by field-strain de-alignment (with secondary $\langle s_2\rangle_B\tau_\eta$ flattening):** Across the five paired groups, $\zeta_{B,w}\tau_\eta$ drops **`2.03×–5.24×`** more strongly than $\lambda_1\tau_\eta$: `-49.7%` vs `-24.5%` (`2.03×`, `Pm = 16`), `-45.1%` vs `-18.2%` (`2.48×`, `Pm = 8`), `-41.5%` vs `-15.6%` (`2.67×`, `Pm = 4, nu = 0.020`), `-35.2%` vs `-8.5%` (`4.16×`, `Pm = 4, nu = 0.030`), and `-26.5%` vs `-5.0%` (`5.24×`, `Pm = 4, nu = 0.045`). Approximating $\zeta_{B,w}\tau_\eta$ by its mean-field product $\sum_{i=1}^3 \langle s_i\tau_\eta\rangle_B \langle(\hat{\mathbf{b}}\cdot\mathbf{e}_i)^2\rangle_B$ captures the drop closely (with a small positive pointwise covariance residual dropping from `+0.0136..+0.0193` to `+0.0065..+0.0155`). Symmetric Shapley decomposition of that mean-field change attributes **`85.8%–96.9%` to field-strain de-alignment** ($\langle(\hat{\mathbf{b}}\cdot\mathbf{e}_1)^2\rangle_B$ down `-11.7%` to `-21.9%`, $\langle(\hat{\mathbf{b}}\cdot\mathbf{e}_3)^2\rangle_B$ up `+45.8%` to `+97.9%`) and **`3.1%–14.2%` to normalized strain eigenvalues**, arising from the reduction in intermediate strain $\langle s_2\rangle_B\tau_\eta$ (`-25.5%` to `-49.5%`, shifting the strain toward uniaxial form) rather than peak strain $\langle s_1\rangle_B\tau_\eta$.

| Pair (`n`) | `Pm` | `nu` | `f_ohm` | $\Delta\tau_\eta$ | $\Delta\langle s_1\rangle_B$ (raw) | $\langle s_1\rangle_B\tau_\eta$ ($\Delta\%$) | $\Delta(\langle s_2\rangle_B\tau_\eta)$ | $\langle(\hat{\mathbf{b}}\cdot\mathbf{e}_1)^2\rangle_B$ | $\langle(\hat{\mathbf{b}}\cdot\mathbf{e}_3)^2\rangle_B$ | $\Delta(\lambda_1\tau_\eta)$ | $\Delta(\zeta_{B,w}\tau_\eta)$ | Mean-field prod (`cov_res`) | Shapley: align / norm $s_i$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `35→30` (`64`) | 4 | 0.045 | 33.5% | `+20.2%` | `-17.7%` | `0.4294→0.4245` (`-1.14%`) | `-25.5%` | `0.545→0.481` (`-11.7%`) | `0.103→0.150` (`+45.8%`) | `-5.0%` | `-26.5%` | `-27.1%` (`+0.0193→+0.0155`) | `85.8%` / `14.2%` |
| `21→20` (`96`) | 4 | 0.030 | 42.8% | `+24.6%` | `-19.1%` | `0.4237→0.4283` (`+1.09%`) | `-30.8%` | `0.513→0.438` (`-14.6%`) | `0.103→0.168` (`+62.7%`) | `-8.5%` | `-35.2%` | `-35.1%` (`+0.0161→+0.0102`) | `89.8%` / `10.2%` |
| `43→42` (`96`) | 4 | 0.020 | 49.5% | `+32.3%` | `-23.3%` | `0.4253→0.4339` (`+2.02%`) | `-35.5%` | `0.479→0.411` (`-14.2%`) | `0.103→0.181` (`+76.4%`) | `-15.6%` | `-41.5%` | `-40.8%` (`+0.0136→+0.0065`) | `89.0%` / `11.0%` |
| `23→22` (`96`) | 8 | 0.030 | 46.0% | `+27.9%` | `-19.3%` | `0.4254→0.4406` (`+3.58%`) | `-44.1%` | `0.513→0.421` (`-17.8%`) | `0.102→0.189` (`+84.8%`) | `-18.2%` | `-45.1%` | `-44.3%` (`+0.0161→+0.0071`) | `91.9%` / `8.1%` |
| `33→32` (`96`) | 16 | 0.045 | 41.3% | `+27.7%` | `-17.6%` | `0.4232→0.4467` (`+5.56%`) | `-49.5%` | `0.544→0.425` (`-21.9%`) | `0.101→0.199` (`+97.9%`) | `-24.5%` | `-49.7%` | `-48.6%` (`+0.0185→+0.0071`) | `96.9%` / `3.1%` |

Folded-sheet anisotropy $k_\perp/k_\parallel$ increases from `2.91` (`Pm=1`) to `5.13` (`Pm=16`, `corr(|B|, kappa) = -0.235` to `-0.319`), but matches kinematic controls (`2.96–5.27`), showing it reflects Batchelor scale separation rather than Lorentz-force enhancement. Under-resolving `Pm = 16` at `n = 48` (`case 34`, `k_max/k_eta_b = 0.69`) suppresses `Eb/Ek` (`0.684` vs `0.751`, `-8.9%`), lowers $k_\perp/k_\parallel$ (`3.28` vs `5.13`), depresses `zBw/l1` to `0.865`, and inflates cutoff Lorentz recoil `TL_high` by **`11.8×`** (`+0.01033` vs `+0.00088`). In `case 32`, `TL_mid = +0.0198` equals `25.8%` of `|TL_low| = 0.0769` while `TL_high = +0.0009`. *(As Section 5.3 quantifies, relaxation in the extended runs is non-proportional across these observables rather than scaling uniformly with $E_b/E_k$.)*

### 4.6 Equal-$t/\tau_\eta$ finite-time Lyapunov exponent (FTLE) statistics (`84` new matched runs)
In the archived `resolved_*` runs, diagnostics use a fixed output interval $\Delta t = 2.0$, which corresponds to **`3.32–4.84 τ_η`** in the kinematic runs (`cases 13, 35, 21, 43, 33`) but only **`2.62–3.65 τ_η`** in the magnetised runs. Because the Cauchy–Green FTLE $\Lambda_1(\Delta t)$ decreases monotonically toward $\lambda_1$ with increasing $\Delta t/\tau_\eta$, unmatched $\Delta t = 2.0$ comparisons falsely show $\Lambda_1\tau_\eta$ *increasing* by `+1.3%` to `+10.0%` (`case 42: +10.0%`, `case 32: +9.4%`).

To compare at **equal $t/\tau_\eta$**, we executed **84 new rescaled-interval kinematic simulations** with unmodified `data/solve_fixed.cpp.gz` (`failed = 0`, `unreached = 0`, `ntrac = 256`, `orig_tr = 0`; `visc_cfl = 1.0` for `n = 64` and `221, 223, 224, 243, 244`, `visc_cfl = 1.5` for `233, 234`):
- **`data/ftle_matched_n64.json.gz` (56 runs, `reps = 8`):** `nu = 0.030` (`cases 216, 215, 214, 213`, $\Delta t = 1.35, 1.55, 1.66, 1.83$) and `nu = 0.045` (`cases 236, 235, 237`, $\Delta t = 1.60, 1.67, 1.83$).
- **`data/ftle_matched_n96_a.json.gz` (20 runs, `reps = 4`):** `nu = 0.030` (`cases 224, 223, 221`, $\Delta t = 1.32, 1.55, 1.60$) and `nu = 0.020` (`cases 244, 243`, $\Delta t = 1.25, 1.51$).
- **`data/ftle_matched_n96_b.json.gz` (8 runs, `reps = 4`):** `nu = 0.045` (`cases 233, 234`, $\Delta t = 1.57, 1.80$).

Verified invariants across all 84 runs: `max_herm_err = 1.12e-16`, `max_div_u = 7.26e-16`, `max_div_b = 2.24e-21`, `max_parseval_u = 3.06e-13`, `max_parseval_b = 8.72e-14`, `max_parseval_work = 3.77e-18`, `max|sum(lyap)| = 1.06e-7`, `max_zeta_err = 2.33e-13`, `max_detF_err = 8.42e-5`, `max|budget_error| = 1.15e-5`. Combined with the 5 archived $\Delta t = 2.0$ kinematic baselines, the 19 kinematic group means collapse onto tight curves in $\ln(\Delta t/\tau_\eta)$: $\Lambda_1\tau_\eta = 0.4243 - 0.0939\ln(\Delta t/\tau_\eta)$ (`RMSE = 0.0023`), $\sigma(\Lambda_1)\tau_\eta = 0.1325 - 0.0240\ln(\Delta t/\tau_\eta)$ (`RMSE = 0.0008`), $\Lambda_2\tau_\eta = 0.0971 - 0.0263\ln(\Delta t/\tau_\eta)$ (`RMSE = 0.0013`), $\Lambda_3\tau_\eta = -0.5214 + 0.1202\ln(\Delta t/\tau_\eta)$ (`RMSE = 0.0021`), and `cramer_L1 * tau_eta = 0.4293 - 0.0823 ln(Δt/τ_η)` (`RMSE = 0.0021`). Same-`(n, nu)` interpolation sensitivity `|v_lin - v_log|` is at most `0.00033` across all cases.

**Archived primary 9 cases vs equal-$t/\tau_\eta$ kinematic baseline** (`†` denotes `case 32` at `2.62`, extrapolated `0.05` below `c233` at `2.67`; `±` is realization SE):

| Case (`n`) | `Pm` | `nu` | `Δt/τ_η` (`kin→mag`) | Unmatched $\Lambda_1$ | $\Lambda_1\tau_\eta$ mag | $\Lambda_1\tau_\eta$ kin itp (`Δ%`) | Direct kin (`case`, `Δt/τ_η`, `Δ%`) | $\sigma(\Lambda_1)\tau_\eta$ mag | $\sigma(\Lambda_1)\tau_\eta$ kin itp (`Δ%`) | `q50` / `IQR` `Δ%` | $\Lambda_2\tau_\eta$ mag vs itp (`Δ%`) | $\Lambda_3\tau_\eta$ `Δ%` | $s_{2,\mathrm{vol}}\tau_\eta$ `Δ%` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10` (`64`) | 1 | 0.030 | `4.00→3.65` | `+1.3%` | `0.3018±0.0020` | `0.3044±0.0016` (`-0.8%`) | `0.3048` (`c213`, `3.63`, `-1.0%`) | `0.1010±0.0010` | `0.1017±0.0008` (`-0.7%`) | `-0.8%` / `+0.3%` | `0.0617` vs `0.0628` (`-1.7%`) | `-1.0%` | `-3.6%` |
| `11` (`64`) | 2 | 0.030 | `4.00→3.32` | `+4.7%` | `0.3117±0.0020` | `0.3121±0.0016` (`-0.1%`) | `0.3124` (`c214`, `3.31`, `-0.2%`) | `0.1032±0.0006` | `0.1041±0.0009` (`-0.8%`) | `+0.2%` / `+1.9%` | `0.0608` vs `0.0648` (`-6.1%`) | `-1.1%` | `-7.4%` |
| `12` (`64`) | 4 | 0.030 | `4.00→3.10` | `+7.6%` | `0.3205±0.0023` | `0.3184±0.0012` (`+0.6%`) | `0.3191` (`c215`, `3.07`, `+0.4%`) | `0.1048±0.0010` | `0.1069±0.0009` (`-2.0%`) | `+1.1%` / `-0.7%` | `0.0553` vs `0.0676` (`-18.2%`) | `-2.7%` | `-18.5%` |
| `30` (`64`) | 4 | 0.045 | `3.32→2.76` | `+5.8%` | `0.3317±0.0024` | `0.3302±0.0017` (`+0.4%`) | `0.3307` (`c235`, `2.75`, `+0.3%`) | `0.1062±0.0010` | `0.1079±0.0013` (`-1.6%`) | `+0.1%` / `+0.5%` | `0.0597` vs `0.0684` (`-12.8%`) | `-1.8%` | `-14.5%` |
| `31` (`64`) | 8 | 0.045 | `3.32→2.65` | `+7.8%` | `0.3382±0.0037` | `0.3337±0.0017` (`+1.3%`) | `0.3349` (`c236`, `2.61`, `+1.0%`) | `0.1090±0.0012` | `0.1083±0.0012` (`+0.7%`) | `+1.8%` / `+2.8%` | `0.0530` vs `0.0703` (`-24.6%`) | `-3.2%` | `-28.0%` |
| `20` (`96`) | 4 | 0.030 | `3.95→3.16` | `+8.2%` | `0.3192±0.0036` | `0.3149±0.0021` (`+1.4%`) | `0.3118` (`c221`, `3.33`, `+2.4%`) | `0.1026±0.0015` | `0.1048±0.0018` (`-2.1%`) | `+2.4%` / `-0.7%` | `0.0590` vs `0.0697` (`-15.2%`) | `-1.6%` | `-19.1%` |
| `42` (`96`) | 4 | 0.020 | `4.84→3.64` | `+10.0%` | `0.3020±0.0031` | `0.2987±0.0029` (`+1.1%`) | `0.2946` (`c243`, `3.81`, `+2.5%`) | `0.0974±0.0014` | `0.1011±0.0010` (`-3.7%`) | `+1.9%` / `-1.7%` | `0.0512` vs `0.0640` (`-19.9%`) | `-2.6%` | `-21.3%` |
| `22` (`96`) | 8 | 0.030 | `3.95→3.08` | `+9.3%` | `0.3225±0.0038` | `0.3169±0.0021` (`+1.8%`) | `0.3130` (`c223`, `3.24`, `+3.0%`) | `0.1030±0.0007` | `0.1055±0.0018` (`-2.3%`) | `+3.5%` / `-3.2%` | `0.0511` vs `0.0699` (`-26.9%`) | `-3.4%` | `-30.4%` |
| `32` (`96`) | 16 | 0.045 | `3.36→2.62`† | `+9.4%` | `0.3421±0.0009` | `0.3358±0.0021` (`+1.9%`) | `0.3340` (`c233`, `2.67`, `+2.4%`) | `0.1091±0.0006` | `0.1089±0.0018` (`+0.1%`) | `+2.7%` / `-2.8%` | `0.0459` vs `0.0730` (`-37.2%`) | `-5.1%` | `-38.5%` |

*(Extended late windows follow the same pattern: $\Lambda_1\tau_\eta$ sits within `+0.3%` to `+2.5%` of kinematic, $\sigma(\Lambda_1)\tau_\eta$ within `-2.2%` to `+0.3%`, and $\Lambda_2\tau_\eta$ drops `-3.1%` to `-28.7%`: `c10: -3.1%`, `c11: -4.1%`, `c12: -7.8%`, `c30: -8.9%`, `c31: -23.1%`, `c20: -18.2%`, `c42: -19.0%`, `c22: -28.7%`.)*

**Key contrast across timescales (`2.6–3.6 τ_η` Cauchy–Green FTLE vs `13–24 τ_η` cumulative Benettin-QR):**
- On the short `2.6–3.6 τ_η` interval, Lorentz back-reaction leaves the largest FTLE mean ($\Lambda_1\tau_\eta$: `-0.8%` to `+1.9%`), width ($\sigma(\Lambda_1)\tau_\eta$: `-3.7%` to `+0.7%`), median `q50` (`-0.8%` to `+3.5%`), `IQR` (`-3.2%` to `+2.8%`), and Cramér exponent (`cramer_L1*τ_η`: `-0.9%` to `+1.7%`) nearly indistinguishable from the kinematic baseline (with the slight `+1.1%` to `+1.9%` edge on `n = 96` echoing the `+2.8%` to `+6.0%` rise in $\langle s_1\rangle_{\mathrm{vol}}\tau_\eta$). Instead, the dominant short-time FTLE modification is a **collapse of the intermediate exponent $\Lambda_2\tau_\eta$ (`-12.8%` to `-37.2%`)**, closely matching the suppression of volume-weighted intermediate strain $s_{2,\mathrm{vol}}\tau_\eta$ (`-14.5%` to `-38.5%`), while $|\Lambda_3|\tau_\eta$ drops modestly (`-1.0%` to `-5.1%`).
- Strong suppression of the *largest* exponent emerges only over longer Lagrangian integration windows (`13–24 τ_η`, continuous Benettin-QR): `c35→c30` (`19.8→16.5 τ_η`): $\lambda_1\tau_\eta$ `-5.0%`, $\sigma_1\sqrt{T/\tau_\eta}$ `-2.0%` ($D_{\mathrm{cum}} = \sigma_1^2 T\tau_\eta$: `-3.7%`); `c21→c20` (`19.6→15.8 τ_η`): `-8.5%`, `-6.6%` (`-12.8%`); `c43→c42` (`24.0→18.2 τ_η`): `-15.6%`, `-7.3%` (`-14.1%`); `c23→c22` (`19.6→15.4 τ_η`): `-18.2%`, `-7.2%` (`-13.9%`); `c33→c32` (`16.7→13.1 τ_η`): `-24.5%`, `-3.9%` (`-7.8%`).

## 5. Revision-1 extended stationarity & weak-seed bracket runs (60 new runs)

To test whether the archived `t = [4, 14]` / `[6, 20]` runs had reached stationarity, we ran 60 additional simulations with the byte-identical `solve_fixed.cpp.gz` binary on HPC CPU nodes (`default visc_cfl = 1.0, cfl = 0.6`; `failed = 0`, `unreached = 0`):
- **`data/ext_n64.json.gz` (48 runs, `T = 46, nsamp = 23, t_stat = 20`):** extends `cases 10, 11, 12` (`reps = 8`) and `30, 31` (`reps = 4`) from `seedB = 0.3`, plus weak-seed `seedB = 0.03` controls (`111, 112, 130, 131`, `reps = 4` each) approaching from below.
- **`data/ext_n96_a.json.gz` (8 runs, `T = 26, nsamp = 13, t_stat = 10`):** extends `cases 20, 22` (`reps = 4` each).
- **`data/ext_n96_c.json.gz` (4 runs, `T = 26, nsamp = 13, t_stat = 10`):** extends `case 42` (`reps = 4`).

`case 10` rep 0 matches `resolved_n64.json.gz` **bit-for-bit** through `t = 20`. Cases `30, 31, 20, 22, 42` take smaller viscous timesteps at `visc_cfl = 1.0` than the archived runs (which ran at larger effective `visc_cfl`), serving as independent realizations of the same PDE and forcing parameters. `case 32` (`Pm = 16, n = 96`) exceeded the 30-min `debug` walltime at `visc_cfl = 1.0` (and a queued `shared` job was cancelled to avoid an indefinite queue wait), so `case 32` remains **unverified beyond `t = 14`**.

All 60 extended runs satisfy: `herm <= 1.37e-16`, `div_u <= 8.56e-16`, `div_b <= 3.27e-16`, `parseval_u <= 9.59e-14`, `parseval_b <= 6.68e-14`, `parseval_work <= 1.12e-13`, `max|sum_k TL_k + work_x| = 0.00`, `max|lambda_1+lambda_2+lambda_3| <= 4.41e-8`, `zeta_id_err <= 5.19e-14`, `detF <= 1.25e-4`, `max|budget_error| <= 2.14e-4` (`n=64, T=46`, `case 31 rep 1`) and `<= 7.80e-5` (`n=96, T=26`).

### 5.1 Late-window results (`t >= 30` for `n = 64`; `t >= 16` for `n = 96`)
Here `lyap1` is evaluated from `ben_mean[0]` averaged over the same late window so `zeta_{B,w}` and `lambda_1` share identical time support:

| Case (`n`) | `Pm` | `nu` | `seedB` | `T` | `Eb/Ek(T)` | Late `Eb/Ek ± SE` | `dec/tot` | `d_grp` | `W/ee` | `zBw/l1 ± SE` | `cl_L1 err%` | `cl_zBw err%` | `k_max/k_eta_b` | `TL_mid` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 (64) | 1 | 0.030 | 0.30 | 46 | 0.004 | 0.0088 ± 0.0020 | 8/8 | `-54.49%` | 0.913 | 1.4332 ± 0.0115 | `+52.20%` | `+6.79%` | 2.61 | `-0.0006` |
| 11 (64) | 2 | 0.030 | 0.30 | 46 | 0.073 | 0.0786 ± 0.0124 | 7/8 | `-16.41%` | 0.976 | 1.3331 ± 0.0270 | `+30.67%` | `+0.05%` | 1.93 | `-0.0018` |
| 111 (64) | 2 | 0.030 | 0.03 | 46 | 0.011 | 0.0095 ± 0.0049 | 1/4 | `+66.51%` | 1.019 | 1.4549 ± 0.0107 | `+28.29%` | `-11.51%` | 1.86 | `-0.0006` |
| 12 (64) | 4 | 0.030 | 0.30 | 46 | 0.231 | 0.2004 ± 0.0264 | 6/8 | `+2.41%` | 0.997 | 1.2193 ± 0.0241 | `+15.21%` | `-4.15%` | 1.43 | `+0.0018` |
| 112 (64) | 4 | 0.030 | 0.03 | 46 | 0.113 | 0.0794 ± 0.0052 | 0/4 | `+58.38%` | 1.060 | 1.3325 ± 0.0146 | `+19.58%` | `-10.16%` | 1.37 | `-0.0019` |
| 30 (64) | 4 | 0.045 | 0.30 | 46 | 0.160 | 0.1753 ± 0.0192 | 2/4 | `-5.62%` | 0.980 | 1.2754 ± 0.0149 | `+27.89%` | `+0.40%` | 1.90 | `+0.0012` |
| 130 (64) | 4 | 0.045 | 0.03 | 46 | 0.037 | 0.0294 ± 0.0099 | 0/4 | `+66.73%` | 1.037 | 1.4251 ± 0.0381 | `+29.81%` | `-6.90%` | 1.78 | `-0.0005` |
| 31 (64) | 8 | 0.045 | 0.30 | 46 | 0.220 | 0.2690 ± 0.0157 | 4/4 | `-20.38%` | 0.978 | 1.1718 ± 0.0273 | `+18.60%` | `+1.54%` | 1.37 | `+0.0038` |
| 131 (64) | 8 | 0.045 | 0.03 | 46 | 0.229 | 0.1574 ± 0.0212 | 0/4 | `+59.87%` | 1.073 | 1.3367 ± 0.0233 | `+15.73%` | `-12.78%` | 1.33 | `+0.0009` |
| 20 (96) | 4 | 0.030 | 0.30 | 26 | 0.254 | 0.2516 ± 0.0040 | 3/4 | `-2.91%` | 0.982 | 1.1846 ± 0.0343 | `+18.65%` | `+0.25%` | 2.16 | `+0.0041` |
| 42 (96) | 4 | 0.020 | 0.30 | 26 | 0.334 | 0.3345 ± 0.0057 | 2/4 | `+1.98%` | 1.006 | 1.0717 ± 0.0243 | `+4.93%` | `-1.84%` | 1.63 | `+0.0073` |
| 22 (96) | 8 | 0.030 | 0.30 | 26 | 0.341 | 0.3955 ± 0.0160 | 4/4 | `-14.94%` | 0.980 | 1.0845 ± 0.0136 | `+8.39%` | `+0.08%` | 1.55 | `+0.0103` |

### 5.2 Key scientific takeaways from the extension
1. **Slow overshoot relaxation lasted far past `t = 14–20`:** Most strikingly, `case 31` (`Pm = 8, nu = 0.045, n = 64`) looked flat over `t = 10..18` (`0.436–0.465`), yet fell from `0.436` (`t = 18`) to **`0.220` (`t = 46`)**, meeting its weak-seed counterpart `case 131` (**`0.229` at `t = 46`**) — less than half the old archived `0.479`! Similarly, `case 22` (`Pm = 8, n = 96`) dropped from `0.569` (`t = [4, 14]`) to **`0.341` (`t = 26`)** and is still declining (`4/4` runs).
2. **`zeta_{B,w}/lambda_1` rises back above `1.0` as the overshoot relaxes:** In every extended case, `zeta_{B,w}/lambda_1` moved **upward** relative to its archived window (`case 10: 1.359 -> 1.433`, `case 11: 1.232 -> 1.333`, `case 12: 1.101 -> 1.219`, `case 30: 1.193 -> 1.275`, `case 31: 1.017 -> 1.172`, `case 20: 1.052 -> 1.185`, `case 22: 1.005 -> 1.085`, `case 42: 1.045 -> 1.072`). Hence the archived values near `1.00` in `cases 22` and `32` were transient observations tied to elevated `Eb/Ek` during the `seedB = 0.3` overshoot, **not** an established monotonic limit.
3. **Balance consistency check tracks `zeta_{B,w}/lambda_1` and `W/eps_eta` directly:** Once `W/eps_eta` approaches `1.00` (`0.976–1.006` in extended late windows), `cl_zBw` agrees with measured `Eb/Ek` within `±4.2%` across all supercritical `seedB = 0.3` extended cases, whereas `cl_L1` systematically overestimates `Eb/Ek` by `+4.9%` to `+30.7%` (and `+52.2%` on subcritical `case 10`) in direct proportion to `zeta_{B,w}/lambda_1 > 1`.
4. **Intermediate-scale recoil `TL_mid` weakens with `Eb/Ek`:** `case 22`: `+0.0164 -> +0.0103`; `case 20`: `+0.0085 -> +0.0041`; `case 31`: `+0.0110 -> +0.0038`; `case 12`: `+0.0057 -> +0.0018`; `case 11`: `+0.0003 -> -0.0018`.

### 5.3 Non-proportional relaxation across observables (archived vs extended late windows)
Contrary to an over-broad remark in Revision 1, stretching and alignment shifts relative to the paired kinematic baselines do **not** shrink proportionally with the lower late-window $E_b/E_k$. All values below are archived (`t >= 6` at `n = 64`, `t >= 4` at `n = 96`) → late (`t >= 30` at `n = 64`, `t >= 16` at `n = 96`); late $\lambda_1\tau_\eta$ uses `ben_mean[0]` averaged over the same late window (`c35*` denotes `nu = 0.045, n = 64, Pm = 4` kinematic baseline used for `case 31`, since no `Pm = 8` kinematic run exists at `nu = 0.045, n = 64`):

| Case (`n`, kin) | `Pm` | `Eb/Ek` (`Δ%`) | `eps_nu+eps_eta` (`eps_nu`) | `f_ohm` | $\Delta\tau_\eta$ | $\Delta\langle s_1\rangle_B$ | $\Delta(\langle s_1\rangle_B\tau_\eta)$ | $\Delta(\lambda_1\tau_\eta)$ | $\Delta(\zeta_{B,w}\tau_\eta)$ | $\Delta\langle(\hat{\mathbf{b}}\cdot\mathbf{e}_1)^2\rangle_B$ | $\Delta\langle(\hat{\mathbf{b}}\cdot\mathbf{e}_3)^2\rangle_B$ | `TL_mid` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10` (`64`, c13) | 1 | `0.0591→0.0088` (`-85.1%`) | `0.1205→0.1195` (`nu:0.1010→0.1157`) | `16.6→3.1%` | `+10.2→+2.7%` | `-11.3→-3.3%` | `-2.8→-1.1%` | `-1.6→+0.0%` | `-6.8→+0.2%` | `+0.8→+2.4%` | `+11.2→+0.9%` | `-0.0015→-0.0006` |
| `11` (`64`, c14) | 2 | `0.1674→0.0786` (`-53.0%`) | `0.1215→0.1192` (`nu:0.0835→0.0964`) | `31.5→19.1%` | `+20.9→+13.2%` | `-18.7→-12.2%` | `-2.1→-1.4%` | `-3.7→-1.2%` | `-17.9→-9.1%` | `-6.3→-3.7%` | `+28.9→+13.0%` | `+0.0003→-0.0018` |
| `12` (`64`, c15) | 4 | `0.3152→0.2004` (`-36.4%`) | `0.1221→0.1207` (`nu:0.0724→0.0816`) | `40.8→32.2%` | `+29.6→+22.8%` | `-21.6→-17.9%` | `+1.3→+0.2%` | `-10.2→-5.6%` | `-32.1→-21.5%` | `-13.3→-8.0%` | `+57.5→+38.8%` | `+0.0057→+0.0018` |
| `30` (`64`, c35) | 4 | `0.2790→0.1753` (`-37.2%`) | `0.1296→0.1169` (`nu:0.0863→0.0872`) | `33.5→25.3%` | `+20.2→+19.9%` | `-17.7→-18.0%` | `-1.1→-1.8%` | `-5.0→-1.8%` | `-26.5→-19.2%` | `-11.7→-7.3%` | `+45.8→+33.0%` | `+0.0047→+0.0013` |
| `31` (`64`, c35*) | 8 | `0.4791→0.2690` (`-43.8%`) | `0.1305→0.1147` (`nu:0.0793→0.0788`) | `39.3→31.3%` | `+25.4→+25.9%` | `-19.0→-20.3%` | `+1.6→+0.3%` | `-9.5→-3.3%` | `-40.5→-26.6%` | `-18.6→-11.6%` | `+72.6→+52.8%` | `+0.0110→+0.0038` |
| `20` (`96`, c21) | 4 | `0.3636→0.2516` (`-30.8%`) | `0.1317→0.1157` (`nu:0.0753→0.0728`) | `42.8→37.3%` | `+24.6→+27.5%` | `-19.1→-20.7%` | `+1.1→+1.0%` | `-8.5→-6.8%` | `-35.2→-26.0%` | `-14.6→-9.8%` | `+62.7→+50.9%` | `+0.0085→+0.0041` |
| `42` (`96`, c43) | 4 | `0.4189→0.3345` (`-20.1%`) | `0.1321→0.1210` (`nu:0.0666→0.0658`) | `49.5→45.6%` | `+32.3→+33.8%` | `-23.3→-23.7%` | `+2.0→+2.2%` | `-15.6→-11.9%` | `-41.5→-37.7%` | `-14.2→-13.4%` | `+76.4→+71.5%` | `+0.0109→+0.0073` |
| `22` (`96`, c23) | 8 | `0.5688→0.3955` (`-30.5%`) | `0.1324→0.1199` (`nu:0.0713→0.0687`) | `46.0→42.7%` | `+27.9→+30.8%` | `-19.3→-21.0%` | `+3.6→+3.3%` | `-18.2→-13.1%` | `-45.1→-37.5%` | `-17.8→-15.1%` | `+84.8→+73.8%` | `+0.0164→+0.0103` |

In the three `n = 96` cases and `cases 30, 31`, total dissipation in the early decaying windows exceeded the fixed injected forcing (`eps_nu + eps_eta = 0.1296–0.1324 > eps = 0.12`) because $-dE_b/dt > 0$ fed extra Ohmic heat. As the overshoot decayed, $\varepsilon_\eta$ fell while $\varepsilon_\nu$ remained nearly constant (e.g. `case 20`: `0.0753 → 0.0728`, `case 42`: `0.0666 → 0.0658`, `case 30`: `0.0863 → 0.0872`), so $\Delta\tau_\eta$, raw $\Delta\langle s_1\rangle_B$, and $\Delta(\lambda_1\tau_\eta)$ shifted very little (or slightly deepened). Only `TL_mid`, field-strain alignments, and $\Delta(\zeta_{B,w}\tau_\eta)$ weakened clearly in those runs, whereas all observables relaxed toward kinematic values in the subcritical/strongly decaying `n = 64` cases (`10, 11, 12`).

## 6. Limitations and open questions

- No closed-form analytical theory of $\lambda_1^{\mathrm{sat}}(\mathrm{Re},\mathrm{Pm})$, $f_{\mathrm{ohm}}(\mathrm{Re},\mathrm{Pm})$, or $\mathrm{Pm}\to\infty$ saturation asymptotics is proved here.
- Even at `T = 46` (`n = 64`) and `T = 26` (`n = 96`), true long-time stationarity with confirmed seed-independence has **not** been established across all cases: `case 10` is subcritical decaying; `cases 11, 22, 31` still decay; `cases 12, 20, 30, 42` show late-window `|d_grp| <= 5.6%` (`W/eps_eta = 0.980–1.006`) but lack finished weak-seed convergence (`112, 130` still rising; `n = 96` weak-seed not yet run); and `case 32` (`Pm = 16, n = 96`) remains unverified beyond `t = 14`.
- Fluid Reynolds numbers are low ($\mathrm{Re}_L = 15.0\text{--}37.9$). Higher-$\mathrm{Re}$ regimes where inertial-range eddies compete with viscous stretching and where resistive tearing disrupts folded sheets (Galishnikova, Kunz & Schekochihin 2022, `10.1103/physrevx.12.041027`, `2201.07757`; St-Onge et al. 2020, `2003.09760`; Xu & Lazarian 2016, `10.3847/1538-4357/833/2/215`; Kriel et al. 2025, `2509.09949`) remain open.

## 7. Verified references

Every reference below was opened/verified via the arXiv API or Crossref API during this audit:
1. G. Falkovich, K. Gawędzki, M. Vergassola, *Particles and fields in fluid turbulence*, Rev. Mod. Phys. 73, 913 (2001), `cond-mat/0105199`, `10.1103/RevModPhys.73.913`.
2. R. Benzi, E. S. C. Ching, *Polymers in Fluid Flows*, Annu. Rev. Condens. Matter Phys. 9, 163 (2018), `1810.11271`, `10.1146/annurev-conmatphys-033117-053913`.
3. F. Rincon, *Dynamo theories*, J. Plasma Phys. 84, 205850401 (2019), `1903.07829`, `10.1017/S0022377819000539`.
4. A. Fouxon, V. Lebedev, *Spectra of turbulence in dilute polymer solutions*, Phys. Fluids (2003), `nlin/0207008`, `10.1063/1.1577563`.
5. A. A. Schekochihin, S. C. Cowley, S. F. Taylor et al., *Simulations of small-scale turbulent dynamo*, ApJ (2004), `astro-ph/0312046`, `10.1086/422547`.
6. M. Chertkov, G. Falkovich, I. Kolokolov, M. Vergassola, *Small-scale turbulent dynamo*, Phys. Rev. Lett. 83, 4065 (1999), `chao-dyn/9906030`, `10.1103/PhysRevLett.83.4065`.
7. A. Brandenburg, K. Subramanian, *Astrophysical magnetic fields and nonlinear dynamo theory*, Phys. Rep. 417, 1 (2005), `astro-ph/0405052`, `10.1016/j.physrep.2005.06.005`.
8. A. B. Iskakov, A. A. Schekochihin, S. C. Cowley et al., *Numerical demonstration of fluctuation dynamo at low magnetic Prandtl numbers*, Phys. Rev. Lett. 98, 208501 (2007), `astro-ph/0702291`, `10.1103/PhysRevLett.98.208501`.
9. S. Xu, A. Lazarian, *Turbulent dynamo in a conducting fluid and a partially ionized gas*, ApJ 833, 215 (2016), `10.3847/1538-4357/833/2/215`.
10. A. Seta, P. J. Bushby, A. Shukurov et al., *Saturation mechanism of the fluctuation dynamo at $\mathrm{Pr}_M \ge 1$*, Phys. Rev. Fluids 5, 043702 (2020), `2003.07997`, `10.1103/physrevfluids.5.043702`.
11. D. A. St-Onge, M. W. Kunz, J. Squire et al., *Fluctuation dynamo in a weakly collisional plasma*, J. Plasma Phys. 86, 905860503 (2020), `2003.09760`, `10.1017/S0022377820000860`.
12. A. K. Galishnikova, M. W. Kunz, A. A. Schekochihin, *Tearing instability and current-sheet disruption in the turbulent dynamo*, Phys. Rev. X 12, 041027 (2022), `2201.07757`, `10.1103/physrevx.12.041027`.
13. N. Kriel, J. R. Beattie, A. Seta et al., *Fundamental scales in the kinematic phase of the turbulent dynamo*, MNRAS (2022), `2204.00828`, `10.1093/mnras/stac969`.
14. N. Kriel, J. R. Beattie, M. R. Krumholz et al., *The universal growth of magnetic energy during the nonlinear phase of subsonic and supersonic small-scale dynamos*, (2025), `2509.09949`.
15. S. S. Girimaji, S. B. Pope, *Material-element deformation in isotropic turbulence*, J. Fluid Mech. 220, 427 (1990), `10.1017/s0022112090003330`.
16. J. Bec, L. Biferale, G. Boffetta et al., *Lyapunov exponents of heavy particles in turbulence*, Phys. Fluids 18, 091702 (2006), `nlin/0606024`, `10.1063/1.2349587`.
17. P. L. Johnson, C. Meneveau, *Large-deviation joint statistics of the finite-time Lyapunov spectrum in isotropic turbulence*, Phys. Fluids 27 (2015), `10.1063/1.4928699`.
18. P. L. Johnson, C. Meneveau, *A closure for Lagrangian velocity gradient evolution in turbulence using recent deformation mapping of initially Gaussian fields*, J. Fluid Mech. (2016), `1603.02953`, `10.1017/jfm.2016.551`.
