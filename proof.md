# PC-3134 Technical Analysis: Solver Audit, RK3 & Tangent-Space Fixes, Forensic Findings, and High-Pm Small-Scale Dynamo Back-Reaction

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

At `n = 48` (`eps = 0`), kinetic budget error drops **`661.0×`** (`+3.0571e-4` to `-4.6253e-7`), magnetic budget error drops **`72.32×`** (`-1.3167e-4` to `-1.8207e-6`), and the state trajectories are bit-for-bit identical (`|dEk| = |dEb| = 0.0`). Note the diagnostic trap on forced `n = 32`: forward Euler's `+O(dt)` integral error accidentally cancelled the under-resolved RK3 state error at `dt = 0.01`, jumping **16.8× worse** upon halving `dt -> 0.005`. Across the 512 original runs, `max|budget_error| = 7.202e-3`; across our resolved fixed runs, `max|budget_error| <= 1.09e-4`.

### 2.3 Defect #2 (shared `fam00`): `round(|k|)` shell-binning bias
Computing $2\nu\sum_k k^2 E_u(k)$ from `solve.cpp`'s integer-rounded `Eu_k` bins undercounts exact Parseval viscous dissipation $\varepsilon_\nu = 2\nu\sum_{\mathbf{k}} w_{\mathbf{k}} |\mathbf{k}|^2 (|\hat{\mathbf{u}}_{\mathbf{k}}|^2/2)$ because $\sum_{\mathbf{k}} \mathrm{round}(|\mathbf{k}|)^2 E_{\mathbf{k}} < \sum_{\mathbf{k}} |\mathbf{k}|^2 E_{\mathbf{k}}$ at low wavenumbers:
- Original `PC-3134` (`kf = 2.5`, 16 groups): `eps_bin_u / (dvis/dt)` lies in **`[0.9583, 0.9752]`** (`2.5%–4.2%` undercount).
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
2. Continuous Benettin-QR orthonormal frame $\mathbf{Q}\in\mathrm{SO}(3)$ (initialized isotropically) for asymptotic Lyapunov exponents $\lambda_1 \ge \lambda_2 \ge \lambda_3$ ($\sum\lambda_i = 0$ to `<= 5.17e-7` across all 100 runs);
3. Paired original stage-0 Euler trilinear twin pairs (`orig_tr`) on identical initial positions.

On resolved runs, `orig_tr_mean` actually agrees with Benettin `lambda_1` within `0.6%–2.6%` (because smooth viscous-scale advection averages out cell-face kinks over time), while missing $\lambda_2, \lambda_3$, maximal Cauchy–Green stretching $\Lambda_1$ (`~0.45–0.60`, roughly `2×` larger than $\lambda_1$ due to transient non-normal strain growth), and $\tau_\eta$ normalization.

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
2. **Resistive truncation collapses Ohmic dissipation and creates a spurious `q50(Pm)` turnaround:** At fixed `k_max`, lowering $\eta$ by $8\times$ (`Pm = 4 -> 32`) caps $k_b \le k_{\max}$ and forces $\varepsilon_\eta \approx \mathrm{strW}$ down from `0.110 -> 0.055` (`n = 96`) and `0.103 -> 0.038` (`n = 72`), diverting power back into $\varepsilon_u$ (`0.139 -> 0.196`) so raw `q50` falsely rises at `n = 72` (`0.448 -> 0.491`).
3. **Strong grid sensitivity:** Between `n = 72` and `n = 96`, `strW` shifts by `+20.2%`, `+33.9%`, `+47.4%` and `q50` drops `-9.2%`, `-12.1%`, `-11.5%` in saturated `cases 5–7`.

## 4. DNS-resolved high-`Pm` small-scale dynamo physics (100 fixed runs)

To reach genuine resistive resolution $k_{\max}/k_{\eta,B} \ge 1.37$, we ran 100 `solve_fixed.cpp.gz` simulations (`failed = 0`, `reached_target = 100/100`) on Perlmutter CPU nodes across three series:
- **Series A (`kf = 1.5, drag = 0.0, eps = 0.12, nu = 0.030`):** `Pm = 1, 2, 4` (`n = 64`, 8 sat + 4 kin each) and `Pm = 4, 8` (`n = 96`, 4 sat + 4 kin each), plus `n = 48` `Pm = 4` resolution check.
- **Series B (`kf = 1.5, drag = 0.0, eps = 0.12, nu = 0.045`):** `Pm = 4, 8` (`n = 64`), **`Pm = 16` (`n = 96`, `k_max/k_eta_b = 1.44`, `tail_k2Eb = 0.0535`)**, paired kinematic controls, and under-resolved `n = 48` `Pm = 16` control (`k_max/k_eta_b = 0.69`).
- **Series C:** Higher-$\mathrm{Re}_L$ `Pm = 4` (`nu = 0.020, kf = 1.5, drag = 0.0, n = 96, k_max/k_eta_b = 1.63`, plus `n = 48` control), and exact original `PC-3134` `case 4/0` parameters (`nu = 0.012, kf = 2.5, drag = 0.2, eps = 0.25, n = 96`, confirming `k_max/k_eta_b = 0.89, tail_k2Eb = 0.608` and kinematic `gamma = +0.3140 ± 0.0169` matching original `0.3083 ± 0.0044`).

### 4.1 Invariants verified across all 100 runs
- `max_herm_err = 1.43e-16`, `max_div_u = 7.77e-16`, `max_div_b = 2.55e-16`
- `max_parseval_u = 2.46e-13`, `max_parseval_b = 8.62e-14`, `max_parseval_work = 8.49e-14`
- Exact Lorentz-work skew-symmetry `max |sum_k TL_k + work_x| = 0.00`
- Exact field-line stretching identity `max |zeta_{B,w} - work_x / (2 Eb)| = 1.14e-13`
- Incompressibility of Lyapunov spectrum `max |lambda_1 + lambda_2 + lambda_3| = 5.17e-7`, `max_detF_err = 9.19e-4`
- Resolved `max|budget_error| = 1.09e-4`

### 4.2 Exact decomposition of stretching quenching
Using the symmetric strain tensor $S_{ij} = \frac{1}{2}(\partial_j u_i + \partial_i u_j)$ with eigenvalues $s_1 \ge s_2 \ge s_3$ and eigenvectors $\mathbf{e}_i$, the exact energy-weighted magnetic stretching rate decomposes as
$$\zeta_{B,w} \equiv \frac{\langle \mathbf{B}\cdot\mathbf{S}\cdot\mathbf{B}\rangle}{\langle B^2\rangle} = \frac{W_{\mathrm{stretch}}}{2 E_b} = \sum_{i=1}^3 \bigl\langle s_i (\hat{\mathbf{b}}\cdot\mathbf{e}_i)^2 \bigr\rangle_B.$$
In pure hydrodynamic/kinematic runs, our Lyapunov spectrum ratio $\lambda_1 : \lambda_2 : \lambda_3 \approx 1 : 0.19 : -1.19$ with $\lambda_1 \tau_\eta = 0.135\text{--}0.156$ matches classic isotropic turbulence measurements (Girimaji & Pope 1990, `10.1017/s0022112090003330`; Bec et al. 2006, `nlin/0606024`; Johnson & Meneveau 2015, `10.1063/1.4928699`).

Comparing exact kinematic (`kin = 1`) against resolved saturated (`kin = 0`) runs shows **three simultaneous mechanisms** quenching stretching:
1. **Power diversion ($\tau_\eta$ lengthening):** Ohmic dissipation absorbs $f_{\mathrm{ohm}} = 31.5\%\text{--}49.5\%$ of the fixed energy input $\varepsilon$, reducing $\varepsilon_\nu$ and lengthening $\tau_\eta = \sqrt{\nu/\varepsilon_\nu}$. At `Pm = 16, n = 96`, raw $\lambda_1$ drops `-41.0%` (`0.261 -> 0.154`), whereas $\lambda_1\tau_\eta$ drops `-24.5%` (`0.1561 -> 0.1178`) — so `~40%` of the raw drop is power diversion and `~60%` is intrinsic suppression of Lagrangian chaos.
2. **Peak-strain floor ($\langle s_1\rangle_B$):** Magnetic-weighted peak strain drops `-17.6%` to `-23.3%` relative to kinematic, then saturates at a nearly `Pm`-independent floor (`0.677` at `Pm=4` vs `0.678` at `Pm=8` for `nu=0.030`; `0.586, 0.577, 0.585` at `Pm=4, 8, 16` for `nu=0.045`).
3. **Geometric de-alignment ($\hat{\mathbf{b}}\cdot\mathbf{e}_i$):** Extensional alignment $\langle(\hat{\mathbf{b}}\cdot\mathbf{e}_1)^2\rangle_B$ falls monotonically (`0.544 -> 0.481 -> 0.444 -> 0.425` at `nu=0.045, Pm=4..16`), while compressive alignment $\langle(\hat{\mathbf{b}}\cdot\mathbf{e}_3)^2\rangle_B$ nearly **doubles** (`0.101 -> 0.199`).

Consequently, **magnetic stretching $\zeta_{B,w}\tau_\eta$ is quenched `2.0×–3.8×` more strongly than the fluid Lyapunov exponent $\lambda_1\tau_\eta$** (`-49.7%` vs `-24.5%` at `Pm = 16`; `-45.1%` vs `-18.3%` at `Pm = 8`; `-35.2%` vs `-8.5%` at `Pm = 4`).

### 4.3 The $\zeta_{B,w}/\lambda_1 \to 1$ lock-in and $E_b/E_k$ relation
In stationary MHD, exact magnetic energy balance requires $\varepsilon_\eta = W_{\mathrm{stretch}} = 2\zeta_{B,w} E_b$, hence identically:
$$\frac{E_b}{E_k} = \frac{\varepsilon_\eta}{2 E_k \zeta_{B,w}} = \frac{f_{\mathrm{ohm}}\,\varepsilon_{\mathrm{tot}}}{2 E_k \lambda_1^{\mathrm{sat}}}\left(\frac{\lambda_1^{\mathrm{sat}}}{\zeta_{B,w}}\right).$$
Across all 9 kinematic runs (`Pm = 1–16`, `nu = 0.012–0.045`, `kf = 1.5, 2.5`), $\zeta_{B,w}/\lambda_1$ sits in a narrow band **`1.428–1.542`** (strong seed fields preferentially sample high-strain, `e_1`-aligned regions, matching the intermittent stretching physics of Chertkov et al. 1999, `chao-dyn/9906030`). Across our 9 DNS-resolved non-kinematic cases ordered by `Rm_L`, it collapses smoothly toward **`1.00`**:
- `Rm_L = 28.9` (`Pm=1`, decaying `Eb/Ek=0.059`): `1.359 ± 0.022`
- `Rm_L = 54.5` (`Pm=2`, `Eb/Ek=0.167`): `1.232 ± 0.017`
- `Rm_L = 68.1` (`Pm=4`, `Eb/Ek=0.279`): `1.193 ± 0.028`
- `Rm_L = 100.8` (`Pm=4, n=96`, `Eb/Ek=0.364`): `1.052 ± 0.025`
- `Rm_L = 151.7` (`Pm=4, nu=0.020`, `Eb/Ek=0.419`): `1.045 ± 0.017`
- `Rm_L = 125.5` (`Pm=8, nu=0.045`, `Eb/Ek=0.479`): `1.017 ± 0.026`
- `Rm_L = 190.3` (`Pm=8, nu=0.030`, `Eb/Ek=0.569`): **`1.005 ± 0.021`**
- `Rm_L = 240.7` (`Pm=16, nu=0.045`, `Eb/Ek=0.751`): **`0.999 ± 0.027`**

Consequently, the Lyapunov closure $(\varepsilon_\eta/(2 E_k))/\lambda_1^{\mathrm{sat}}$ matches measured $E_b/E_k$ within **`1.0%`** at `Pm = 8` (`0.5632` vs `0.5688 ± 0.0485`) and **`2.5%`** at `Pm = 16` (`0.7321` vs `0.7512 ± 0.0390`).

*(Note: this is a semi-empirical balance test — $\lambda_1^{\mathrm{sat}}$ and $f_{\mathrm{ohm}}$ are measured numerically, not derived analytically. Notice also `seedB = 0.3` slightly overshoots saturation around `t = 4–6`, giving `<W>/eps_eta = 0.93–0.97` over `t >= 4–6`; `Eb_over_Ek_late` over `t >= 10` is recorded alongside it in `summary.json` and differs by `< 1%` at `Pm = 16` (`0.748` vs `0.751`) and `5.7%` at `Pm = 8` (`0.536` vs `0.569`).)*

### 4.4 Folded-sheet geometry and spectral Lorentz recoil
Consistent with Schekochihin et al. (2004, `astro-ph/0312046`), Brandenburg & Subramanian (2005, `astro-ph/0405052`), Seta et al. (2020, `10.1103/physrevfluids.5.043702`, `2003.07997`), and Kriel et al. (2022, `2204.00828`), we observe:
- Strong folded-sheet anisotropy $k_\perp/k_\parallel$ increasing monotonically with `Pm`: `2.91 (Pm=1) -> 3.51 (Pm=2) -> 4.23 (Pm=4) -> 4.97 (Pm=8) -> 5.13 (Pm=16)`, with strong curvature–field-strength anticorrelation `corr(|B|, kappa) = -0.235` to `-0.319` (strong fields are straight, sharp bends occur in weak-field regions).
- Under-resolving `Pm = 16` at `n = 48` (`k_max/k_eta_b = 0.69`) suppresses `Eb/Ek` (`0.684` vs `0.751`, `-8.9%`), smears folded sheets (`k_perp/k_par = 3.28` vs `5.13`), and inflates cutoff Lorentz recoil `TL_high` by **`11.4×`** (`+0.0103` vs `+0.0009`).
- Resolved `TL_k` spectra flip sign cleanly at $k \approx 3.5$: Lorentz work is strongly negative at the forcing band ($k = 1, 2$: `-0.062` to `-0.079`) and **positive** across intermediate sub-forcing scales ($k = 4\text{--}15$: `+0.0085` at `Pm=4`, `+0.0164` at `Pm=8`, **`+0.0198` at `Pm=16`**, returning `25.7%` of large-scale extraction into intermediate-scale kinetic energy), while high-$k$ cutoff recoil `TL_high` vanishes (`+0.0003` to `+0.0011`).

## 5. Limitations and open questions

- No closed-form analytical theory of $\lambda_1^{\mathrm{sat}}(\mathrm{Re},\mathrm{Pm})$, $f_{\mathrm{ohm}}(\mathrm{Re},\mathrm{Pm})$, or $\mathrm{Pm}\to\infty$ saturation asymptotics is proved here.
- Fluid Reynolds numbers are low ($\mathrm{Re}_L = 15.0\text{--}37.9$; `Pm = 16` sits at $\mathrm{Re}_L = 15.0, \mathrm{Rm}_L = 240.7$). Higher-$\mathrm{Re}$ regimes where inertial-range eddies compete with viscous stretching and where resistive tearing disrupts folded sheets (Galishnikova, Kunz & Schekochihin 2022, `10.1103/physrevx.12.041027`, `2201.07757`; St-Onge et al. 2020, `2003.09760`; Xu & Lazarian 2016, `10.3847/1538-4357/833/2/215`; Kriel et al. 2025, `2509.09949`) remain open.
- At `n = 64` and `n = 96`, ensembles comprise `4–8` realizations over `T = 14–20`; longer stationary trajectories with weaker initial seeds will reduce sampling variance on $E_b/E_k$ and test whether $\zeta_{B,w}/\lambda_1$ remains pinned at `1.00` or drifts slightly below `1.0` at higher `Pm` and `Re`.

## 6. Verified references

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
