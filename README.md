# PC-3134: Lagrangian Theory of Lorentz-Force Back-Reaction in a High-Pm Small-Scale Dynamo

**Submission type:** Partial result (strictly scoped) for [`PC-3134`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3134) (*Lagrangian theory of Lorentz-force back-reaction in a high-Pm small-scale dynamo*).

**Shared `fam00` lineage disclosure:** The original `solve.cpp` packaged for `PC-3134` (`sha256: 098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`, 14,881 bytes) is **byte-identical** to the shared `fam00` 3D pseudospectral solver audited in [`PC-10640` (#7319)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319), [`PC-7947` (#7332)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332), [`PC-12231` (#7333)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7333), [`PC-11217` (#7342)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7342), [`PC-6740` (#7347)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7347), and [`PC-2729` (#7353)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7353). This package reuses and adapts the verified 3rd-order Williamson RK3 dissipative-step fix from `PC-11217`, audits all 512 original `PC-3134` runs, upgrades the Lagrangian stretching diagnostic to RK3 cubic-Lagrange full $3\times 3$ tangent-space dynamics (Cauchy–Green FTLEs + Benettin-QR Lyapunov spectrum), and adds a 100-run DNS-resolved high-`Pm` (`Pm = 1–16`, $k_{\max}/k_{\eta,B} = 1.37\text{--}2.70$) paired kinematic-vs-saturated benchmark.

## Key results

1. **Solver audit & RK3/Lagrangian upgrade ([`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz)):**
   - **Shared `fam00` defect #1 (fixed):** Cumulative dissipation integrals (`vis`, `res`, `fric`) used 1st-order forward Euler (giving `max|budget_error| = 7.202e-3` across the 512 original runs). Upgrading them — plus cumulative Lorentz work `int_work` — to matching 3rd-order Williamson RK3 yields exact $O(\Delta t^3)$ convergence (`8.001×`, `8.007×` on `dt -> dt/2 -> dt/4`, vs `1.978×`, `1.995×` forward Euler), **`1092×` lower error** at `n = 32, dt = 0.005`, and **`76.23×` lower total** (`661×` kinetic, `72.3×` magnetic) error on deterministic `n = 48` with **bit-for-bit identical** field states (`|dEk| = |dEb| = 0.0`). In forced `n = 32` tests, forward Euler suffered an accidental sign cancellation at `dt = 0.01` (`-1.34e-6`), bouncing **16.8× worse** at `dt = 0.005` (`-2.25e-5`), whereas RK3 converged smoothly (`9.11×`, `7.61×`).
   - **Shared `fam00` diagnostic #2 (`round(|k|)` binning bias):** Evaluating $2\nu\sum k^2 E_u(k)$ from `round(|k|)` shells undercounts exact Parseval viscous dissipation by **`2.5%–4.2%`** in the original `kf = 2.5` archive (`eps_bin_u / (dvis/dt) in [0.9583, 0.9752]`) and **`6.7%–12.0%`** at `kf = 1.5` (`0.8796–0.9332` in the resolved runs). Ohmic binning undercounts by `0.2%–3.6%` in resolved/saturated runs.
   - **Shared `fam00` convention #3 (`Pi_below_forcing = -trueLow`):** Negative across all 16 original `(case, n)` groups (`-0.00554` to `-0.00119`), reflecting weak upscale transfer *into* $k < k_f - 0.6$ supplying low-$k$ drag and viscous loss.
   - **PC-3134 Lagrangian upgrade:** Trilinear finite-difference velocity gradients at `d0 = 1e-4` grid units have `7.57%–35.7%` peak relative error (`n = 48 -> 24`) vs `1.17%–4.87%` for $4\times 4\times 4$ cubic-Lagrange interpolation of exact spectral $\nabla\mathbf{u}$ (`6.5×–10.0×` better). On resolved runs, `solve_fixed` preserves `herm = 1.43e-16`, `div_u = 7.77e-16`, `div_b = 2.55e-16`, Parseval errors `<= 2.46e-13` (`u`), `8.62e-14` (`b`), `8.49e-14` (`work`), exact Lorentz work skew-symmetry `max |sum(TL_k) + work_x| = 0.00`, `|lambda_1 + lambda_2 + lambda_3| <= 5.17e-7`, `zeta_id_err <= 1.14e-13`, and `max|det(F) - 1| <= 9.19e-4`. Note that on paired identical initial coordinates, original `orig_tr_mean` matches Benettin `lambda_1` within `0.6%–2.6%` once resolved, though it misses `lambda_2, lambda_3`, Cauchy–Green singular values (`ftle_L1`), and exact `tau_eta` normalization.

2. **Forensic audit of the original 512-run archive (`orig_results_0..3.json.gz`):**
   - All `512/512` runs completed (`failed = 0`, `reached_target = true`, `div_max <= 1.116e-15`), **but `0/16` `(case, n)` groups resolve the resistive (Batchelor) scale $k_{\eta,B} = \mathrm{Pm}^{1/2} k_\eta$** (`k_max/k_eta_b in [0.217, 0.931]`; `15/16` groups have `tail_k2Eb >= 0.9244`, and `13/16` peak literally at `k_max`, `tail_k2Eb = 1.0000`).
   - **Conflicting growth/saturation regimes:** `seedB = 1e-4` runs at `Pm = 4` (`case 0`) and `Pm = 8` (`case 1`) do **not** saturate by `t = 35` (`Eb/Ek = 0.00030` and `0.00864` at `n = 96`), and truncating the resistive sink at `n = 72` **inflates** kinematic growth rates `gamma_early` by **`+11.7%` (`Pm=8`), `+25.9%` (`Pm=16`), and `+19.5%` (`Pm=32`)** relative to `n = 96`.
   - In saturated `cases 5–7` (`Pm = 8, 16, 32`), shifting `n = 72 -> 96` jumps `stretch_work` by **`+20.2%`, `+33.9%`, `+47.4%`**, jumps `Eb/Ek` by **`+7.3%`, `+9.0%`, `+12.5%`**, and drops raw median stretching `q50` by **`-9.2%`, `-12.1%`, `-11.5%`**. Worse, capping `k_b` at `k_max` artificially collapses `eps_eta` from `0.110 -> 0.055` (`Pm=4 -> 32`, `n=96`), bouncing `eps_u` back up so raw `q50` spuriously *increases* with `Pm` at `n = 72` (`0.448 -> 0.491`).

3. **DNS-resolved high-`Pm` paired kinematic-vs-saturated benchmark (`100` runs, `k_max/k_eta_b = 1.37–2.70` on 9 primary cases):**
   - **Three-way quenching of stretching:** At `Pm = 16, n = 96` (`nu = 0.045, k_max/k_eta_b = 1.44, tailB = 0.0535, Eb/Ek = 0.751 ± 0.039`), raw `lambda_1` drops **`-41.0%`** (`0.261 -> 0.154`), while dimensionless `lambda_1 * tau_eta` drops **`-24.5%`** (`0.1561 -> 0.1178`, separating power diversion into Ohmic dissipation from intrinsic suppression of Lagrangian chaos). Actual energy-weighted magnetic field-line stretching $\zeta_{B,w}\tau_\eta = (\langle \mathbf{B}\cdot\mathbf{S}\cdot\mathbf{B}\rangle/\langle B^2\rangle)\tau_\eta$ drops **`-49.7%`** (`0.2327 -> 0.1170`, **`2.0×` harder** than $\lambda_1\tau_\eta$), driven by both peak strain reduction (`<s_1>_B: 0.710 -> 0.585`, hitting a floor across `Pm = 4–16`) and geometric de-alignment (`<(bhat·e_1)^2>_B: 0.544 -> 0.425`, while compressive `<(bhat·e_3)^2>_B` nearly doubles `0.101 -> 0.199`).
   - **Lock-in relation linking stretching to $E_b/E_k$:** Across all 9 kinematic runs (`Pm = 1–16`, `nu = 0.012–0.045`), $\zeta_{B,w}/\lambda_1 \approx 1.43\text{--}1.54$. As `Rm_L` and `Eb/Ek` grow in resolved saturated runs, $\zeta_{B,w}/\lambda_1$ collapses monotonically to **`1.00`**: `1.359` (`Pm=1, Rm_L=28.9`) $\to$ `1.232` (`Pm=2, Rm_L=54.5`) $\to$ `1.052` (`Pm=4, n=96`) $\to$ **`1.005 ± 0.021`** (`Pm=8, n=96, Rm_L=190.3`) $\to$ **`0.999 ± 0.027`** (`Pm=16, n=96, Rm_L=240.7`). Substituting this into exact steady-state induction balance $\varepsilon_\eta = 2\zeta_{B,w} E_b$ gives the semi-empirical closure $E_b/E_k \approx (\varepsilon_\eta / (2 E_k \lambda_1^{\mathrm{sat}}))$, which matches measured $E_b/E_k$ within **`1.0%`** at `Pm=8` (`0.563` vs `0.569`) and **`2.5%`** at `Pm=16` (`0.732` vs `0.751`).
   - **Folded sheets and spectral Lorentz recoil:** Folded-sheet anisotropy $k_\perp/k_\parallel$ grows monotonically from `2.91` (`Pm=1`) to **`5.13`** (`Pm=16`, with strong curvature–field-strength anticorrelation `corr(|B|, kappa) = -0.235` to `-0.319`). The exact Lorentz-work spectrum $T_L(k) = \mathrm{Re}(\hat{\mathbf{u}}_{\mathbf{k}}^*\cdot(\mathbf{B}\cdot\nabla\mathbf{B})_{\mathbf{k}})$ flips sign sharply at $k \approx 3.5$: strongly negative at forcing modes ($k = 1, 2$: `-0.062` to `-0.079`) and **positive** in the intermediate sub-forcing range ($k = 4\text{--}15$: `+0.0085` at `Pm=4`, `+0.0164` at `Pm=8`, **`+0.0198` at `Pm=16`**, returning `25.7%` of large-scale extraction as elastic recoil), while cutoff recoil `TL_high` vanishes (`+0.0003` to `+0.0011`) when resolved (vs `+0.0103` under-resolved at `n = 48`).

| Case (`n`) | `Pm` | `nu` | `Re_L / Rm_L` | `k_max/k_eta_b` | `Eb/Ek` | `lambda_1 tau_eta` | `zeta_{B,w} tau_eta` | `zeta_{B,w}/lambda_1` | `k_perp/k_par` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 21 (96, kin) | 4 | 0.030 | 30.3 / 121.3 | 1.92 | 0.000 | 0.1495 | 0.2216 | 1.491 ± 0.031 | 4.43 |
| 20 (96, sat) | 4 | 0.030 | 25.2 / 100.8 | 2.14 | 0.364 ± 0.030 | 0.1368 ± 0.0017 | 0.1435 ± 0.0039 | 1.052 ± 0.025 | 4.23 |
| 22 (96, sat) | 8 | 0.030 | 23.8 / 190.3 | 1.53 | 0.569 ± 0.049 | 0.1222 ± 0.0023 | 0.1225 ± 0.0049 | 1.005 ± 0.021 | 4.97 |
| 33 (96, kin) | 16 | 0.045 | 19.4 / 311.1 | 1.27 | 0.000 | 0.1561 | 0.2327 | 1.496 ± 0.012 | 5.27 |
| 32 (96, sat) | 16 | 0.045 | 15.0 / 240.7 | 1.44 | 0.751 ± 0.039 | 0.1178 ± 0.0057 | 0.1170 ± 0.0062 | 0.999 ± 0.027 | 5.13 |
| 42 (96, sat) | 4 | 0.020 | 37.9 / 151.7 | 1.63 | 0.419 ± 0.033 | 0.1184 ± 0.0038 | 0.1235 ± 0.0043 | 1.045 ± 0.017 | 4.73 |

## Scope limitations (what remains open)

This is strictly a **partial result** and does **not** solve the full analytical problem `PC-3134`:
- No first-principles analytic derivation of $\lambda_1^{\mathrm{sat}}(\mathrm{Re},\mathrm{Pm})$ or $f_{\mathrm{ohm}}(\mathrm{Re},\mathrm{Pm})$ from the coupled MHD equations is claimed; the relation $E_b/E_k \approx f_{\mathrm{ohm}}\varepsilon/(2 E_k \lambda_1^{\mathrm{sat}})$ uses the measured lock-in $\zeta_{B,w}/\lambda_1 \to 1$.
- All DNS-resolved runs are at low fluid Reynolds numbers ($\mathrm{Re}_L = 15.0\text{--}37.9$) in the viscous/smooth-flow Batchelor regime (`kf = 1.5, drag = 0.0`) with `4–8` realizations per group and finite integration times (`T = 14–20`). Asymptotic high-`Re`, high-`Pm` regimes — including inertial-range turbulence and plasmoid/tearing disruption of folded current sheets (Galishnikova et al. 2022) — lie outside this grid scale.

## Repository layout

- `verify.py` / `verify.sh`: pure Python 3 stdlib verifier (manifest SHA-256, `fam00` lineage, `selftest`, full 512-run original audit, 16 differential checks, full 100-run fixed DNS invariants, `summary.json` cross-check, 8 fail-closed tamper tests).
- `check_output.txt`: deterministic output of `./verify.sh` (byte-identical across 2 consecutive runs).
- `summary.json`: machine-readable summary of all original, differential, and fixed-ensemble statistics.
- `proof.md`: detailed mathematical, numerical, forensic, physical, and verified-literature analysis.
- `log.md`: chronological audit and computation log.
- `manifest.json`: SHA-256 and byte sizes of repository deliverables.
- `data/`: `solve.cpp.gz`, `solve_fixed.cpp.gz`, `orig_results_0..3.json.gz`, `orig_quick_n24_t0/t2.json.gz`, `diff_*.json.gz`, `resolved_n64.json.gz`, `resolved_n96_a.json.gz`, `resolved_n96_bc.json.gz`, `selftest_output.txt`, `manifest.json`.

## Reproducing verification

```bash
./verify.sh
```

Requires only Python 3 standard library. To recompile `data/solve_fixed.cpp.gz`:

```bash
gzip -dc data/solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp solve_fixed.cpp $(pkg-config --cflags --libs fftw3) -lm -o solve_fixed
./solve_fixed selftest
```
