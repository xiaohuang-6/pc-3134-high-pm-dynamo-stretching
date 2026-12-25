# PC-3134: High-Pm Small-Scale Dynamo Solver Audit, RK3/Tangent-Space Upgrade, and Transient-Relaxation Study

**Submission type:** Partial result (strictly scoped) for [`PC-3134`](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3134) (*Lagrangian theory of Lorentz-force back-reaction in a high-Pm small-scale dynamo*).

**Revision 1 summary:** In response to review (`pc-intake:revision-1`), we (i) audited stationarity across all 48 runs behind the 9 primary non-kinematic cases in the original 100-run archive — finding that $E_b/E_k$ declines between averaging-window halves in **`43/48` runs** — and replaced all "saturated" / "steady-state" labels with explicit drift and regime classifications; (ii) executed **60 new extended simulations** (`data/ext_n64.json.gz`, `T = 46` with weak-seed `seedB = 0.03` controls; `data/ext_n96_a.json.gz` and `data/ext_n96_c.json.gz`, `T = 26`; `failed = 0`), revealing dramatic post-`t = 14–20` relaxation from the `seedB = 0.3` overshoot (e.g., `case 31`, `Pm = 8, nu = 0.045`, drops from `0.479` over `t = [6, 18]` to `0.220` at `t = 46`, crossing weak-seed `case 131` at `0.229`); and (iii) reframed the stationary induction balance as a **consistency check** (not a prediction), reported its error for **all 9 primary cases** (plus matched-endpoint and extended late windows), and withdrew the claim that $\zeta_{B,w}/\lambda_1 \to 1.00$ is an established monotonic limit.

**Shared `fam00` lineage disclosure:** The original `solve.cpp` packaged for `PC-3134` (`sha256: 098afe8ab631060429218c6ac3f72334049adcb5c4e5c5eba13a129b857e1698`, 14,881 bytes) is **byte-identical** to the shared `fam00` 3D pseudospectral solver audited in [`PC-10640` (#7319)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7319), [`PC-7947` (#7332)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7332), [`PC-12231` (#7333)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7333), [`PC-11217` (#7342)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7342), [`PC-6740` (#7347)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7347), and [`PC-2729` (#7353)](https://github.com/OpenRSI-Foundation/physics-commons/issues/7353). This package adapts the verified 3rd-order Williamson RK3 dissipative-step fix from `PC-11217` to incompressible MHD with RK3 cubic-Lagrange $3\times 3$ tangent-space diagnostics.

## Key results

1. **Solver audit & RK3/Lagrangian upgrade ([`data/solve_fixed.cpp.gz`](data/solve_fixed.cpp.gz)):**
   - **Shared `fam00` defect #1 (fixed):** Upgrading cumulative dissipation integrals (`vis`, `res`, `fric`, plus `int_work`) from 1st-order forward Euler to matching 3rd-order Williamson RK3 yields exact $O(\Delta t^3)$ convergence (`8.001×`, `8.007×` vs FE `1.978×`, `1.995×`), **`1091.8×` lower error** at `n = 32, dt = 0.005`, and **`76.23×` lower total** (`661×` kinetic, `72.3×` magnetic) error on deterministic `n = 48` with **bit-for-bit identical** field states (`|dEk| = |dEb| = 0.0`). In forced `n = 32` tests, FE suffers accidental sign cancellation at `dt = 0.01` (`-1.34e-6`), bouncing **16.8× worse** at `dt = 0.005` (`-2.25e-5`), whereas RK3 converges smoothly (`9.11×`, `7.61×`).
   - **Shared `fam00` diagnostic #2 (`round(|k|)` binning bias):** `round(|k|)` shell sums undercount exact Parseval viscous dissipation by **`2.5%–4.2%`** in the original `kf = 2.5` archive (`eps_bin_u / (dvis/dt) in [0.95828, 0.97520]`) and **`6.7%–12.0%`** at `kf = 1.5` (`0.8796–0.9332` in the resolved runs); Ohmic binning undercounts by `0.2%–3.6%`.
   - **Shared `fam00` convention #3 (`Pi_below_forcing = -trueLow`):** Negative across all 16 original `(case, n)` groups (`-0.00554` to `-0.00119`), reflecting weak upscale transfer into $k < k_f - 0.6$ balancing low-$k$ drag and viscous damping.
   - **PC-3134 Lagrangian upgrade:** $4\times 4\times 4$ cubic-Lagrange interpolation of exact spectral $\nabla\mathbf{u}$ reduces peak gradient error by `4.56×–10.0×` vs trilinear FD (`n = 48`: `1.17%` vs `7.57%`, `6.47×`). Across all 100 original resolved runs: `herm <= 1.43e-16`, `div_u <= 7.77e-16`, `div_b <= 2.55e-16`, Parseval `<= 2.46e-13`, `max|sum(TL_k)+work_x| = 0.00`, `|sum(lyap)| <= 5.17e-7`, `zeta_id_err <= 1.14e-13`, `max|det(F)-1| <= 9.19e-4`, and `max|budget_error| <= 1.09e-4` (resolved cases). On the 9 primary cases, paired `orig_tr_mean` differs from cumulative Benettin `lyap1` by `-2.68%` to `+7.72%` (while missing $\lambda_2, \lambda_3$, Cauchy–Green FTLEs, and $\tau_\eta$ normalization).

2. **Forensic audit of the original 512-run archive (`orig_results_0..3.json.gz`):**
   - All `512/512` runs completed (`failed = 0`, `div_max <= 1.116e-15`, `max|budget_error| = 7.202e-3`), **but `0/16` `(case, n)` groups resolve $k_{\eta,B} = \mathrm{Pm}^{1/2} k_\eta$** (`k_max/k_eta_b in [0.217, 0.931]`; `15/16` have `tail_k2Eb >= 0.9244`).
   - `seedB = 1e-4` runs at `Pm = 4, 8` do not saturate by `t = 35` (`Eb/Ek = 0.00030` and `0.00864` at `n = 96`). Resistive truncation at `n = 72` inflates kinematic `gamma_early` by **`+11.7%` (`Pm=8`), `+25.9%` (`Pm=16`), `+19.5%` (`Pm=32`)**, shifts `cases 5–7` `stretch_work` by `+20.2%` to `+47.4%` (`n = 72 -> 96`), and collapses `eps_eta` from `0.110 -> 0.055` (`Pm = 4 -> 32, n = 96`), producing a spurious `q50` rise at `n = 72` (`0.448 -> 0.491`).

3. **Stationarity audit of the 100-run resolved archive (`k_max/k_eta_b = 1.37–2.70` on 9 primary non-kinematic cases):**
   - **No primary case in the original 100-run archive is established as steady-state.** Comparing second-half to first-half window means, $E_b/E_k$ **declines in `43/48` runs** (`-50.3%` at `Pm=1`, `-26.9%` at `Pm=2`, `-14.9%` to `-24.3%` at `Pm=4`, `-10.8%` to `-15.6%` at `Pm=8`, and `-0.9%` group-mean / `+1.3% ± 8.7%` per-run at `Pm=16, T=14`).
   - **`case 10` (`Pm = 1, nu = 0.030`) is subcritical / decaying:** its paired kinematic control (`case 13`) gives `gamma_Eb = -0.0576 ± 0.0178` (`4/4` negative).
   - **All-9 stationary balance consistency check (not a prediction):** Evaluating the stationary identity $\varepsilon_\eta / (2 E_k \lambda_1)$ with *measured* $\varepsilon_\eta, E_k, \lambda_1$ produces errors ranging from **`+39.95%` (`Pm=1`) to `-2.54%` (`Pm=16`)** over the original `t >= t_stat` windows (and `+44.44%` to `-0.78%` over matched `t > t_stat` Lyapunov endpoint windows).

| Case (`n`) | `Pm` | `nu` | `Rm_L` | `dec/tot` | `Eb/Ek` `h1 -> h2` (`d_grp`) | `Eb/Ek` (`t>=t_stat`) | `ee/(2Ek*l1)` (`err%`) | `zBw/l1` (`t>=t_stat` / `t>t_stat`) | Label (original archive) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 10 (64) | 1 | 0.030 | 28.9 | 8/8 | 0.079 → 0.039 (`-50.3%`) | 0.0591 ± 0.0074 | 0.0826 (`+39.95%`) | 1.359 / 1.380 | subcritical decaying |
| 11 (64) | 2 | 0.030 | 54.5 | 7/8 | 0.193 → 0.141 (`-26.9%`) | 0.1674 ± 0.0157 | 0.2098 (`+25.35%`) | 1.232 / 1.243 | transient decaying |
| 12 (64) | 4 | 0.030 | 101.4 | 8/8 | 0.355 → 0.276 (`-22.3%`) | 0.3152 ± 0.0189 | 0.3661 (`+16.15%`) | 1.101 / 1.107 | transient decaying |
| 30 (64) | 4 | 0.045 | 68.1 | 4/4 | 0.324 → 0.245 (`-24.3%`) | 0.2790 ± 0.0261 | 0.3439 (`+23.27%`) | 1.193 / 1.200 | transient decaying |
| 20 (96) | 4 | 0.030 | 100.8 | 4/4 | 0.410 → 0.317 (`-22.8%`) | 0.3636 ± 0.0295 | 0.3988 (`+9.68%`) | 1.052 / 1.049 | transient decaying |
| 42 (96) | 4 | 0.020 | 151.7 | 3/4 | 0.452 → 0.385 (`-14.9%`) | 0.4189 ± 0.0326 | 0.4410 (`+5.28%`) | 1.045 / 1.034 | transient decaying |
| 31 (64) | 8 | 0.045 | 125.5 | 4/4 | 0.526 → 0.444 (`-15.6%`) | 0.4791 ± 0.0249 | 0.5149 (`+7.47%`) | 1.017 / 1.020 | transient decaying |
| 22 (96) | 8 | 0.030 | 190.3 | 3/4 | 0.601 → 0.536 (`-10.8%`) | 0.5688 ± 0.0485 | 0.5632 (`-0.99%`) | 1.005 / 0.986 | transient decaying |
| 32 (96) | 16 | 0.045 | 240.7 | 2/4 | 0.754 → 0.748 (`-0.9%`) | 0.7512 ± 0.0390 | 0.7321 (`-2.54%`) | 0.999 / 0.951 | unverified (`T=14`, 4 reps) |

   - **Note on `zBw/l1` near `1.00`:** Values near `1.00` appear only as an empirical observation in the two highest-`Rm_L` short-window runs (`case 22`: `1.005` over `t >= 4`, `0.986` matched `t > 4`; `case 32`: `0.999` over `t >= 4`, `0.951` matched `t > 4`, where excluding the transient `t = 4` snapshot shifts the ratio down by `0.048`). It is **not** an established monotonic limit.

4. **Extended stationarity & weak-seed bracket runs (`60` new runs, `data/ext_n64.json.gz`, `data/ext_n96_a.json.gz`, `data/ext_n96_c.json.gz`):**
   - All `60/60` completed (`failed = 0`, `unreached = 0`, `herm <= 1.37e-16`, `div_u <= 8.56e-16`, `div_b <= 3.27e-16`, `parseval <= 1.12e-13`, `tl_err = 0.00`, `lyap_sum <= 4.41e-8`, `zeta_err <= 5.19e-14`, `detF <= 1.25e-4`, `max_bud <= 2.14e-4` at `n=64, T=46` and `<= 7.80e-5` at `n=96, T=26`). `case 10` rep 0 matches the archive bit-for-bit up to `t = 20`.
   - **Extended trajectories refute premature steady-state and `zBw/l1 -> 1` claims:** Every extended run relaxes far below its archived `t = [4, 14]` / `[6, 20]` mean, and `zBw/l1` **rises** as the `seedB = 0.3` overshoot decays:
     - `case 10` (`Pm = 1, T = 46`): decays to `0.004` (`zBw/l1 = 1.433` in `t >= 30`, matching kinematic `1.428`).
     - `case 11` (`Pm = 2, T = 46`): still decaying (`0.073` at `t = 46`, `7/8` declining in `t >= 30`); weak-seed `111` rises to `0.011`.
     - `case 12` (`Pm = 4, nu = 0.030, n = 64, T = 46`): `t >= 30` mean `0.200 ± 0.026` (`d_grp = +2.4%`, `W/ee = 0.997`, `zBw/l1 = 1.219`, `clL1 err = +15.2%`); weak-seed `112` has reached `0.113` (still growing).
     - `case 30` (`Pm = 4, nu = 0.045, n = 64, T = 46`): `t >= 30` mean `0.175 ± 0.019` (`d_grp = -5.6%`, `W/ee = 0.980`, `zBw/l1 = 1.275`, `clL1 err = +27.9%`); weak-seed `130` at `0.037` (still growing).
     - `case 31` (`Pm = 8, nu = 0.045, n = 64, T = 46`): drops from `0.436` (`t = 18`) to **`0.220` at `t = 46`**, crossing weak-seed `case 131` (**`0.229`** at `t = 46`, `zBw/l1 = 1.172`, `clL1 err = +18.6%`).
     - `case 20` (`Pm = 4, nu = 0.030, n = 96, T = 26`): `t >= 16` mean `0.252 ± 0.004` (`d_grp = -2.9%`, `W/ee = 0.982`, `zBw/l1 = 1.185`, `clL1 err = +18.7%`).
     - `case 42` (`Pm = 4, nu = 0.020, n = 96, T = 26`): `t >= 16` mean `0.335 ± 0.006` (`d_grp = +2.0%`, `W/ee = 1.006`, `zBw/l1 = 1.072`, `clL1 err = +4.9%`).
     - `case 22` (`Pm = 8, nu = 0.030, n = 96, T = 26`): drops from `0.569` (`t = [4, 14]`) to **`0.341` at `t = 26`** (`4/4` declining in `t >= 16`, `-14.9%`, `zBw/l1 = 1.085`, `clL1 err = +8.4%`).
     - `case 32` (`Pm = 16, nu = 0.045, n = 96`): extension timed out at 30 min under `visc_cfl = 1.0`; remains **unverified for stationarity beyond `t = 14`**.

5. **Qualitative stretching & Lorentz-work diagnostics (transient/paired comparisons):**
   - Comparing kinematic controls vs the short-window non-kinematic runs (`t = [4, 14]` / `[6, 18]`) still clearly separates Ohmic power diversion (`tau_eta` lengthening) from intrinsic quenching and alignment shifts (e.g., at `Pm = 16, n = 96`, `lambda_1` drops `-40.9%`, `lambda_1*tau_eta` drops `-24.5%`, and `zeta_{B,w}*tau_eta` drops `-49.7%`, `2.03×` larger; `<s_1>_B`: `0.710 -> 0.585`, `<(bhat·e_1)^2>_B`: `0.544 -> 0.425`, `<(bhat·e_3)^2>_B`: `0.101 -> 0.199`), while in extended runs the magnitudes shrink proportionally with the lower `Eb/Ek` (see `proof.md`).
   - Folded-sheet anisotropy $k_\perp/k_\parallel$ increases from `2.91` (`Pm = 1`) to `5.13` (`Pm = 16`), matching kinematic controls (`2.96–5.27`), so it reflects Batchelor scale separation rather than Lorentz-force growth. Intermediate-scale positive Lorentz work `TL_mid` declines as the `seedB = 0.3` overshoot relaxes (`case 22`: `+0.0164 -> +0.0103`; `case 20`: `+0.0085 -> +0.0041`; `case 31`: `+0.0110 -> +0.0038`; `case 12`: `+0.0057 -> +0.0018`; `case 11`: `+0.0002 -> -0.0018`), while cutoff recoil `TL_high` remains small when resolved (`+0.0003` to `+0.0013` vs `+0.0103` at `n = 48`).

## Scope limitations (what remains open)

- Strictly a **partial result**: no first-principles analytical derivation of $\lambda_1^{\mathrm{sat}}(\mathrm{Re}, \mathrm{Pm})$ or $f_{\mathrm{ohm}}(\mathrm{Re}, \mathrm{Pm})$ is claimed, and **no claim of a universal $\zeta_{B,w}/\lambda_1 \to 1$ lock-in or stationary `Eb/Ek` prediction is made**.
- True long-time stationarity (with weak-seed convergence) is **not** yet reached across the resolved `n = 64–96` parameter grid: `case 10` is subcritical, `cases 11, 22, 31` still decay at `T = 26–46`, `cases 12, 20, 30, 42` show late-window `|d_grp| <= 5.6%` without full weak-seed convergence, and `case 32` (`Pm = 16, n = 96`) remains unverified beyond `t = 14`.
- All resolved runs are at low fluid Reynolds numbers ($\mathrm{Re}_L = 15.0\text{--}37.9$, `kf = 1.5, drag = 0.0`, `4–8` realizations), below inertial-range and plasmoid-tearing regimes (`Galishnikova et al. 2022`).

## Repository layout

- `verify.py` / `verify.sh`: pure Python 3 stdlib verifier (manifest SHA-256 for 31 files, `fam00` lineage, `selftest`, 512-run original audit, 16 differential checks, 100-run resolved invariants, all-9 drift & consistency-check audit, kinematic `gamma_Eb`, 60-run extended stationarity invariants & late-window checks, `14/14` fail-closed tamper tests).
- `check_output.txt`: deterministic output of `./verify.sh` (byte-identical across 2 consecutive runs).
- `summary.json`: machine-readable summary including `stationarity_audit` and `extended_stationarity`.
- `proof.md`: complete technical analysis, revision tables, and verified references.
- `log.md`: chronological audit, revision-1 extension compute, and packaging log.
- `manifest.json`: SHA-256 and byte sizes of repository deliverables.
- `data/`: original `solve.cpp.gz`, `solve_fixed.cpp.gz`, `orig_results_0..3.json.gz`, `orig_quick_n24_t0/t2.json.gz`, `diff_*.json.gz`, `resolved_n64.json.gz`, `resolved_n96_a.json.gz`, `resolved_n96_bc.json.gz`, **`ext_n64.json.gz`, `ext_n96_a.json.gz`, `ext_n96_c.json.gz`**, `selftest_output.txt`, `manifest.json`.

## Reproducing verification

```bash
./verify.sh
```

Requires only Python 3 standard library. To recompile `data/solve_fixed.cpp.gz`:

```bash
gzip -dc data/solve_fixed.cpp.gz > solve_fixed.cpp
g++ -O3 -std=c++17 -fopenmp solve_fixed.cpp `pkg-config --cflags --libs fftw3` -lm -o solve_fixed
./solve_fixed selftest
```
