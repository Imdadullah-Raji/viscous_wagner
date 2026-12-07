# Resolving the early kernel: singular or finite at u → 0? Test design

2026-12-08 02:38: **F1 DONE** (analysis/early_resolve.py); **F2 full run RUNNING on cfd-test** (`~/cases/ztp_ratestep/rs_da0.5_tau2e-4_F2`, 8 ranks, F2.pid). Earlier status (12-07 17:00): **F1 production rate step RUNNING on cfd-test** (`~/cases/ztp_ratestep/rs_da0.5_tau2e-4_F1`, 8 ranks --oversubscribe, `PHASES="1e-6:0.0202:0.0202"`, pidfile F1.pid, log F1.run.log; ~1.5 s/step, ETA ~8–9 h). Local F1 bench: 1.87 s/step (500 steps, max Co 0.014). F2: mapFields from E800 segfaulted; re-mapped from converged F1 (`_mapsrc_F1`), chain `ell_wallref/run_early_F2.sh` (log early_F2.log, pid early_F2.pid) running on local since 16:50: steady → frame base → rate step → 500-step bench. F2 production machine not chosen. The user chose u = 0.02 as the end and the
finer mesh (F2) planned from the start.

### Build state (2026-12-07 11:25)
- Meshes: `static_airfoil/zero_thickness_plate/meshes/ell_nnu800_nmu300_h0.00434_re500.msh` (F1) and
  `..._nmu340_h0.00217_re500.msh` (F2).
- Steady cases (built, not mapped, not run): `zero_thickness_plate/ell_wallref/steady_aoa0_F1`, `steady_aoa0_F2`.
- **checkMesh skewness: E800 3.8, W2 8.6, F1 51 (12 faces), F2 101 (22 faces).** All the skewed faces lie on y = 0
  within 1.5e-6 of the two edges, where the elliptic coordinates degenerate. That is about 500× smaller than √(νu) at
  u = 3e-4. W2 had the same kind (2 faces) and agreed with E1120 to 0.1 %. Accepted; checks 1–2 of §5 would expose any
  damage.
- `make_ratestep.sh` has a `T0=` option. The default is byte-identical to the R5 coded block (diffed).

## 1. Question

The R5 rate-step readings start at u = 0.0075 and rise steeply as u decreases. Over 0.0075 ≤ u ≤ 0.02 (a factor of 2.7)
forms with opposite behaviour at u = 0 fit them equally well:

| form | max error | A_c(0⁺) |
|---|---|---|
| 0.390/√u − 0.210 | 1.4 % | ∞ |
| 0.079 u^(−0.76) + 1.01 | 0.10 % | ∞ |
| 1.318 + 17.41/(1 + u/0.0016) | 0.08 % | ≈ 19 |

On E800 the diffusion layer √(νu) also spans only 1.7–2.8 mid-chord wall cells there. The paper now says that the
u → 0 limit is open (sec_late §scaling). This test should **decide singular against finite**.

## 2. Choosing the smallest age

Three steps fix the smallest resolved age:

1. Find where the candidate curves differ by many times the error bar (about 1–2 %, the mesh correction).
   - The singular and finite fits *cross* near u = 1e-3, so data down to 1e-3 decide nothing.
   - They differ by 8 % at 7e-4, 18 % at 5e-4, 40 % at 3e-4 and 120 % at 1e-4.
2. The finite form has a corner at u₀ = 1.6e-3 and should flatten below about u₀/5 ≈ 3e-4.
3. The **local exponent p(u) = −d ln Â/d ln u** separates the two without trusting either fit. At u = 3e-4 it is
   0.50 for the singular form and 0.15 for the finite one. At u = 1e-3 the values are 0.51 and 0.34.

**u_min = 3×10⁻⁴.** The derived settings:
- rise time τ ≤ u_min/1.5, so **τ = 2e-4**;
- time step dt = τ/200, so **dt = 1e-6** (R5dt showed that τ/200 and τ/400 agree);
- first wall cell h₁ ≤ √(ν u_min)/4 = 1.9e-4.

## 3. Meshes (ell_mesher.py; nnu = 800, R = 30, mu_max as E800)

| mesh | h1 coef | h1 (mid-chord) | nmu | μ ratio | cells | first wake cell | cells across √(νu) at u = 3e-4 / 1e-3 / 0.0075 |
|---|---|---|---|---|---|---|---|
| E800 (reference) | 0.05 | 2.24e-3 | 210 | 1.0129 | 168,000 | 5.0e-6 | 0.35 / 0.6 / 1.7 |
| W2 (existing) | 0.025 | 1.12e-3 | 240 | — | 192,000 | — | 0.7 / 1.3 / 3.5 |
| **F1** | 0.00434 | 1.94e-4 | 300 | 1.0182 | 240,000 | 3.8e-8 | **4.0** / 7.3 / 20 |
| **F2** (convergence check) | 0.00217 | 9.7e-5 | 340 | 1.0181 | 272,000 | 9.4e-9 | **8.0** / 14.6 / 40 |

- F2 halves the wall cell of F1 at the same μ growth ratio, so the two differ only near the wall.
- The tangential resolution (nnu = 800) is not refined. At u ≥ 0.015, E1120 (which refines every direction) agreed with W2
  (wall-normal only) to 0.1 %. At smaller u that is assumed, not shown.
- **Courant at the edge cells.** The first wake cell shrinks as h₁², to 3.8e-8 on F1 and 9.4e-9 on F2. Scaling R5dt (max
  Co 0.037 at dt 1.25e-5 on 5e-6 cells) gives max Co ≈ 0.4 on F1 and ≈ 1.6 on F2 at dt = 1e-6. The plate has run stably
  at Co ≈ 9. Check this in the first minutes of each run; the run_plunge.sh watchdog aborts above 50.

## 4. Runs

Each mesh gets a rate step at **Δα = 0.5°, τ = 2e-4, T_r = 0.5**. This is the same v̇₀ = tan(0.5°)/0.5 = 0.017454 as R5,
so the readings compare directly. The hold outlasts the run, so the incidence reaches only 3.5e-4 rad.

- **Motion start t₀ = 1e-4**, not 0.1: 100 idle steps instead of 10⁵. This needs a `T0` option in make_ratestep.sh.
- **End:** u = 0.02, so t_end = t₀ + τ/2 + 0.02 = 0.0202. That is **20,200 steps at dt = 1e-6**, in one phase:
  `PHASES="1e-6:0.0202:0.0202"`. The overlap at u = 0.0075–0.02 ties the runs to R5, W2 and E1120.
- **Output:** forces every step (writePrecision 12), and fields once, at the end.

**Base flow.** A steady state at α = 0 on each mesh:
- map it from ell_re500/steady_aoa0, using a temp source with only U and p (mapFields FPEs on Cp);
- run 10,000 SIMPLE iterations, then 3,000 tight, as `ell_wallref/run_steady_bases.sh` did for W2 and E1120;
- then make_frame_base.sh, make_ratestep.sh (T0 = 1e-4) and decompose_coded.sh (verify the coded block in every
  processor).

**Cost (estimated from R5dt on machine B, 0.29 s/step at 168k cells):**

| step | estimate |
|---|---|
| steady F1, F2 | about 1 h each (W2 needed 1,309 iterations from the mapped state) |
| rate step F1 | 20,200 × 0.41 s ≈ **2.3 h** (up to 3 h) |
| rate step F2 | 20,200 × 0.47 s ≈ **2.6 h** (up to 3.5 h) |

On machine B the runs go one case at a time, each started by hand; nothing chained.

## 5. Analysis and decision rule (fixed before the runs)

**Readings:** Â_c(u) = (dC_L/dt)/v̇₀ at t = t₀ + τ/2 + u, as in early_kernel.py, with T0 now a parameter.

**Checks, in order:**
1. **Overlap.** At u = 0.015 and 0.02, F1 and F2 must agree with W2 and E1120 to about 0.3 %. Both are about 2 % below
   E800 at u = 0.015.
2. **Convergence.** F1 against F2 at u = 3e-4, 1e-3 and 3e-3. A difference of 1 % or less counts as converged at that
   age. If they differ by more, the smallest *converged* age becomes u_min.
3. **Decision** on F2, wherever F1 and F2 agree:

| local exponent p(u) at the smallest converged age (≈ 3e-4) | verdict |
|---|---|
| p ≤ 0.25 and falling | **finite start**: report A_c(0⁺) ≈ the plateau value |
| p ≥ 0.40 and steady over at least half a decade | **consistent with a singular start**; report the exponent |
| in between | inconclusive at this u_min: next τ = 5e-5 on F2 (F2 resolves down to u ≈ 8e-5) |

A singular start would also predict the coefficient scaling as Re^(−1/2) (diffusive). That is a separate run at another
Reynolds number, not part of this test.

## 6. Paper

- Replace the "open" statement in sec_late (scaling) and sec_early (shape of the early rise) with the verdict.
- Add F1/F2 to the mesh table.
- Extend the readings table (tab:readings) and the early-time panel of fig:scaling down to u_min.

## Open decisions (user)

1. Machine for the two steady bases: local (free after the 2° T_p = 0.1 run ends, about 11:40) or machine B.
2. Go-ahead to start the F1 rate step on machine B (by hand), then F2 after it.
