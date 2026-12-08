# Resolving the early kernel: singular or finite at u → 0? Test design

2026-12-08 06:06: **F2 DONE**; results and verdict in §7. Earlier: 2026-12-08 02:38: **F1 DONE** (analysis/early_resolve.py); **F2 full run RUNNING on cfd-test** (`~/cases/ztp_ratestep/rs_da0.5_tau2e-4_F2`, 8 ranks, F2.pid). Earlier status (12-07 17:00): **F1 production rate step RUNNING on cfd-test** (`~/cases/ztp_ratestep/rs_da0.5_tau2e-4_F1`, 8 ranks --oversubscribe, `PHASES="1e-6:0.0202:0.0202"`, pidfile F1.pid, log F1.run.log; ~1.5 s/step, ETA ~8–9 h). Local F1 bench: 1.87 s/step (500 steps, max Co 0.014). F2: mapFields from E800 segfaulted; re-mapped from converged F1 (`_mapsrc_F1`), chain `ell_wallref/run_early_F2.sh` (log early_F2.log, pid early_F2.pid) running on local since 16:50: steady → frame base → rate step → 500-step bench. F2 production machine not chosen. The user chose u = 0.02 as the end and the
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

## 7. Results (2026-12-08; F2 finished on cfd-test at 06:06, 20,200 steps, max Co 0.022)

Data: `ratestep/rs_da0.5_tau2e-4_F{1,2}_cfdtest`. Readings from `analysis/early_resolve.py`.

| u | F1 | F2 | F2/F1 − 1 | p(u) F1 | p(u) F2 |
|---|---|---|---|---|---|
| 3e-4 | 25.01 | 22.10 | −11.6 % | 0.45 | 0.36 |
| 5e-4 | 19.59 | 18.18 | −7.2 % | 0.51 | 0.41 |
| 1e-3 | 13.57 | 13.23 | −2.5 % | 0.55 | 0.50 |
| 2e-3 | 9.173 | 9.134 | −0.43 % | 0.57 | 0.56 |
| 3e-3 | 7.260 | 7.255 | −0.07 % | 0.58 | 0.56 |
| 1e-2 | 3.656 | 3.658 | +0.04 % | 0.54 | 0.55 |
| 0.0195 | 2.609 | 2.608 | −0.02 % | | |

**Check 1, overlap.** F1 and F2 agree with each other to 0.04 % for u ≥ 5e-3, and lie 0.2–0.3 % below E800 R5 at
u = 0.015–0.02. They are 1.3–1.6 % *above* W2 R10. The premise of the check (W2 and E1120 are the converged values) was
wrong: W2 R10 is the low outlier, as F1 had already shown. E1120 R10 forces are still on the remote and were not compared.

**Check 2, convergence.** Fails at 3e-4 (−11.6 %) and 1e-3 (−2.5 %); passes at 2e-3 (−0.43 %) and 3e-3 (−0.07 %).
Interpolating, the 1 % line is at u ≈ 1.5e-3, so **u_min ≈ 1.5e-3**, not 3e-4. F2 has 8 cells across √(νu) at
u = 3e-4 and is still 12 % off F1, so the wall-normal resolution of the diffusion layer is not obviously what is missing;
F1 → F2 also shrinks the edge (first wake) cells by 4×, and the two cannot be separated with these meshes.

**Check 3, decision at u_min ≈ 1.5e-3.** On F2, p = 0.53–0.62 over u = 2e-3 to 1e-2 (0.7 decade). By the letter of the
rule that is "consistent with a singular start". But the rule was set for u ≈ 3e-4, where the two candidate forms differ
by 40 %; at 1.5e-3 they differ by about 10 %, and the same exponent range was already seen on E800. Below u_min the
refinement lowers Â_c and lowers p (0.45 → 0.36 at 3e-4), i.e. it moves *toward* a finite start. **Verdict: the
t → 0 limit is still open; the test resolved the kernel down to u ≈ 1.5e-3, not 3e-4.** The pre-registered "next τ = 5e-5
on F2" branch does not apply (it assumed F1 and F2 agree at 3e-4); the next step would be a third mesh, and one that
separates wall-normal from edge refinement.

## 8. Early-time amplitude linearity (fixed before the run, 2026-12-08)

**Why.** Every early-kernel rate step ran at 0.5°. Linearity was tested at early times only with R10L/R10 (E800), which
covers u ≥ 0.015, where the two agree to about 1e-4. The steep rise lives at u = 2e-4–0.015 and has never been tested in
amplitude. Graham (JFM 133, 1983) shows that sharp-edge starting flow can carry a non-analytic, amplitude-dependent early
term (∝ (sin α)^{5/3} t^{-1/3} for an impulsive start); his analysis says a rate step should not have one (convection
dominates and the circulatory lift grows linearly in t), but that is inviscid and untested here.

**Run.** `ratestep/rs_da1_tau2e-4_F2`: the F2 rate step at Δα = 1°, otherwise byte-identical to the 0.5° F2 case
(same mesh, τ = 2e-4, dt = 1e-6, t0 = 1e-4, 8 ranks on cfd-test, to t = 0.0202). Launched 2026-12-08 15:39 local
(cfd-test, `~/cases/ztp_ratestep`, pidfile F2L.pid, log F2L.run.log). The 0.5° twin took 34,000 s (9.4 h) on the same machine, so expect about 01:15 on 12-09.

**Analysis.** `analysis/early_linearity.py`: d(u) = Â(1°)/Â(0.5°) − 1, each reading divided by its own hold rate.

**Decision rule.**
| result | verdict |
|---|---|
| \|d\| ≤ 1e-3 for all u in [3e-4, 0.015], joining R10L's ~1e-4 at 0.015 | **linear** at early times: the kernel (and its open u → 0 limit) is a linear object |
| \|d\| > 1e-3 somewhere, growing as u falls | **nonlinear early term**; next: a 2° twin, to measure how d scales with amplitude (α² = analytic cubic; α^{2/3} = Graham-type non-analytic) |

The comparison is on one mesh, so it tests the linearity of the discrete system: the 12 % mesh error at u = 3e-4 is common to
both runs and cancels to first order.

### 8.1 Result (2026-12-09): LINEAR

The 1° run finished cleanly (t = 0.0202, max Co 0.022) and is in `ratestep/rs_da1_tau2e-4_F2_cfdtest`.

| u | 2e-4 | 3e-4 | 5e-4 | 1e-3 | 2e-3 | 5e-3 | 0.01 | 0.019 |
|---|---|---|---|---|---|---|---|---|
| d = Â(1°)/Â(0.5°) − 1 (h = 1e-5) | −1.3e-4 | +4.6e-4 | +9.0e-4 | +1.3e-4 | −2.6e-4 | −2.8e-4 | −1.25e-3 | +4.5e-4 |
| lift increment since end of rise, rel. diff | | | +1.4e-4 | +3.2e-4 | +1.2e-4 | −7.0e-5 | −7.7e-5 | −6.1e-5 |

- The readings at the tabulated ages agree to better than 1e-3. The one exception is u = 0.01, at 1.25e-3, which is a noise point. The increment column carries no differencing noise and agrees to 3e-4 or better everywhere. C_L/v̇₀ agrees to 5e-6.
- Some isolated spikes in d go up to 4e-2 at u ≥ 1e-3. They are **differencing noise, not physics**:
  - Â ≈ 3–5 there, so a 1e-6 wiggle in C_L becomes about 2 % in a central difference with h = 1e-5.
  - The spikes shrink as the stencil widens: max|d| on [5e-3, 0.019] is 6.2e-2 at h = 1e-5, 5.5e-3 at h = 1e-4, and 7.3e-4 at h = 5e-4.
- d shows no trend as u falls: it does not grow toward u → 0.

**Verdict:** the early-time response is linear in amplitude to about 1e-3, from u = 2e-4 up to 0.02. With R10L/R10 (about 1e-4 for
u ≥ 0.015), this gives **linearity in amplitude over the whole record, from u = 2e-4 to the final value, at Δα ≤ 1°**. No
Graham-type non-analytic term is visible, consistent with his rate-step analysis. The 2° twin is not needed.

Caveat for the paper: below u ≈ 1.5e-3 the kernel *value* is not mesh-converged (§7). Linearity is shown on the F2
discretisation, and the mesh error cancels between the twins.

## Open decisions (user)

1. Machine for the two steady bases: local (free after the 2° T_p = 0.1 run ends, about 11:40) or machine B.
2. Go-ahead to start the F1 rate step on machine B (by hand), then F2 after it.
