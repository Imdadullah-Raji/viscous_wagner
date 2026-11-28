# Small-amplitude ramp design for the viscous indicial response (ZTP, Re 500)

2026-10-22: written as a design note, sizing the runs before any were made.  Numbers come from
`analysis/pitchup_design.py` (full table: `analysis/pitchup_design.txt`).
**2026-10-31: the plunge part of the campaign is done.  Results are in §12.**  Cases, scripts and analysis now live in
`Thesis/moving_airfoil/` (`pitchup/` is a symlink to it).  Pitch runs are deferred.

## 1. What is being measured

The steady viscous flow at α₀ = 0 is the base flow, thick boundary layer and all.  A small motion makes a small
perturbation; while its quadratic terms are negligible it obeys the **linearised Navier–Stokes equations about
that base flow**: viscous, linear, time-invariant.  The lift history is then a convolution with the flow's own
indicial functions, which are what the programme wants (the *viscous* Wagner function).

- From α₀ = 0 the plate is symmetric, so ΔC_L is an **odd** functional of the motion: the quadratic terms
  vanish, and the first nonlinear correction is cubic (∝ Δα²).  Drag is even, so its leading response is
  quadratic: it is not covered by this design.
- The end state is known exactly: ΔC_L(∞) = a1·Δα + a3·Δα³ from the tight static fit (a1 = 4.93491,
  a3 = −12.806).  Every run must reach it.

**There are two indicial functions, not one.**  A rigid plate's motion has two inputs: the incidence α(t) and
the pitch rate q(t) = θ̇ (referred to a fixed point).  In the linear viscous problem

  ΔC_L(t) = ∫ A_α(t−τ) α̇(τ) dτ + ∫ A_q(t−τ) q̇(τ) dτ.

A_α is the viscous Wagner function.  A pitch ramp about any pivot excites **both** kernels, and moving the pivot
just reshuffles them (a pivot shift is a plunge).  So one pitch run cannot isolate A_α.

## 2. Plunge is the clean Wagner problem

A **plunge-velocity ramp** with no rotation, ḣ(t) = −U·Δα·s(t), changes the incidence uniformly with no
pitch rate: α = Δα·s(t), q = 0.  It isolates A_α exactly.

In the body's frame a plunge *is* a time-varying freestream direction.  It is the transient version of the
steady campaign's trick of rotating the freestream.  But imposing it that way, by changing `freestreamValue`
on a fixed mesh, is **wrong during the ramp**, and **not** because the change "propagates inward".  In
incompressible flow, the pressure solve transmits a change of boundary flux everywhere at once.

The real problem is the frame acceleration.  In the body frame the far-field pressure is p∞ = −ρ·ḧ·y, a
gradient across the whole 60-chord domain.  `freestreamPressure` fixes p = 0 on the outflow arc, which
contradicts it.  At peak ḧ = 1.875·U·tanΔα/T_p ≈ 0.16 (Δα = 0.5°, T_p = 0.1), the mismatch is
O(ρ·ḧ·R) ≈ 5, against a near-field added-mass load of C_L,nc ≈ 0.26.

In the inertial frame, with the mesh moving, the far field is genuinely a uniform stream at p ≈ 0, so the
existing boundary conditions are right.  (Correction, 2026-10-22: an earlier version of this paragraph gave
the "propagates inward" reason.)

**Far-field boundary conditions under plunge** (v14 source checked):
- `freestreamVelocity` and `freestreamPressure` blend Dirichlet and Neumann smoothly, with weight
  0.5 ∓ 0.5·(U·n)/|U|.  The weight uses the **absolute** velocity U, not the flux or the mesh velocity.
- U is absolute in OpenFOAM's moving-mesh formulation.  The far-field fluid is a uniform stream (1, 0)
  regardless of what the plate does, so `freestreamValue (1 0 0)` and p = 0 stay correct as the boundary
  translates.  A uniform stream is invariant under translation, just as the O-grid's direction-free boundary
  made it invariant under rotation.
- The boundary moves through the fluid at |ḣ| ≤ 0.0087 (0.5°).  So near the top and bottom of the circle,
  where U·n ≈ 0, there is a small relative flux.  That is where the weights are ≈ 0.5 (mixed) anyway.
- The plate stays at the centre of the mesh, because the whole mesh moves.  The finite-domain error is the
  steady one (circulation ~ Γ/2πR), plus a confinement correction to the added mass of order
  2(c/2R)² ≈ 6e-4.

A pitch run then supplies the second kernel: plunge gives A_α, pitch about one pivot gives A_q.  A third run
about a different pivot is a **prediction test** with no free parameters.  It is the strongest evidence of
linearity available.

## 3. Profile: smootherstep

s = x³(6x² − 15x + 10), x = t/T_p.
- C² continuous: s, ṡ and s̈ are all zero at both ends, so the added-mass load starts and ends smoothly.
- Finite duration: a clean hold window follows.
- Already implemented and verified in `libsmootherstepMotion.so` (step_input_aoa).
- Peak rate: ṡ = 1.875/T_p.

Rejected:
- **Half-cosine:** s̈ jumps at the ends, giving step changes in the added-mass load.
- **tanh:** never finishes (as the plan states it).
- **Eldredge:** fine, but parametrised for large-amplitude ramp-and-hold, and has no advantage here.

**Start at t = 0.1, not at t = 0.**  Start from the tight converged 0° steady fields, U, p **and phi**.  The
start is then consistent and needs no dt 4e-5 startup stage.  A short quiet stretch before the ramp shows the
zero baseline in the force record.

## 4. The constraint: nonlinearity, set by the pivot

Quasi-steady thin-airfoil bookkeeping, used only for sizing:
- **LE suction parameter** A0 = θ + θ̇(½ − x_p): this governs leading-edge separation, the plate's dominant
  nonlinearity, because the edge is sharp.
- **¾-chord incidence** α¾ = θ + θ̇(¾ − x_p): the quasi-steady lift input.

Nonlinearity proxy: |a3/a1|·A0², with |a3/a1| = 2.595.  This gives **1 % at A0 = 3.56°** and **0.1 % at
1.12°**.  It is a proxy and has to be checked by the Δα/2 run (§7).

Δα = 0.5°:

| motion | T_p | peak θ̇ | A0 peak | α¾ peak | NL proxy | peak C_L,nc | ΔC_L(∞) |
|---|---|---|---|---|---|---|---|
| plunge     | 0.05 | 0     | 0.50° | 0.50° | 0.02 % | 0.51  | 0.043 |
| pitch c/2  | 0.05 | 0.327 | 0.50° | 4.94° | 0.02 % | 0.51  | 0.043 |
| pitch c/4  | 0.05 | 0.327 | 4.94° | 9.63° | 1.9 %  | 8.15  | 0.043 |
| pitch LE   | 0.05 | 0.327 | 9.63° | 14.3° | 7.3 %  | 16.1  | 0.043 |
| plunge     | 0.2  | 0     | 0.50° | 0.50° | 0.02 % | 0.13  | 0.043 |
| pitch c/2  | 0.2  | 0.082 | 0.50° | 1.45° | 0.02 % | 0.13  | 0.043 |
| pitch c/4  | 0.2  | 0.082 | 1.45° | 2.61° | 0.17 % | 0.56  | 0.043 |
| pitch 3c/4 | 0.2  | 0.082 | 0.95° | 0.50° | 0.07 % | 0.56  | 0.043 |

What the table shows:
- **The pivot matters more than the amplitude.**  About the quarter chord, a 0.5° ramp in T_p = 0.05 sees an
  instantaneous LE incidence of 4.9°.  About the LE it sees 9.6°: that is the 9.74° NACA ramp's failure
  (effective incidence 23.7°) in small.
- **Mid-chord pivot:** the rate term drops out of A0, and the θ̈ term drops out of the added-mass lift.  It is
  the safest pitch.
- **Plunge:** the nonlinearity proxy depends on Δα only, at any T_p.  The fast ramps that approximate a true
  step are therefore safe only in plunge or mid-chord pitch.
- **The added-mass peak dwarfs the circulatory signal at small T_p:** 0.51 against 0.043 in plunge,
  T_p = 0.05.  This is linear and harmless, but resolving it sets dt.

## 5. Time step and cost

- **dt:**
  - dt_ramp = T_p/200 until T_p + 0.5.
  - Then 1e-3 to t = 2.
  - Then 5e-3 to t = 40.
  - Change dt only between runs/chunks (CLAUDE.md).
  - The steady relation at this mesh is max Co ≈ 2700·dt (tip cells), so ramp dt ≤ 1e-3 keeps Co ≤ 3.
  - Mesh motion changes the relative fluxes. **Bench the peak-rate instant** before committing a matrix.
- **Hold to t = 40.**  The inviscid Wagner function reaches 99 % at about 31 c/U.  The viscous tail is
  unknown and could be slower; ΔC_L(∞) against the static value (§1) shows whether 40 is enough.
- **Cost:** about 9–11k steps per run.  At 0.55 s/step on 6 ranks (static figure, mesh-motion overhead not
  included) that is about **1.5 h per run**.  The 5e-3 tail dominates, so faster ramps add little.
- **The t = 40 tail at dt 5e-3 is an assumption.**  The 15° failure was a strongly unsteady tip.  Here the
  perturbations are 0.5°, the regime in which 9°–12° ran cleanly.

**As run (2026-10-31; supersedes the dt plan above):**
- **Ramp phase, to t0 + T_p + 0.5:** dt 2.5e-4 for T_p = 0.05, and 5e-4 for every other T_p.  At T_p = 0.2 the planned
  T_p/200 would be 1e-3, and a plate-frame ramp at 1e-3 had blown up (§11.1).
- **Then:** dt 1e-3 to t = 2, then **2.5e-3** to t = 40.
- **dt 5e-3 in the hold is unstable,** even in the plate frame, with an odd-even sawtooth.
- **t = 40 is enough to about 4e-4, but the tail has NOT settled** (corrected 2026-10-31; an earlier "1.0001 ×
  static" compared against a rounded 0.04307).
  - Steady SIMPLE on the identical mesh (`tight/re500/steady_aoa0.5`, bit-identical points) gives 0.0430567.  That
    is exactly a1·Δα + a3·Δα³.
  - T_p = 0.05 in wind axes: C_L(30) is −1.5e-3 relative to it.  The record crosses it at t ≈ 35.6.  C_L(40) =
    0.0430735 is **+3.9e-4**, still rising at **+1e-4 per convective time**.
  - Fits extrapolate poorly: 2-exponential fits give limits 0.15–0.4 % above the steady value.  Use the computed
    record.
  - Open question, §12.6: is this an overshoot that later returns, or does the transient solver's long-time limit
    differ from SIMPLE's?
- **Runner:** `run_plunge.sh` reads T_p and t0 from `constant/fvModels`, to place the end of the ramp phase.

## 6. Proposed matrix (Re 500, α₀ = 0, Δα = 0.5° unless stated)

| purpose | runs |
|---|---|
| A_α, the viscous Wagner function | plunge, T_p = 0.05, 0.1, 0.2, 0.5, 1  (5) |
| A_q | pitch about c/2, T_p = 0.1, 0.2, 0.5  (3) |
| prediction test (no free parameters) | pitch about c/4, T_p = 0.2  (1) |
| amplitude linearity | plunge T_p = 0.1 at Δα = 0.25° and 1°  (2) |
| dt convergence | plunge T_p = 0.05 at dt_ramp/2  (1) |

12 runs, about 18–25 h of 6-rank time.  It splits across the three machines.

All the plunge runs must deconvolve to the **same** A_α(t).  That consistency across T_p is the test, rather
than trusting one "fast enough" ramp.

## 7. Acceptance checks

1. **End state:** ΔC_L(t → ∞) = a1·Δα + a3·Δα³ to the noise, in relative-wind axes (§8; for plunge this
   needs the axis change).
2. **Linearity:** the Δα = 0.25°/1° runs scale to the 0.5° run.  The cubic correction from 0.5° to 1° is
   ~0.08 %, so a larger deviation is dynamic nonlinearity.
3. **dt:** the T_p = 0.05 peak and history are unchanged at dt/2.
4. **Deconvolution:** A_α from the five plunge T_p agree.
5. **Prediction:** c/4 pitch = A_α and A_q convolved with its motion.
6. **Early time:** the added-mass peak against Theodorsen's (π/2)·Δα·ṡ in plunge.  This checks the impulsive
   pressure resolution; it is not expected to be exact viscously.

## 8. Implementation notes

- **Motion:** `motionSolver solidBody` on the whole mesh, as in step_input_aoa.  Check the ZTP mesh's cell
  zone name.  The baffles move with the mesh, and the freestream boundary condition stays fixed in the
  inertial frame.
- **No new library is needed, for plunge or pitch.**  In v14, `sixDoFMotion` reads `translation` and
  `rotation` as `Function1`s of time.  `Sept/eldredgeramp` already uses a `coded` rotation, compiled at run
  time, so it works on any v14 machine without rebuilding `libsmootherstepMotion.so`.
  - **Plunge:** the same dictionary with `rotation constant (0 0 0)` and a coded `translation`.  Template:
    `pitchup/dynamicMeshDict.plunge`.  Displacement h = −U·tanΔα·T_p·(x⁶ − 3x⁵ + 2.5x⁴) for x ≤ 1, then
    −U·tanΔα·(t − t0 − T_p/2).
  - **Pitch:** coded rotation (degrees, negative = nose-up) with the smootherstep formula.
  - The ZTP mesh has the cell zone `internal`, so `cellZone internal` works as is.
- **Verify the motion before any flow run** (`moveMesh`, seconds, no flow solve).
  - Check the plate's position at a few times against the formula.
  - **Done for plunge (2026-10-22):** `translation (0 −h 0)` moves every point by −h in y.  It matches the
    formula to 1e-12 relative, is rigid to 4e-14 across all 336 802 points, with no x motion.
  - It is pure rigid motion: no deformation, the far-field boundary moves along.
  - Note: inside a coded Function1, `constant::mathematical::pi` fails to compile (`constant` names the
    Function1 type), so the template uses a literal π.
- **A table would also work, if it is sampled at the time steps.**  The solver sees the mesh only at time
  levels: mesh fluxes come from swept volumes between steps.  So a table with a point at every step gives
  the same discrete motion as the formula.  The coded function is simpler and cannot drift off the time grid.
- **Forces in plunge need a change of axes.**  After the ramp the relative wind is at Δα, and its speed is
  U/cosΔα.
  - forceCoeffs with inertial liftDir = y measures C_y = (C_L cosΔα + C_D sinΔα)/cos²Δα, normalised by U².
  - The C_D sinΔα term is ≈ 0.142 × 0.0087 = 1.2e-3 at Δα = 0.5°, i.e. **3 % of the 0.043 signal.**
  - So record the body-axis force (C_x, C_y), and rotate it in post-processing to the instantaneous
    relative-wind angle atan(ḣ/U), renormalised by the relative speed.
  - Pitch has no such issue: the freestream is fixed, so inertial liftDir is already wind-axis lift.
- **Moments:**
  - For pitch, CofR = the pivot (fixed).
  - For plunge, the body moves away from a fixed CofR.  Correct in post-processing,
    M_LE = M_O − (r_LE(t) × F), with h(t) known exactly.
- **Pressure solve:** use the tight-run tolerances.
  - Write `relTol 0;` in `pFinal`/`UFinal`, with exact case.  The step_input_aoa typo `reltol 0` was silently
    ignored, leaving relTol 0.1 (STEP_INPUT_SUMMARY F9).
  - Validate with `foamDictionary -expand`, not grep.
- **Writes:** keep every write (purgeWrite 0), and add the Courant watchdog from the 11.75° run.  Both are
  lessons from the 15° run.

## 9. Decisions left to you

- Δα (0.5° proposed).
- The T_p set.
- Whether plunge is in: recommended, since it is the only clean A_α.
- The pivot(s).
- Whether Re 700/900 follow.
- The hold length.

## 10. First plunge test (cfd-test, 2026-10-22): lessons

Δα = 0.5°, T_p = 0.1, from the converged 0° state; case `pitchup/plunge_test`, runner `pitchup/run_plunge.sh`.

1. **Wall condition: `noSlip` turned out to be equivalent here; use `movingWallVelocity` anyway.**
   - I first declared the noSlip test invalid, assuming `noSlip` holds the absolute wall velocity at zero.
     **Wrong** (corrected the same night after reading the v14 source).  On a moving mesh, `noSlip` sets the
     wall-NORMAL velocity from the mesh flux (n·meshPhi/|Sf|), so nothing passes through the wall; only the
     tangential component stays zero.  `movingWallVelocity` also gives the wall its tangential velocity.
   - In plunge of the plate at α₀ = 0, and in pitch of any zero-thickness plate (a line rotating about a
     point on itself), the wall velocity is purely normal, so the two conditions coincide.  The two tests
     agree to 3e-5 in C_L through the whole ramp phase.
   - The noSlip-run data (`pull_test_noslip_INVALID/`) are therefore valid despite the folder name.
   - For a thick body, e.g. NACA, the tangential part matters: `movingWallVelocity` stays the default, as in
     Sept/eldredgeramp.
2. **`correctPhi yes` costs about 2× for nothing in pure translation.**  The pcorr solve took 450–490
   iterations per step from an initial residual of 1 (3.2 s/step against 1.5 with it off).  Translation
   leaves the face orientations unchanged, so the flux needs no correction.  Rotation does not: revisit for
   pitch.
3. **The moving mesh costs about 1.6× per step** on cfd-test, 4 ranks (1.5 s/step against 0.93 static).
4. **Restart artifact:** the first forceCoeffs sample of a moving-mesh restart (at the restart time itself)
   was wrong: −0.094 against 0.0361 at the end of the previous phase.  The campaign's loaders keep the LAST
   sample at duplicate times, which would keep the bad value.  For moving-mesh runs, drop the first sample
   of each restart directory.
5. **dt 5e-3 after the ramp blew up** in the first test (not caused by the wall condition, see 1).  A step-to-step sawtooth started at the very first
   5e-3 step (max Co 14.9) and grew until the watchdog stopped the run at t = 2.2 (Co 469).  dt 1e-3 (Co 3)
   was smooth for 1300 steps.  Re-tested with movingWallVelocity.  If 5e-3 still fails, the options are:
   - (a) hold dt ≈ 1e-3 throughout: about 17 h per run to t = 40 on 4 ranks, too costly for 12 runs;
   - (b) after the ramp, when ḧ = 0, **switch to the plate frame**: stop the mesh, add (0, V) to U and V·S_y
     to phi, and set freestreamValue (1, V).  This is a Galilean transformation, exact for constant
     velocity, with no frame-acceleration problem (§2).  The static-mesh runs are stable at dt 5e-3.

## 11. Plate-frame route (A): setup and gotchas (colab, 2026-10-25)

Case `pitchup/plunge_frame`:
- static mesh, the converged 0° base (U, p, phi), plain `noSlip` plate;
- far field `freestreamValue { type timeFunction; function { type coded; … } }` = (1, V·s(t));
- `constant/fvModels`: `acceleration` with frame velocity (0, −V·s(t)).  v14 applies body force −a, with
  a = [U_f(t) − U_f(t−dt)]/dt (source read).

Gotchas:
- **Coded functions refuse to compile as root** ("should not be executed by someone with administrator
  rights").  Colab's ssh login is root, so runs go as user `raji`: `colab/setup_session.sh`, idempotent, run
  once per session.  The Drive sync stays root, because the mount is root-only.
- **decomposePar segfaults** in the destructor of a coded Function1 inside a boundary condition, right after
  writing that field, so every later field (phi) is never decomposed.  `pitchup/decompose_coded.sh` stashes
  the coded block, decomposes with the t = 0 value, then writes the block back into every processor's 0/U.
  - The stash must live **outside 0/**: decomposePar decomposes every file in 0/, `U.coded` included.
- `pgrep -f <script>` from an ssh one-liner matches the one-liner itself, so the sync loop seemed to be
  running and was never started.  It is now tracked with a pidfile.
- Speed: 0.96 s/step on colab with 8 ranks in the ramp phase, against 1.5 for the moving mesh on cfd-test
  (4 ranks).

### 11.1 Plate-frame validation result, and the loss after it (2026-10-25)

- **Validated against the moving-mesh run** (both Δα = 0.5°, T_p = 0.1, dt 5e-4).
  - After the ramp they agree to 3e-6 in C_L (2e-4 relative), and in C_D to 1e-5.
  - Peak 0.27829 against 0.27803, both at t = 0.1510.
  - During the ramp there is a ±1.7e-3 *time shift* of about half a step.  The acceleration model's
    a = [U_f(t) − U_f(t−dt)]/dt is centred at t − dt/2.  Fix if needed: evaluate the frame velocity at
    t + dt/2 in the coded function.
- **Runner bug:** run_plunge.sh did not set `startFrom latestTime`, and make_case.sh writes `startTime 0`.
  Phase 2 therefore restarted the ramp from t = 0 at dt 1e-3.  Fixed: the runner now sets it every phase.
- **New finding from that accident:** the plate-frame RAMP is **unstable at dt 1e-3** (100 steps across
  T_p = 0.1).  Max Co went 2.8 → 4.5 over the ramp, then 68 by t = 0.219.  It was stable at 5e-4.  To
  test before the matrix uses dt_ramp = T_p/200 (= 1e-3 at T_p = 0.2).
- **v14 OVERWRITES a function-object file when a run restarts at the same start time.**  It does not append,
  despite CLAUDE.md's "a retry … appends to that same directory", which came from the dev build.  The
  restart from t = 0 replaced forceCoeffs/0/forceCoeffs.dat, destroying the t = 0–0.7 history on colab.
  - **The Drive sync then copied the truncated file over the good Drive copy** (rsync without versions).
  - Fixed: the sync now uses `--backup --backup-dir=<case>/.sync_versions/<stamp>`.
  - The surviving copy of the ramp (t = 0–0.2635) is local: `pitchup/pull_frame_phase1_t0-0.2635_ONLYCOPY`.
    t = 0.26–0.7 is lost, unless Drive's own version history still has the 09:13 revision.
  - **Recovered, 2026-10-26.**  The solver log `log.run_0.7` on Drive covers the whole phase, t = 0 → 0.7.
    - C_L and C_D parsed from it agree with the surviving file to ≤ 5e-7 (print rounding) at all 528 shared times.
    - They also meet the t = 0.7 restart exactly.
    - The assembled record is `frame_Tp0.1_clean/` (README there).
    - **Lesson: the per-step log is a complete force backup.  Keep logs.**
  - Also found: `pull_frame_final/forceCoeffs/0` was the **aborted** dt 1e-3 restart, with C_L up to 2.44, not
    phase 1.  It has been moved aside.

## 12. Results: plunge campaign (Re 500, E800, plate frame; 2026-10-26 to 31)

Analysis scripts are in `moving_airfoil/analysis/`:
- `plunge_data.py` is the shared loader.  It gives wind-axis lift, rotated by the INSTANTANEOUS angle
  θ = atan(tanΔα·s):  L = (C_L cosθ − C_D sinθ)·cos²θ.  Rotating by the fixed final angle leaves a −1.2e-3 baseline.
- `superposition_check.py`, `deconvolve.py` and `plot_deconv.py`.
- Drive copy: `viscous_wagner_runs/analysis/`.

### 12.1 Runs (all to t = 40, all complete)

| run | Δα | T_p | ramp dt | machine | note |
|---|---|---|---|---|---|
| plunge_da0.5_Tp0.05 | 0.5° | 0.05 | 2.5e-4 | local, 6 ranks | |
| plunge_da0.5_Tp0.05_dtcheck | 0.5° | 0.05 | 1.25e-4 | machine B | dt check |
| frame (T_p 0.1) | 0.5° | 0.1 | 5e-4 | colab | `frame_Tp0.1_clean/`; 0.26–0.7 from the log (§11.1) |
| plunge_da0.5_Tp0.2 | 0.5° | 0.2 | 5e-4 | local | |
| plunge_da0.5_Tp0.5 | 0.5° | 0.5 | 5e-4 | local | |
| plunge_da0.5_Tp1 | 0.5° | 1 | 5e-4 | colab, then cfd-test rerun | colab force files froze on Drive (12.7); rerun = log record to 5e-8 |
| plunge_da0.25_Tp0.1 | 0.25° | 0.1 | 5e-4 | cfd-test, 8 ranks | |
| plunge_da1_Tp0.1 | 1° | 0.1 | 5e-4 | cfd-test, 8 ranks | |

Pitch runs (A_q, the pivot prediction test) are deferred.

### 12.2 dt check (acceptance check 3)

T_p = 0.05 at ramp dt 2.5e-4 against 1.25e-4:
- Peaks 0.5443 against 0.5442.
- During the ramp the differences match a half-step time lag: 1.5e-3 at the peak, 6e-4 just after.  This is the
  acceleration model's t − dt/2 centring (§11.1).
- After the ramp they agree to ≤ 4e-5, i.e. 0.1 %.

### 12.3 Linearity

**Amplitude scaling (homogeneity; check 2).**  T_p = 0.1 at Δα = 0.25°, 0.5° and 1°:

| t | C_L at 0.5° | (2L₀.₂₅ − L₀.₅)/L₀.₅ | (L₁/2 − L₀.₅)/L₀.₅ |
|---|---|---|---|
| 0.15 (peak) | 0.27803 | +8.6e-4 | −2.9e-4 |
| 1 | 0.02995 | −5.3e-4 | +6.4e-4 |
| 10 | 0.04145 | +1.4e-4 | −5.4e-4 |
| 40 | 0.04307 | +1.6e-4 | −5.9e-4 |

- Late time is exactly the static cubic: predicted −¾(a3/a1)Δα² = +1.5e-4 and 3(a3/a1)Δα² = −5.9e-4.
- Their ratio is −3.7, against −4 for Δα² scaling.
- No dynamic nonlinearity is seen above ~0.1 %.  This was tested only at T_p = 0.1; the fastest ramp is untested.

**Convolution consistency (check 4, without deconvolving).**
- If L_k = A ∗ ẋ_k for one kernel A, then L_A ∗ ẋ_B = L_B ∗ ẋ_A for every pair of runs.  No fit is involved.
- All 10 pairs of T_p ∈ {0.05, 0.1, 0.2, 0.5, 1} were tested.  Worst mismatch relative to the signal:
  - ≤ 2.4e-3 for t < 2.5;
  - ≤ 7.8e-4 for 2.5–10.  The largest values are in the T_p = 1 pairs, consistent with that run's different dt history;
  - ≤ 2.2e-5 for t > 10.
- This test is independent of amplitude scaling.  L = f(Δα)·(A ∗ ẋ) would pass it with any f.

### 12.4 The viscous indicial function

**Method** (`deconvolve.py`):
- Model: L_k(t) = m·ẋ_k(t) + ∫ A_c(u) ẋ_k(t − u) du, where A = m·δ + A_c and x = tanΔα·s.
- All five ramps are fitted jointly, by regularised least squares in the time domain.  FFT division was rejected:
  ẋ's spectrum has zeros at ωT_p ≈ 11.5, 18.2, 24.7, …; the records are not periodic; and there is a δ.
- A_c is piecewise linear on 261 nodes.  The penalty is λ∫(A_c″)² dx, with x = ln(u + 0.01).
  - Plain second differences over node index under-penalised the dense nodes and made A_c ring at 0.05–0.2.
- λ was chosen without T_p = 0.5: leave-one-run-out over the other four, taking the largest λ within 10 % of the
  minimum.  The bare minimum lets T_p = 0.05 chase its own non-LTI floor.

**Blind test.**  The kernel fitted to T_p = 0.05, 0.1, 0.2 and 1 predicts T_p = 0.5:
- relative rms 1.1e-4;
- worst error 1.9e-3 of peak, at the end of the ramp and at the solver's dt switches (one Euler step each).

**Result** (`analysis/figs/deconv_indicial.png`, `analysis/deconv/A.dat`):

| t | 0.1 | 0.25 | 0.5 | 1 | 2 | 5 | 20 | 40 |
|---|---|---|---|---|---|---|---|---|
| A_c, viscous (/rad) | 1.92 | 2.53 | 3.10 | 3.57 | 4.04 | 4.52 | 4.88 | 4.936 |
| Wagner, 2πφ | 3.27 | 3.46 | 3.73 | 4.18 | 4.79 | 5.52 | 6.12 | 6.26 |
| ratio | 0.59 | 0.73 | 0.83 | 0.85 | 0.84 | 0.82 | 0.80 | 0.79 |
| A_c/A_c(40) | 0.39 | 0.51 | 0.63 | 0.72 | 0.82 | 0.92 | 0.99 | 1 |
| Wagner φ | 0.52 | 0.55 | 0.59 | 0.67 | 0.76 | 0.88 | 0.97 | 1.00 |

- **Absolute:** A_c is below Wagner at every resolved time.  The ratio rises to 0.85 near t = 1, then relaxes to
  the static ratio 0.79.
- **Normalised:** the viscous response starts lower, about 0.39 of final at t = 0.1 against Wagner's 0.52, and
  crosses Wagner near t ≈ 0.35.  It then settles about 1.5× faster:

  | fraction of final | 0.75 | 0.90 | 0.95 | 0.99 |
  |---|---|---|---|---|
  | t, viscous | 1.2 | 4.3 | 8.1 | 21 |
  | t, Wagner | 1.9 | 6.4 | 13.3 | 31 |

- **Early impulse:** I(0.02) = m + ∫₀^0.02 A_c du = **1.688 ± 0.003**, against 1.634 for thin-airfoil theory.  The
  split between m and A_c is NOT determined (see below).
- **Interpretation, not shown by these data:**
  - The slow start is consistent with thick boundary layers and a diffuse starting vortex.
  - The fast settling is consistent with viscous decay of the starting vortex's downwash, against the algebraic
    tail of Wagner's point vortex.
  - Both need the vorticity fields to test.

**What is not resolved, and why.**
- Every run sees A only through the product Â(ω)·X̂(ω), and |X̂| for the smootherstep rate falls fast with ωT_p:

  | ωT_p | 0 | 5 | 10 | 15 | 20 | 30 | 60 | 100 |
  |---|---|---|---|---|---|---|---|---|
  | \|X̂\| | 1 | 0.62 | 0.081 | 0.037 | 0.012 | 0.002 | 5e-4 | 2e-5 |

  Dense output sampling cannot recover Â where |X̂| is below the error floor (~2e-3 during the ramp).
- For T_p = 0.05 that limits the data to features ≳ 0.01–0.03 wide.  In frequency, a δ and a narrow spike in A_c look
  alike, so the data fix only their sum I.
- Measured over λ × 0.01 … × 1e5:
  - m ranges over 1.50–1.66, and A_c(0+) over 0.7–41;
  - I(0.02) holds to ±0.003;
  - A_c varies by ±8 % at t = 0.05, ±3 % at 0.1, and ≤ 0.3 % from 0.25 on.
- In the figure, A_c is drawn solid from t = 0.1, dashed over 0.05–0.1, and omitted below 0.05.
- **To push the limit:** a faster ramp.  The bandwidth scales as 1/T_p, but the ramp dt must shrink with it, and the
  added-mass peak and the non-LTI floor both grow like 1/T_p.

### 12.5 Error floor

- **During the ramps:** final-fit residuals reach up to 4e-3 of peak.
  - A per-run lag term, c·dt_ramp, did not reduce them: the misfit was flat for c = 0 … 0.5.  But it moves m by
    ~5 %, so m carries that systematic too.
  - They are the same size as the early amplitude-test deviations.  They are the joint numerical (lag, dt
    switches) and nonlinear floor.
- **Later:** ≤ 7e-4 for t = 2.5–10, and ≤ 2e-5 for t > 10.

### 12.6 Open: the long-time limit

- C_L(40) is +3.9e-4 above the steady SIMPLE value on the same mesh, and still rising at +1e-4 per unit time (§5).
- So A_c(∞) is pinned only to ~0.1–0.4 %, and A_c(40) = 4.936 is L(40)/V, NOT the static secant slope 4.934.
- **Cheapest discriminating test:** continue the converged 0.5° SIMPLE state with the transient solver at dt 2.5e-3,
  holding the freestream fixed.
  - If C_L drifts up toward ~0.0431, the transient and steady discretisations have different fixed points (e.g. the
    dt-dependent ddtCorr flux).  That is numerics, not an overshoot.
  - If it holds at 0.0430567, the plunge tail is a real slow overshoot.  Then T_END must grow.

**Answered 2026-11-28: the transient solver has its own fixed point, 8.05e-4 above SIMPLE.**
- T_p = 0.5 (local, 6 ranks) and the T_p = 0.05 dt check (machine B, 8 ranks) were continued from t = 40 to 100 at dt
  2.5e-3 (`run_plunge.sh ... 100`, WI=5; 0.26 and 0.16 s/step).
- Both level off at **L∞ = 0.0430914**, which is **+3.47e-5 (+8.05e-4 relative)** above SIMPLE's 0.0430567.  That
  SIMPLE value is converged to 1e-10.
- The lift approaches monotonically and does not overshoot.  It is flat to 1e-8 from t ≈ 75: dL/dt is 3e-8 per unit
  time at t = 70 and ≤ 2e-9 per unit time over 80–100.  The late e-fold time is about 6.
- The two runs agree to 6e-7 after t = 40 and to the print precision (1e-8) from t = 70.  So the limit depends on
  neither the ramp (T_p differs 10×) nor the ramp dt.
- So the "+3.9e-4 at t = 40, still rising" was the approach to this plateau.  It is not an overshoot that later
  returns.
- Cause: same mesh and same spatial schemes; only ddt and the solver loop differ.
  - Likely the dt-dependent face-flux (ddtCorr/Rhie–Chow) terms of the transient PISO fixed point.
  - Or the relaxation-dependent Rhie–Chow term of SIMPLE (U 0.7, p 0.3).
  - Re differs by 3.8e-5 (|U| = sec 0.5°), which is negligible.
  - Not yet separated.  The cheapest test is a transient continuation of the SIMPLE state at dt 2.5e-3 and at
    1.25e-3: does L∞ move with dt?
- Consequences:
  - Use **A_c(∞) = L∞/V = 4.9378 per radian** (78.6 % of 2π) for the transient campaign, not the SIMPLE secant
    4.934.
  - The fit (to t = 40) is unchanged.  A_c(40) = 4.936 is 0.04 % below the plateau.
- Script and figure: `moving_airfoil/analysis/tail_limit.py` → `figs/tail_limit.png`.

### 12.7 Infrastructure lessons

- **The colab Drive-mount rsync froze appended files.**  postProcessing `.dat` files stayed at their first upload;
  fields and logs synced normally.
  - The T_p = 1 forces were recovered from the per-step solver log (6 significant digits, 18 801 samples).
  - A cfd-test rerun reproduced them to 5e-8.
  - Remote runs now sync through the local hub (`moving_airfoil/sync_hub.sh`).  It stages each case first, because
    rclone fails on files that are still growing, and holds a flock so only one instance runs.
- **cfd-test hyperthreading:** 4 ranks 0.926, 6 ranks 0.903, 8 ranks 0.645 s/step.  Use 8 ranks with
  `mpirun --oversubscribe`.
- **Keep the solver logs.**  They are a complete second copy of C_L and C_D (§11.1, and the T_p = 1 recovery above).

### 12.8 Next: blind prediction of a sinusoidal plunge (2026-10-31)

`analysis/predict_harmonic.py` writes `analysis/harmonic/`, and `plot_harmonic.py` draws
`figs/harmonic_prediction.png`.

**Frequency response from the kernel:**
- H(ω) = iωm + A∞ + iω∫₀^39.9 (A_c − A∞) e^{−iωu} du.  This is the viscous counterpart of iωπ/2 + 2πC(k), with
  k = ω/2.
- **Self-check:** Wagner's (Jones) kernel through the same integral reproduces Theodorsen's C(k) from the Hankel
  functions to 1–2 %, which is Jones's own accuracy.
- Only the TOTAL H is determined.  Splitting off a "viscous C(k)" needs m, which is not determined (12.4).
- Each column is normalised by its own quasi-steady slope (A∞, or 2π):

| k | 0.01 | 0.1 | 0.3 | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|---|---|---|
| \|H\|/A∞, viscous | 0.997 | 0.885 | 0.731 | 0.664 | 0.707 | 1.253 | 3.29 |
| \|H\|/2π, thin airfoil | 0.983 | 0.841 | 0.666 | 0.606 | 0.671 | 1.073 | 2.53 |
| phase, viscous (°) | −1.4 | −5.7 | −0.5 | +10.4 | +40.2 | +69.5 | +84.5 |
| phase, thin airfoil (°) | −2.4 | −8.4 | −2.5 | +9.4 | +36.5 | +61.4 | +78.5 |
| \|H\| viscous / \|H\| thin | 0.80 | 0.83 | 0.86 | 0.86 | 0.83 | 0.92 | 1.02 |

- **Normalised, the viscous plate lags less at low k.**  This matches its faster settling in 12.4.
- **At high k it leads more and is relatively larger.**  Here the added-mass impulse I ≈ 1.69, close to the
  inviscid value, is divided by a smaller A∞.
- The spread over the regularisation family is ≤ 0.1 % in |H| and ≤ 0.2° in phase, for k ≤ 5.
- **Not in that spread:**
  - A∞ is pinned only to ~0.1–0.4 % (12.6), which mainly moves k ≲ 0.05;
  - the ramp-phase error floor (12.5);
  - the static cubic, −1.7e-4 at 0.5°.

**Test case:** `matrix/plunge_harm_da0.5_k0.5`, made by `make_harmonic.sh <dst> <dA> <k>`.
- Motion: x(t) = tan(0.5°)·e(t)·sin(t − 0.1), with k = 0.5 (ω = 1) and e a smootherstep envelope over one period from
  t0 = 0.1.
- **Prediction:**
  - steady amplitude 0.02861 (0.664 of quasi-steady), leading the incidence by 10.4°;
  - the time series and H(ω) agree to 1e-4 in amplitude and 0.03° in phase;
  - regularisation spread 3e-4 of peak.
- **Pre-registration:** `harmonic/prediction_k0.5.dat` was written 2026-10-31T16:37:01+06:00, before any CFD of this
  case.  sha256 86995943dd22d8fdba9048757e9b442683aca97b6cab848604e646cdd8631a1c.  A copy is on Drive.
- **Run plan:**
  - dt 1e-3 over the envelope, to t0 + Te + 0.5 = 6.88; then 2.5e-3 to t = 40 (`run_plunge.sh`, DT1=1e-3).
  - The accelerations are tiny (V·ω² ≈ 0.009), but a continuously moving frame at 2.5e-3 is untested, so the
    watchdog is the backstop.
  - Compare in wind axes, rotating by the instantaneous angle atan(V·s(t)) of THIS motion.  `plunge_data.lift()`
    assumes the smootherstep ramp, so it needs a variant for the sinusoid.

### 12.9 Next: blind prediction of mid-chord pitch ramps (2026-10-31)

`analysis/predict_pitch.py` writes `analysis/pitch/`, and `plot_pitch.py` draws `figs/pitch_prediction.png`.

**Model:** C_L = m·θ̇ + ∫A_c(u)·α̇_¾(t − u) du, with α_¾ = θ + ¼θ̇ (x_p = ½, where the θ̈ added-mass term vanishes).
- This is Theodorsen's split with the viscous plunge kernel.
- **The hypothesis tested is A_q = (¾ − x_p)·A_α:** Pistolesi's rule holding viscously at Re 500.  The pitch-rate
  kernel is NOT measured; the model supplies it.
- **Why mid-chord:** the LE suction parameter is θ, so the nonlinearity is that of plunge (§4).
- **Lift axes:** the freestream is fixed, so inertial lift is wind-axis lift.

**The unresolved early kernel enters through ¼θ̈.**
- Plunge never needed the split between m and the early A_c; pitch does.
- The spread over the regularisation family (a lower bound on that ambiguity) reaches 20 % of peak during a
  T_p = 0.1 ramp and 10 % at 0.2.  Hence T_p = 0.5 and 1 here.

| | T_p = 0.5 | T_p = 1 |
|---|---|---|
| peak C_L (time) | 0.0805 (0.364) | 0.0493 (0.692) |
| spread during the ramp, at the θ̈ peaks | 3.6 % of peak | 1.5 % of peak |
| pitch-rate effect, mid-ramp | +1.7e-2 | +1.0e-2 |
| effect 0.5 after the ramp | +1.9e-3 | +2.2e-3 |
| effect 1 after the ramp | +1.4e-3 | +1.7e-3 |
| effect 5 after the ramp | +1.7e-4 | +1.6e-4 |
| spread after the ramp | ≤ 1.2e-4 | ≤ 6e-5 |

- The effect is larger than the spread at every time.
- It is larger than the plunge runs' post-ramp floor (~1e-4) until about 5 convective times after the ramp.
- The CFD for this case would use a moving mesh, whose floor is not yet measured for rotation.

**Pre-registered:** written 2026-10-31T16:57:35+06:00, before any pitch CFD; copies on Drive.
- `pitch/prediction_mid_Tp0.5.dat`: sha256 6f22ddd7e2205dea3aeac4b3e8cfa5f623b76fe69fd9db9fb790ebff89c3452d
- `pitch/prediction_mid_Tp1.0.dat`: sha256 7be62ec03d6196f9404846c100b5fec2509ea6d6ee4ad811e10cd42e8a44b0ee

**To run:** a moving mesh with coded solidBody rotation about (0.5, 0), as in `Sept/eldredgeramp`.
- Use `correctPhi` on, since rotation changes face orientations (§10).
- After the ramp the mesh is still, so §10's moving-plunge dt 5e-3 failure does not apply.  Benchmark the
  post-ramp dt anyway.
- Also check whether v14 has a time-dependent rotating-frame fvModel, which would allow a static mesh.
