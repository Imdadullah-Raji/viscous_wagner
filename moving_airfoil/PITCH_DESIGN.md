# Pitch: is there a viscous three-quarter-chord rule? Test design

2026-12-08. Status: **step 1 checks done (§4.5); P1 not started, waiting for the user.**
Builds on `static_airfoil/zero_thickness_plate/PITCHUP_DESIGN.md` §2, §4, §10, §12.9. That section holds the
**pre-registered blind predictions** for mid-chord pitch ramps, made 2026-10-31 before any pitch CFD.

## 1. Question

Plate on x ∈ [0, 1], semichord b = ½, pivot x_p. The pivot a is measured in semichords from mid-chord:
x_p = ½ + a·b. Pitch angle θ(t), plunge velocity v(t), C_L in wind axes.

**Kinematics (exact in the linear range).** The plate's normal velocity relative to the fluid is
w(x, t) = v + θ + θ̇·(x − x_p). This splits into:

| part | form | response |
|---|---|---|
| uniform | w₀ = v + θ − a·b·θ̇ | plunge kernel A = m·δ + A_c (measured, `analysis/deconv/A.dat`) |
| linear along the chord ("camber") | θ̇·(x − ½) | a second kernel B (unknown) |

So in the linear range **every rigid motion needs exactly two kernels**:

C_L(t) = A ∗ ẇ₀ + B ∗ θ̈,

where B is the lift response to a unit step in θ̇ applied as camber.

The dependence on the pivot comes from kinematics and is not a hypothesis. A second pivot tests linearity, not
the rule.

**The hypothesis.** The three-quarter-chord rule is B(u) = m_q + (b/2)·A_c(u). The camber acts like a uniform
downwash θ̇·b/2, sampled at the ¾ chord. Inviscid values: m_q = 0, and A_c is 2π times Wagner's function.
(Corrected 2026-12-08: an earlier version said m_q = π/2, which double-counts the Uθ̇ added-mass term already in
A∗ẇ₀. `predict_pitch.py` was right, so the blind predictions stand. See `PITCH_EARLY_REPORT.md` §2.2.)

The viscous analogue, in the user's form, is α_eff = θ + v + b(a₀ − a)·θ̇. The test quantity is

**a₀(u) = (B(u) − m_q) / (b·A_c(u))**.

- Inviscid: a₀ = ½.
- **a₀ constant** means a viscous rule with one number.
- **a₀ drifting** means the rule fails. The two-kernel model still predicts any rigid motion, with B tabulated.
- The m_q/A_c split is ambiguous at early u, as it was for plunge (PITCHUP §12.9). So a₀(u) is read for
  u ≳ 0.1. At smaller u, B is reported whole.

## 2. What already exists

| item | where |
|---|---|
| Blind predictions, mid-chord, Δθ = 0.5°, T_p = 0.5 and 1. Model: m·θ̇ + A_c ∗ α̇_¾, i.e. the rule with m_q = m | `analysis/pitch/prediction_mid_Tp{0.5,1.0}.dat`, sha256 6f22dd…, 7be62e… (re-verified 2026-12-08) |
| Plunge twins: same T_p, same t₀ = 0.1, same E800 mesh, same t = 0 state | `matrix/plunge_da0.5_Tp0.5`, `matrix_cfdtest/plunge_da0.5_Tp1` |
| Moving-mesh translation, validated against the plate frame: 3e-6 in C_L after the ramp | PITCHUP §10, §11.1 |
| Nonlinearity by pivot: mid-chord is as safe as plunge (LE suction parameter = θ) | PITCHUP §4 |

**The rate effect under test** (prediction "rule" minus "no rate term", T_p = 1): +1.0e-2 mid-ramp, +2.2e-3 at
0.5 c/U after the ramp, +1.6e-4 at 5 after it. The plunge runs' floor is ~1e-4.

## 3. Method: rigid rotation of the whole mesh (inertial frame)

The plunge is run in the plate frame, because a uniform velocity is removed exactly by a Galilean change of
frame. **A rotation is not.** In the plate frame it would need a non-uniform far field plus Coriolis, centrifugal
and Euler body forces. Instead the whole mesh rotates rigidly about the pivot:
- `constant/dynamicMeshDict`: solidBody, sixDoFMotion, CofG = pivot, translation 0;
  rotation = coded (0, 0, −Δθ·S((t − t₀)/T_p)) in **degrees** (sixDoFMotion reads `units::degrees`).
  Negative yaw is nose up.
- The far field is a plain `freestreamVelocity (1 0 0)` with p = 0, as in the October moving-mesh test. The
  E800 far field is a circle about mid-chord, so a mid-chord rotation leaves it in place.
- The plate uses `movingWallVelocity`. For a zero-thickness plate rotating about a point on itself, the wall
  velocity is purely normal, so this is the same as noSlip (PITCHUP §10).
- **correctPhi yes**: rotation changes the face orientations. pcorr needs 453 iterations at the first step and
  about 4 afterwards. The cost is measured in the benchmark.
- **Same dt schedule as the twin:** 5e-4 to t₀ + T_p + 0.5, then 1e-3 to 2, then 2.5e-3 to 40. The time
  discretisation therefore matches step for step. Run with
  `PHASES="5e-4:1.6:1.6 1e-3:2:2 2.5e-3:40:40"` (T_p = 1).
- **Same t = 0 state as the twin, at full precision.** 0/U is plunge_frame/0/U with only the boundary entries
  changed by a text edit. **Gotcha: `foamDictionary -set` on a field file rewrites it at 6 digits.** That rounded
  U by 5e-6, and the October `plunge_test` base carries the same rounding. Never use it on field files.
- **Moving-mesh restart artifact (PITCHUP §10.4):** the first forceCoeffs sample of each restart directory is
  wrong. The loaders keep the last sample at a duplicate time, so drop each restart's first sample.
- Lift: the freestream is fixed, so the solver's C_L (liftDir (0, 1)) is already wind-axis lift. The twin's
  wind-axis conversion is the loader's (`plunge_data.lift`).

Case: `moving_airfoil/pitch/pitch_mid_da0.5_Tp1` (decomposed for 6 ranks). Benchmark copy: `..._bench`.

## 4. Step 1: checks before any science

1. **moveMesh** (done, 2026-12-08, scratch copy, dt 0.05):

   | t | 0.1 | 0.3 | 0.6 | 1.1 | 1.2 |
   |---|---|---|---|---|---|
   | angle, expected (°) | 0 | 0.028960 | 0.25 | 0.5 | 0.5 |
   | angle, measured from LE–TE (°) | 0 | 0.028960 | 0.250000 | 0.500000 | 0.500000 |

   - The LE moves up (nose up). The pivot is fixed.
   - Every one of the 336,802 points sits on the exact rigid rotation to 1e-10, which is the ASCII write
     precision. z is unchanged.
2. **Benchmark** (running): 400 steps at dt 5e-4 to t = 0.3, through the start of the ramp. It reports s/step,
   max Co and pcorr iterations. If the cost is large, compare correctPhi on and off over the same steps; keep
   it on unless the two agree to 1e-6 in C_L.
3. **Held-angle identity** (comes with run P1). After the ramp the physical state is the twin's: a plate at 0.5°
   in a uniform stream, on the same mesh rotated about the centre of its circular boundary. So
   C_L,pitch − C_L,plunge must fall to the predicted rate effect (1.5e-5 at t = 20, 8e-7 at t = 40).
   **Pass:** |difference| ≤ 1e-4 for t ≥ 10, and ≤ 2e-5 at t = 40. A failure here is a solver or setup error, not
   physics.
4. The translation check (moving-mesh plunge vs plate frame) was done in October (3e-6) and repeated on this case's base in §4.5.

5. **Benchmarks, 2026-12-08 (local, 6 ranks, 600 steps at dt 5e-4, to t = 0.3):**

   | case | s/step | max Co | C_L smoothness (max \|2nd diff\|) |
   |---|---|---|---|
   | pitch, correctPhi yes | **3.11** | 1.42 | 1.8e-7 |
   | pitch, correctPhi no | 1.07 | 1.42 | 9.3e-5 (step-to-step noise) |
   | plunge by moving mesh (translation), correctPhi no | 1.21 | 1.42 | smooth |

   - **Keep correctPhi on.** Without it, C_L carries step noise up to 9e-5 (up to 3.9e-5 off the correctPhi-on run).
   - In the correctPhi run, pcorr takes ~530 GAMG iterations every step, from an initial residual of 1.
   - **Translation check passed:** the moving-mesh plunge from this case's base reproduces the plate-frame twin
     to ≤ 1.25e-5 in C_L (0.05 % at t = 0.3). This is the known half-step shift of §11.1, and C_D agrees to 2e-7.
     The base, the boundary conditions and the moving mesh are therefore sound.
   - **First look at the pitch (correctPhi on), against the twin and the pre-registered prediction:**

     | t | plunge twin | pitch, measured | prediction (family range) |
     |---|---|---|---|
     | 0.12 | 1.662e-4 | 1.407e-4 | 3.22e-4 (2.64–3.98e-4) |
     | 0.15 | 9.957e-4 | 8.552e-4 | 1.61e-3 (1.46–1.78e-3) |
     | 0.20 | 3.661e-3 | 3.200e-3 | 5.28e-3 (5.03–5.57e-3) |
     | 0.25 | 7.512e-3 | 6.715e-3 | 1.03e-2 (1.00–1.07e-2) |
     | 0.30 | 1.211e-2 | 1.109e-2 | 1.62e-2 (1.59–1.66e-2) |

     - The pitch lies **below** the twin, about −0.2·θ̇. The rule predicted it well above.
     - This is 100× the translation check's mismatch, so it is not the moving mesh as such.
     - **Time-step check (2026-12-08, local, dt 2.5e-4 to t = 0.3, 1200 steps, 2.58 s/step,
       case `pitch_mid_da0.5_Tp1_dt2.5e-4`, script `analysis/pitch_dtcheck.py`):**

       | t | gap at dt 5e-4 | gap at dt 2.5e-4 | ratio | gap/θ̇ (5e-4 → 2.5e-4) |
       |---|---|---|---|---|
       | 0.12 | −2.55e-5 | −2.47e-5 | 0.97 | −0.254 → −0.246 |
       | 0.15 | −1.41e-4 | −1.66e-4 | 1.19 | −0.238 → −0.282 |
       | 0.20 | −4.61e-4 | −5.33e-4 | 1.16 | −0.217 → −0.251 |
       | 0.25 | −7.97e-4 | −8.96e-4 | 1.12 | −0.187 → −0.211 |
       | 0.30 | −1.02e-3 | −1.12e-3 | 1.10 | −0.152 → −0.167 |

       - **The gap does not shrink with dt; it grows by 10–19 %.** It is not a time-step artifact.
       - The pitch C_L itself moves by up to 1.05e-4 when dt is halved, 8× the translation check's
         mismatch. So the rotating-mesh path has a dt error of ~1e-4 in the ramp (first-order
         extrapolation: ~2e-4 at dt 5e-4). That is still 25× smaller than the rule's miss (~5e-3).
       - Caveat: the twin was not re-run at dt 2.5e-4. Its dt sensitivity over this window is
         not measured; the moving-mesh translation (1.21 s/step, ~25 min) is the cheap check.

## 5. Runs (Re 500, E800, Δθ = 0.5°, t₀ = 0.1, to t = 40)

| id | motion | purpose | status |
|---|---|---|---|
| **P1** | mid-chord pitch ramp, T_p = 1 | held-angle check (§4.3) + blind test of the pre-registered prediction | case built |
| P2 | mid-chord pitch ramp, T_p = 0.5 | blind test; stronger rate signal (mid-ramp +1.7e-2) | to build |
| P3 | mid-chord pitch **rate step**, τ = 0.01, T_r = 0.5 | early B(u); its twin is the plunge rate step R10 | to build |
| P4 | pitch about the quarter chord, T_p = 1 | **zero-parameter prediction** from A and the B of P1–P3 (linearity) | later |
| P5 | combined pitch + plunge (translation + rotation in sixDoFMotion) | blind test that "any rigid motion" is predicted | later |

- **B(u)** is found by subtracting the twin, ΔC_L = C_L,pitch − C_L,plunge = B ∗ θ̈ (at mid-chord), and then
  deconvolving with the ramp machinery (`analysis/deconvolve.py`, stacked as in `early_kernel.py`).
- tan θ against θ: the twin's v = tan θ, a relative difference of θ²/3 ≈ 2.5e-5. That is negligible.
- **Moment:** forceCoeffs records C_m about (0, 0, 0), which is fixed in space and lies 0.0044 off the rotated
  LE at most. The inviscid theory has a parallel moment rule. Test it from the same runs (pivot shift: M_p = M_0 + x_p·L).

## 6. Decision rule (fixed before P1)

1. **Blind test (P1, P2):**
   - In the ramp: |C_L,meas − C_L,pred| ≤ the prediction's family spread (1.5 % of peak at T_p = 1, 3.6 % at 0.5).
   - After the ramp: ≤ max(spread, 1e-4).
   - The rate effect (§2) is larger than both, so the test can discriminate.
2. **a₀(u)** from B (P1–P3), for u ∈ [0.1, 10]:
   - constant within ±5 % → a viscous ¾-type rule; report a₀ against ½;
   - otherwise report B(u) as the second kernel, and a₀(u) as a diagnostic.
3. **P4/P5**: predicted with no fitting; same tolerance as 1.

## 7. Cost (to be replaced by the benchmark)

- Moving mesh ≈ 1.6× static (PITCHUP §10.3), plus correctPhi.
- About 17,600 steps per ramp run (2,000 at 5e-4, 400 at 1e-3, 15,200 at 2.5e-3).
- Local, 6 ranks: a few hours per run, assuming the measured s/step.
- **Option:** after t₀ + T_p the mesh no longer moves. A restart with the mover removed, from the rotated
  `polyMesh/points` written at that time, would run at static cost. That needs its own check, so not for P1.
