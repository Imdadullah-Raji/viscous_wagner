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

6. **Linearity, L1 (2026-12-08, local, 2,052 s):** mid-chord pitch at Δθ = 1°, otherwise identical to the 0.5° bench, to
   t = 0.3. Case `pitch/pitch_mid_da1_Tp1_L1`, script `analysis/pitch_linearity.py`.

   | t | C_L(1°)/2 − C_L(0.5°) | relative to C_L | relative to the pitch−twin gap |
   |---|---|---|---|
   | 0.12 | −5.1e-7 | −3.6e-3 | 2.0e-2 |
   | 0.15 | −3.7e-7 | −4.3e-4 | 2.6e-3 |
   | 0.20 | −4.0e-7 | −1.2e-4 | 8.6e-4 |
   | 0.25 | −3.8e-7 | −5.7e-5 | 4.8e-4 |
   | 0.30 | −2.8e-7 | −2.6e-5 | 2.8e-4 |

   - **Linear.** The difference is a near-constant −3 to −5e-7, already present at t = 0.12, where θ is only about 1e-6 rad.
     A quadratic term would scale as θ², which is negligible there. So this is the solver floor, not nonlinearity. It is
     40× below the translation check (1.25e-5).
   - The pre-motion C_L (9.5e-9) is the same in both runs, so it is not a base offset.
   - The pitch−twin gap scales with amplitude to 3e-4 by t = 0.3. So B can be measured at 0.5°.

## 5. Runs (Re 500, E800, Δθ = 0.5°, t₀ = 0.1, to t = 40)

| id | motion | purpose | status |
|---|---|---|---|
| **P1** | mid-chord pitch ramp, T_p = 1 | held-angle check (§4.3) + blind test of the pre-registered prediction | **done** 2026-12-09 (local, t = 40); results §8 |
| P2 | mid-chord pitch ramp, T_p = 0.5 | blind test; stronger rate signal (mid-ramp +1.7e-2) | to build |
| P3 | mid-chord pitch **rate step**, τ = 0.01, T_r = 0.5 | early B(u); its twin is the plunge rate step R10 | **done** 2026-12-09 05:15 (machine B, dt 5e-5 to 1.11, fields every 0.03 in machine B `$REMOTE_B_DIR/ztp_pitch`, forces pulled to `pitch/pitch_mid_rs_da0.5_tau0.01`); results §8 |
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

## 8. Results, P1 + P3 (2026-12-09)

Scripts: `analysis/pitch_ratestep.py` (P3 → B(u), saved to `analysis/pitch_B_P3.npz`) and `analysis/pitch_P1_full.py` (P1).

**B(u) from P3.** ΔC_L = C_L,pitch − C_L,R10 = θ̇₀·B(u) while the rate is held (u < 0.5). Past the step-down,
B(u) = ΔC_L/θ̇₀ + B(u − T_r), which extends B to u = 1.0. The same recursion on the twin's slope reproduces the
deconvolved A_c to 0.2 %. Pre-motion |ΔC_L| is 4e-5.

| u | 0.005 | 0.01 | 0.05 | 0.1 | 0.15 | 0.2 | 0.3 | 0.5 | 0.7 | 1.0 |
|---|---|---|---|---|---|---|---|---|---|---|
| B(u) | −0.338 | −0.319 | −0.212 | −0.095 | +0.003 | +0.081 | +0.188 | +0.275 | +0.298 | +0.312 |
| inviscid (b/2)·2πΦ(2u) | 0.787 | 0.789 | 0.805 | 0.823 | 0.840 | 0.857 | 0.888 | 0.943 | 0.991 | 1.051 |
| a₀(u) = B/(b·A_c) | −0.12 | −0.17 | −0.22 | −0.10 | 0.00 | +0.07 | +0.14 | +0.178 | +0.180 | +0.175 |

- B starts **negative**: the opposite sign to inviscid theory. It crosses zero at u ≈ 0.15 and is still well below inviscid at u = 1.
- For u in [0.5, 1.0], a₀ is flat at 0.178 ± 2 %.

**P1 (T_p = 1 ramp, to t = 40).**
1. **Held-angle identity: passes.** max|ΔC_L| is 7.5e-5 on t ∈ [10, 40], within the 1e-4 limit. At t = 40 it is 6e-7, within 2e-5.
2. **Blind test of the pre-registered ¾-rule prediction: FAILS.**
   - In the ramp, the error reaches 8.9e-3, or 20.6 % of peak C_L. The allowance was 6.5e-4 (1.5 %).
   - After the ramp the error reaches 1.4e-3, against an allowance of 1e-4.
3. **Superposition, P3 → P1, with no fitting.** B ∗ θ̈ reproduces P1's ΔC_L over t ∈ [0.15, 1.1] to 2.7e-4, which is 5 % of the
   gap and 0.6 % of peak C_L. The two-kernel model is linear and consistent across motions. That is a pass at the
   level of the gap, though the error is not small.
4. **Late B, rough.** Past the ramp, ΔC_L ≈ θ_f·B′(t − 0.6), because θ̇ is a narrow bump about its centroid. Integrating from B(1.0) gives:

   | u | 1.5 | 2 | 3 | 5 | 10 | 20 | 39 |
   |---|---|---|---|---|---|---|---|
   | B | 0.34 | 0.38 | 0.44 | 0.51 | 0.58 | 0.62 | 0.64 |
   | a₀ | 0.174 | 0.19 | 0.21 | 0.23 | 0.24 | 0.26 | 0.26 |

   - This is an estimate: the ramp width (std 0.19) is not small compared with u ≲ 2.
   - The domain (R = 30) affects A and B alike.
   - A proper deconvolution of P1 with B fixed on [0, 1] is still to do.

**§6 verdict.** a₀(u) runs from −0.22 to +0.26 over u ∈ [0.05, 39]. It is not constant within ±5 % over [0.1, 10].
**No viscous ¾-type rule with one number exists at Re 500.** B(u) is a genuine second kernel. a₀ is negative early,
holds a short plateau of about 0.18 for u in 0.5–1.5, and settles to about 0.26 late. In inviscid terms, the effective rule point moves from ¾ chord to about 0.63 c in the steady limit. The model C_L = A ∗ ẇ₀ + B ∗ θ̈ with
tabulated B works: the P3 → P1 superposition holds to 5 % of the pitch gap.

### 8.1 B(u) extracted on 0 < u < 40, compared with A_c (2026-12-09)

`analysis/pitch_kernel_B.py` → `analysis/pitch_kernel_B.npz`, `analysis/figs/pitch_kernel_B.png`.
- For u ≤ 1, B comes from P3. For u > 1, B is deconvolved from P1: 35 piecewise-linear nodes, B held fixed to P3 on u ≤ 1, and a weak curvature penalty.
- The fit residual is 2.5e-5 rms, against a gap of 5.3e-3.
- The result agrees with the rough B′-integration of §8 to about 1e-3.
- B(39.9) = 0.640 and A_c(39.9) = 4.936, so the late ratio B/A_c = 0.130 (a₀ = 0.259). Inviscid: B/A_c = 0.25 (a₀ = ½).

**k\* = argmin_k ‖B − k·A_c‖**, a₀ = k/b:

| window, weight | k\* | a₀ | ‖B − k\*A‖/‖B‖ | cos(A, B) |
|---|---|---|---|---|
| u ∈ [0.1, 10], uniform u | 0.111 | 0.221 | 11 % | 0.994 |
| u ∈ [0.1, 10], uniform ln u | 0.094 | 0.188 | 29 % | 0.958 |
| u ∈ [0.01, 40], uniform ln u | 0.076 | 0.151 | 71 % | 0.706 |
| u ∈ [1, 40], uniform u | 0.125 | 0.250 | 6 % | 0.998 |
| u ∈ [0.5, 1.5] (plateau) | 0.088 | 0.176 | 3 % | 1.000 |

How the windows behave:
- Norms uniform in u are dominated by the long flat tail, so they look good.
- Log-weighted norms expose the early sign difference.

**What matters for lift** is the error when a single k replaces B in P1. The ΔC_L target is the pitch-minus-twin lift (max 5.3e-3):

| | best k (a₀) | max error | % of max ΔC_L | % of peak C_L |
|---|---|---|---|---|
| single k, fit over the whole record | 0.082 (a₀ 0.164) | 3.4e-3 | 64 % | 7.9 % |
| tabulated B | — | 2.4e-4 | — | 0.6 % |

The ¾-type single-k model fails; the tabulated B passes.

**P1 tail deconvolution: robustness (2026-12-09).**
- Sweep: 20, 34 or 50 geometric nodes on u ∈ [1, 40], and curvature penalty λ/‖G‖ from 1e-5 to 3e-2.
- Every setting fits P1 to the same residual, 2.4e-5 rms, which is the noise floor.
- Spread across settings in B: ±0.0006 at u = 3–40, ±0.006 at u = 1–2. B(39.9) = 0.6395–0.6404.
- Adopted: 34 nodes, λ = 3e-2. It removes the wiggles at u = 1–2 without raising the residual.
- k\* values are unchanged to 3 digits.

Figure: `analysis/figs/pitch_kernel_vs_plunge.png` (`analysis/plot_pitch_kernel.py`). Panel (c) states that B(∞) is the
steady-pitch-rate limit, not the pitch-and-hold limit.

## 9. Convergence of B (2026-12-09, plan: time and mesh first)

The scope is u ≤ 0.5: every run ends at t = 0.61, and fields are written only there, so a run can be extended.

| id | case | machine | status |
|---|---|---|---|
| T-P3 | `pitch/pitch_mid_rs_da0.5_tau0.01_dt2.5e-5`: P3 at dt 2.5e-5 | machine B `$REMOTE_B_DIR/ztp_pitch`, 6 ranks, TP3.pid | DONE 21:24, max Co 0.076; forces pulled (md5 checked) |
| M-P3 | `pitch/pitch_mid_rs_da0.5_tau0.01_E1120`: P3 on E1120 (331k cells), dt 5e-5 | cfd-test, 8 ranks | DONE 2026-12-10 02:11 (max Co 0.21, no errors). `analysis/pitch_convergence.py` against R10 on E1120: **PASS**. max|dB| 3.2e-3 at u = 0.01 (<= 1e-3 for u >= 0.02), max|da0| 5.4e-3; zero crossing 0.1485 (E800) vs 0.1490 (E1120); pre-motion |dC_L| 2.3e-5 |
| T-R10 | `ratestep/rs_da0.5_tau0.01_dt2.5e-5`: R10 at dt 2.5e-5 | local, 6 ranks, TR10.pid | DONE 18:55. Twin is dt-converged: C_L differs ≤ 1.1e-6 for u ≥ 0.01 (moves B by ≤ 6e-5); A_c −0.7 % at u = 0.01, ≤ 0.05 % for u ≥ 0.05; pre-motion 1.2e-5 |
| TW1-h | `matrix/plunge_da0.5_Tp1_dthalf`: T_p = 1 plunge twin (P1's twin) at dt/2: 2.5e-4 to 1.6, 5e-4 to 2, 1.25e-3 to 5 | local, 6 ranks, `matrix/TW1h.pid` | DONE 2026-12-09 23:08. Against `matrix_cfdtest/plunge_da0.5_Tp1` for t ≤ 5: max |ΔC_L| 1.1e-4 (t = 0.331, 0.26 % of peak C_L 0.040), elsewhere ≤ 6e-5. The twin is dt-converged; pairs with P1 at dt/2 (not yet built or approved) |
| P1-h | `pitch/pitch_mid_da0.5_Tp1_dthalf`: P1 at dt/2 (2.5e-4 to 1.6, 5e-4 to 2, 1.25e-3 to 5) | local, 6 ranks | DONE 2026-12-10 07:47. `analysis/pitch_P1_dtcheck.py` (B deconvolved on 1 < u <= 4.9 from each pair, same operator): **FAILS the §9 rule past u ~ 2.5**: dB = -0.0008 (u 1.5), -0.0073 (2.5), -0.0119 (3), -0.0193 (4), **-0.0241 (4.9)**; da0 max 0.0107 at u 4.9 (a0 0.225 -> 0.215). u <= 2: |dB| <= 0.0015, passes. The change is in the PITCH run in the hold phase (dP up to 1.1e-4 at t = 3, twin <= 3e-5): base P1 ran dt 2.5e-3 after t = 2, max Co 7.5 on the moving mesh. If 2nd order, the dt/2 B is within ~0.008 of converged. Conclusions (a0 far from 0.5, no 3/4 rule) unaffected; late B from base P1 is biased high by ~5 % at u ~ 5, and the u > 5 tail (dt 2.5e-3 to 40) is unchecked |

- The mesh twin is `ratestep_B/rs_da0.5_tau0.01_E1120_partial`: R10 on E1120, dt 5e-5, to t = 0.669.
- M-P3 0/U is `plunge_frame_E1120/0/U` plus the P3 text edit. That same edit applied to `plunge_frame/0/U` reproduces P3's 0/U byte for byte, and the internalField is unchanged.
- moveMesh check on E1120 at t = 0.095–0.6: the angle equals the formula to 6 digits, and the rotation is rigid to 1e-14. The far field is the confocal ellipse (R = 30) centred at mid-chord.
- On both meshes pcorr takes 500–700 iterations every step; that is the moving-mesh cost, not a fault.
- Pass rule, fixed before the results: |ΔB| ≤ 0.01 and |Δa₀| ≤ 0.01 on u ∈ [0.01, 0.5], and the zero crossing of B must survive.

### 9.1 Result: time step (2026-12-09, `analysis/pitch_convergence.py`) — PASS

P3 − R10 (dt 5e-5) against T-P3 − T-R10 (dt 2.5e-5), both E800:

| u | 0.005 | 0.01 | 0.02 | 0.05 | 0.1 | 0.15 | 0.2 | 0.3 | 0.4 | 0.49 |
|---|---|---|---|---|---|---|---|---|---|---|
| B, dt 5e-5 | −0.3383 | −0.3192 | −0.2906 | −0.2124 | −0.0948 | +0.0027 | +0.0808 | +0.1879 | +0.2461 | +0.2727 |
| B, dt 2.5e-5 | −0.3406 | −0.3194 | −0.2903 | −0.2121 | −0.0946 | +0.0029 | +0.0811 | +0.1881 | +0.2463 | +0.2729 |
| a₀, dt 5e-5 | −0.117 | −0.173 | −0.225 | −0.221 | −0.099 | +0.003 | +0.069 | +0.140 | +0.167 | +0.177 |

- max |ΔB| on [0.01, 0.49] = 3.4e-4 (at u 0.029); the Richardson error of the dt 5e-5 B is ≤ 4.5e-4. Typical |ΔB| is 2–3e-4,
  a near-constant offset. Only u = 0.005 (inside the τ = 0.01 corner) moves more: 2.3e-3.
- max |Δa₀| = 6.6e-3 (at u 0.387, a residual seam spike); typically 1–3e-4.
- Zero crossing of B: u = 0.1485 (dt 5e-5) and 0.1484 (dt 2.5e-5).
- Pre-motion |ΔC_L|: 3.6e-5 (base), 4.8e-5 (dt).
- **Window amended:** the rule said u ∈ [0.01, 0.5], but the rate steps down over u 0.495–0.505, where B = ΔC_L/θ̇₀ no
  longer holds and A_c = slope/v̇₀ passes through ±300. The test uses [0.01, 0.49]. At u = 0.5 itself ΔB = 5.8e-3, a
  step-down timing difference, not a kernel error.
- **A_c filter:** pointwise twin slopes carry single-sample spikes at restart seams (e.g. t = 0.313, A_c 0.95 instead of
  2.36). A 21-sample (5e-4) running median removes them; it is applied to both pairs alike.
- Verdict: **B is dt-converged for u ≥ 0.01** to well inside the 0.01 tolerance (30× margin).

## 10. Validation run V-k2: mid-chord pitch sinusoid at k = 2 (blind; written 2026-12-09 before launch)

**Purpose.** Test, with no free parameters, whether the two kernels (A_c from plunge ramps and rate steps, B from
P3 and P1) predict a periodic pitching response. It is also one Re 500 point to set beside Brunton & Rowley's
(2013) Fig. 4a. k = 2 is chosen because the models separate there: B ≠ (b/2)·A_c moves the phase most.

**Case** `pitch/pitch_mid_sin_k2` (copied from P3: same E800 mesh, steady 0° start, inertial-frame rigid rotation).
- θ(t) = 0.5° · E(s) · sin(4s), with s = t − 0.1, ω = 4 (k = ωb/U = 2), period T = π/2.
- E = smootherstep(s/T) over the first period, then 1, so θ is C².
- dt 1e-3 fixed, to t = 10 (6 full periods), fields every 1. machine B, 6 ranks.
- The `moveMesh` check at t = 0.2 … 2: the mesh angle equals −θ (nose up) to 2e-15°, and the radius drift is 5e-14.

**Prediction** (`analysis/predict_sin_pitch.py` → `analysis/pitch/prediction_sin_k2.dat`,
sha256 `f55e1d031dd769db16fc53a0423f161aae5e3e886bb783d6ebd65d2b205cc377`).
C_L = m θ̇ + A_c∗θ̇ + B∗θ̈, with the kernels of `empirical_C.py`. The first harmonic is fitted over the last 4 periods
(s ∈ [π, 3π]), and the phase is the lead over θ:

| model | amplitude | phase |
|---|---|---|
| **two kernels (A_c, B)** | **6.177e-2** | **+60.2°** |
| ¾-chord rule, B = (b/2)·A_c | 7.318e-2 | +70.9° |
| Theodorsen (inviscid) | 8.571e-2 | +68.6° |

The time-domain prediction agrees with the frequency-domain formula θ̂·[iωm + H_c + iω·G_B] to 0.04 % in amplitude and 0.05° in phase.
Peak |C_L| = 6.19e-2. The ¾ rule differs from the two-kernel prediction by up to 1.8e-2 in time, which is 27 % as a complex first harmonic.

**Pass rule (fixed now).** All three must hold:
1. First-harmonic amplitude within **2 %** of 6.177e-2.
2. Phase within **2°** of +60.2°.
3. Time-domain max |C_L − prediction| for t ≥ 0.1 within **2 % of peak** (1.24e-3).

The ¾ rule and Theodorsen fail all three by a wide margin. A miss would point to B beyond u ≈ 1, from P1, whose
early pitch-minus-twin gap is dt-sensitive (10–19 %, §9 phase 2). It could also point to dt 1e-3 in this run itself.

**Result (2026-12-10, run locally, 6 ranks, finished 19:38; max Co 3.0): FAIL on the time-domain criterion, PASS on amplitude
and phase.** Prediction sha256 verified (`analysis/vk2_check.py` -> `vk2_check.out`). Harmonic fit over the last 4 periods:
measured amplitude 6.104e-2, phase +61.21 deg; two-kernel 6.177e-2 (+1.19 %), +60.20 deg (-1.01 deg) -> PASS, PASS;
time-domain max error 3.64 % of peak at t = 3.59 (rule 2 %) -> FAIL. 3/4 rule: 7.318e-2 (+19.9 %), +70.9 deg (+9.7 deg), time
domain 28 %. Diagnosis (post hoc, does not change the verdict): (i) in the periodic state the error is pure first harmonic,
2.15 % of peak, = the vector sum of the 1.2 % amplitude and 1.0 deg phase misses -- a 1 deg phase error alone is 1.75 %, so the
time-domain rule was the strictest of the three and is failed even without the transient; (ii) the excess to 3.6 % is in
periods 1-2, the turn-on transient (CFD 2nd harmonic 8 % of peak there), gone by period 3; (iii) not the P1 tail dt bias:
the dt-checked P1-h tail moves the error 3.64 -> 3.59 % (`analysis/vk2_posthoc.py`).

## 11. P4: blind test of the pivot kinematics (quarter-chord pitch ramp), 2026-12-10

**Why.** Every pitch run so far pivots at mid-chord. The paper claims one pitch kernel serves every axis, with the pivot
entering only through w0 = theta + (1/2 - x_p) thetadot. P4 tests that claim blind on a second axis (reviewer catch: "only one pivot").

**Case.** `pitch/pitch_qc_da0.5_Tp1` = P1-h with `CofG (0.25 0 0)`, nothing else changed (diff checked). 0.5 deg smootherstep,
T_p = 1, t0 = 0.1, E800, same half-step schedule as P1-h (2.5e-4 to 1.6, 5e-4 to 2, 1.25e-3 to 5). moveMesh check (t 0.1 -> 0.6):
x = 0.25 fixed to 5e-6, LE/mid/TE displacement = -(x - 1/4) sin(theta) to 7 digits. cfd-test, 8 ranks (--oversubscribe),
`~/cases/ztp_pitch/P4.pid`, `P4.run.log`; launched 2026-12-10 ~08:35 at the user's request (machine B unreliable).

**Prediction (written and hashed BEFORE launch).** `analysis/predict_P4.py` -> `analysis/pitch/prediction_P4.dat`,
sha256 `da1f312dc10e3b9fc8258cf4a3695b4454d7a781293d78184f847c9194f41ede`. Kernels: A_c (deconv + R10 splice); B from P3 (u <= 1)
and from P1-h - TW1-h (1 < u <= 4.9, half time step). Peak C_L 5.02e-2 at t = 0.532.
- 3/4-chord rule with the same A_c differs by 8.7e-3 (17.3 % of peak); reusing mid-chord response without the pivot shift differs by 49.5 %.

**Pass rule (fixed now).** Two-kernel max|C_L,CFD - C_L,pred| over t in [0.1, 5] <= 2 % of peak |C_L,CFD|.

**Result (2026-12-10, run on cfd-test, 8 ranks, finished 14:35): PASS.** Prediction sha256 verified before scoring
(`analysis/score_P4.py` -> `score_P4.out`). CFD peak 5.082e-2 at t = 0.533 (predicted 5.02e-2 at 0.532).
| model | max err (% of peak) | rms (%) |
|---|---|---|
| two kernels (blind) | **1.19** (t = 0.565) | 0.53 |
| 3/4-chord rule, same A_c | 15.95 (t = 0.528) | 6.69 |
| mid-chord response, no pivot shift | 49.74 (t = 0.354) | 19.81 |
Two-kernel error by window: 1.19 % on [0.1, 1.1], 0.32 % on [1.1, 2.5], 0.07 % on [2.5, 5]. The miss is systematic
(prediction ~1.2 % low through the ramp), consistent with the ~1 % P3->P1 superposition gap; the tail is clean.
Pre-motion C_L ~1e-8. Max Co 3.7 in the dt 1.25e-3 phase (P1-h schedule).
