# Range of validity of the linear lift model — test design

2026-12-06. Status: **design only, no runs launched.** The tolerances and the machine are still to be chosen (§9).

## 1. Purpose

The paper models lift with one linear indicial kernel, A = m δ + A_c. That kernel was extracted, and tested for
linearity, only at small amplitude: Δα = 0.25°–1° (homogeneity, T_p = 0.1) and 0.5° (convolution consistency, five
ramps).

For the paper we want to state **how far that frozen linear model can be used within stated error bounds.** The
deliverable is Δα_max(ε) for ε = 1 %, 2 % and 5 %, broken down by input type and error metric. Nonlinear modelling is
**out of scope**: the model is never refitted at higher amplitude.

## 2. The ceiling: static linearity is necessary

Homogeneity must hold at every t, including t → ∞, where the response is the static lift curve. So

    dynamic linear region  ⊆  static linear region.

With C_L = a1 α + a3 α³, a1 = 4.935 rad⁻¹ and a3 = −12.8 rad⁻³, the static deviation from linear is |a3/a1| α² =
2.59 α²:

| α | 1° | 2° | 3° | 4° | 6° | 8° |
|---|---|---|---|---|---|---|
| static deviation | 0.08 % | 0.32 % | 0.71 % | 1.3 % | 2.8 % | 5.1 % |

So the static curve allows at most ≈ 3.5° at 1 %. Note that the cubic is not trustworthy beyond about 6°. The open
question is whether the *dynamics* fail earlier than the static curve does.

Upper limits from the steady and onset work: steady convergence slows sharply near 9.5°, C_L peaks between 10° and 11°,
and shedding sets in (Hopf) at ≈ 12°. The test therefore stops at 8°.

## 3. Variables (they matter at the order being measured)

- **Output: lift exactly as defined so far.** The force is perpendicular to the instantaneous relative wind and divided
  by that wind's dynamic pressure:
  `L = (C_y cos θ − C_x sin θ) cos²θ`, θ = atan(V s(t)/U), as in `analysis/plunge_data.py:lift()`.
  Never use the raw plate-frame `Cl` column. It is the plate-normal force, which includes D sin α (3 % of the lift
  already at 0.5°, since C_D ≈ 0.14).
- **Input: the angle α(t) = atan(V s(t)/U)**, not the plunge velocity x = V s(t)/U = tan α that `deconvolve.py` uses.
  - At 8°, tan α is 0.65 % larger than α, which would masquerade as nonlinearity.
  - With the angle as input, "linear" means L = A ∗ α̇, consistent with the static C_L(α).
  - At 0.5° the change rescales the existing kernel by 1.00003, so the kernel stays valid.
  - In the cases, `V = tan(dA)` in the coded BC still gives final angle = dA exactly.
- **Reynolds number.** The relative speed is sec α, so Re_eff = 500 sec α, which is +1 % at 8°. State this in the
  paper; do not correct for it.

## 4. The model under test (frozen)

The prediction for a run of amplitude Δα and ramp duration T_p is the linear response to its own input α(t):

    L_lin = A ∗ α̇_Δα.

For T_p already in the kernel set (0.05, 0.1, 0.2, 0.5, 1), write α̇_Δα = (Δα/0.5°) α̇_0.5 + r(t). The residual r
exists only because atan is not linear in V, and it is O(Δα²) relative. Then

    L_lin = (Δα/0.5°) L_0.5(t)  +  A ∗ r.

The first term is the **measured** 0.5° run, so it carries no deconvolution error. The kernel enters only through the
small correction A ∗ r, so its fit error (~10⁻³) is suppressed by a further factor O(Δα²). This makes the test
measure nonlinearity almost alone. For new input shapes (harmonic motion, §5), the full A ∗ α̇ is used, and the
kernel error of ~10⁻³ (from the convolution-consistency mismatch) sets the floor: bounds tighter than ≈ 0.3 % are not
resolvable there.

## 5. Inputs

| input | role | amplitudes | phase |
|---|---|---|---|
| ramp T_p = 0.1 | step-like: biggest added-mass peak, strongest starting vortex, probably the worst case | 2°, 4°, 8° | 1 |
| ramp T_p = 1 | slow, close to quasi-steady: shows how much of the error is purely static | 2°, 4°, 8° | 1 |
| harmonic plunge | the typical use of a linear model (flutter, gusts). Error in 1st-harmonic amplitude and phase, plus 3rd-harmonic size | 2 reduced frequencies × 2 amplitudes | 2, decided after phase 1 |

Phase 1 is **six ramp runs**. A reference at 1° exists already (T_p = 0.1).

**Why three amplitudes suffice.** The plate is symmetric, so the first nonlinear term is cubic and the relative error
should scale as e ≈ c Δα². The 2 : 4 : 8 ladder checks that each doubling multiplies the error by about 4. If so,
Δα_max(ε) = √(ε/c) follows for any ε without bisection. If 8° breaks the scaling, higher orders are present, and we
add 6°.

## 6. Error metrics

A single max|error|/max|L| would hide the circulatory error, because at T_p = 0.1 the added-mass peak is 6.5 times the
final lift. So three metrics are reported separately:

1. **e_peak:** error at the ramp peak, relative to the peak (added mass; expected to be the most linear part).
2. **e_trans:** max |L − L_lin| over t > t0 + T_p, relative to the final lift (the circulatory build-up, which is what
   the kernel is for).
3. **e_final:** error at t = 40, relative to the final lift (the static ceiling, taken from the runs themselves, so no
   steady runs at mismatched Re are needed). Compare it with the steady sweep `ell_re500/steady_aoa*` as a check.

**How to read the result:**
- If e_trans reaches ε at a smaller Δα than e_final does, the dynamics become nonlinear before the static curve.
- If both reach ε together, the static curve is the only limit.

## 7. Interpreting a failure (no modelling, only diagnosis)

L(a) = a L1 + a³ L3 + O(a⁵), so L3(t) = [L(2a) − 2 L(a)]/(6a³) comes straight from the 2°/4° pair. Its shape
classifies the nonlinearity for the paper's discussion:

- L3 ∝ S(t), the linear step shape: Hammerstein, i.e. a static map followed by linear dynamics.
- L3 ∝ S(t)³: Wiener, i.e. linear dynamics followed by a static map.
- Anything else: dynamic nonlinearity. Examples are wake roll-up (the Eldredge regime needs α ≫ 1.4°, so its t^(−1/3)
  early behaviour may appear between 4° and 8° at T_p = 0.1), a leading-edge bubble during fast ramps, or wake
  deflection.

The added mass should stay linear in the input acceleration in every case.

## 8. Run settings

- **Mesh and duration:** E800 (R = 30), t0 = 0.1 to t = 40. This matches the 0.5° runs, so the far-field error is the
  same in the run and in L_lin to linear order and cancels.
- **Time step:** the dt schedule of the existing run with the same T_p.
- **Build:** `SRC=<plunge_frame> ./make_plunge.sh linrange/plunge_da<dA>_Tp<Tp> <dA> <Tp>`, then
  `decompose_coded.sh`. Check the coded block in every processor's `0/U`.
- **Courant check first:** before the 8° runs, run a short benchmark at 8°, T_p = 0.1, through the ramp. A stronger
  tip vortex may need a smaller dt. Abort automatically on max Co, and keep every write.
- **Cost:** to be measured from the existing T_p = 0.1 and T_p = 1 logs before launch.
- **Rules:** one case per machine at a time. Never use machine B unless the user asks explicitly.

## 9. Open decisions (user)

1. Tolerances: 1 / 2 / 5 % proposed.
2. Phase 1 = six ramps (2°, 4°, 8° × T_p = 0.1, 1).
3. Machine: local (6 ranks) or cfd-test (busy with the R100 run until ≈ 2026-12-07 03:00–05:00).

### Phase 1 launched 2026-12-06 17:20 (user: "distribute just phase 1 between machine B and this machine, 6 cores each")

Cases are built in `moving_airfoil/linrange/` with `make_plunge.sh` from `plunge_frame` (E800) and decomposed to 6
ranks. Each was diffed against its 0.5° reference: only V differs. The run uses the default `run_plunge.sh` dt
schedule to t = 40, identical to the references.

| machine | cases | how |
|---|---|---|
| local, 6 ranks | T_p = 0.1 at 8°, 4°, 2° | series `linrange/run_local_series.sh` (pidfile `series_local.pid`); snapshots every 0.05 in the ramp phase, every 2 in the hold |
| machine B, 6 ranks (2 cores left free) | T_p = 1 at 8°, 4°, 2° | `$REMOTE_B_DIR/ztp_linrange/`, **one case at a time, started by hand, no chained queue**; writes only at phase ends (disk 99 %) |

Cost is about 0.8–1.5 s/step, ≈ 5 h per case, so ≈ 15 h per machine. Phase 2 (harmonic) is not planned; it will be
decided after phase 1.

## 10. Paper output

- A table of Δα_max at 1 / 2 / 5 %, by input type and metric.
- A log-log figure of e against Δα, with the Δα² lines and the static-curve deviation drawn.
- One paragraph on what the L3 shape says (§7).
- Also correct the sentence in sec_ramps.tex that describes L = f(Δα)(A ∗ ẋ) as a system that passes convolution
  consistency. It is a per-run gain, not a causal Hammerstein system, and a true Hammerstein system passes consistency
  only approximately for slow ramps.

## Design history

- **Rejected: the plate-normal force as output** (proposed and withdrawn 2026-12-06). It is exactly linear in inviscid
  theory, but it is not the lift, and at Re 500 it differs from the lift by D sin α.
- **Changed: from a "linear region = static linear region" hypothesis to "static linearity is the ceiling".** That
  correction came from the user.

## 11. Phase 1 results (2026-12-07, `analysis/linear_range.py`, figure `analysis/figs/linear_range.pdf`)

All six ramps ran to t = 40. Model: L_lin = k L_0.5 + A∗r (atan correction; it is 3.2 % of final lift at 8°, T_p = 0.1).
Errors are relative to final lift, except e_peak (relative to the ramp peak).

| T_p | Δα | e_peak | e_end (u ≤ 0.2) | e_build (max, u 0.2–5) | e_final | steady sweep |
|---|---|---|---|---|---|---|
| 0.1 | 1 | −0.03 % | −1.38 % (floor) | +0.17 % | −0.06 % | −0.06 % |
| 0.1 | 2 | −0.06 % | +1.56 % | +0.28 % | −0.30 % | −0.31 % |
| 0.1 | 4 | −0.09 % | +2.35 % | +0.63 % | −1.42 % | −1.45 % |
| 0.1 | 8 | −0.26 % | +4.44 % | +2.56 % (u 1.7) | −10.36 % | — |
| 1 | 2 | −0.01 % | — | +0.16 % | −0.30 % | −0.31 % |
| 1 | 4 | −0.01 % | — | +0.40 % | −1.42 % | −1.45 % |
| 1 | 8 | +0.14 % | — | +2.26 % (u 1.8) | −10.36 % | — |

- **The static curve is the binding limit.** e_final is identical for both T_p and matches the steady sweep. It gives
  Δα_max = **3.4° (1 %), 4.5° (2 %), 6.2° (5 %)**. The transient build-up error stays below e_final at every amplitude,
  and reaches 1 % only at 5.0° (T_p = 0.1) and 5.8° (T_p = 1).
- **e_end is at the repeatability floor up to 4°.** The 1° run already shows 1.4 % of final lift there (≈ 0.2 % of the
  instantaneous lift, which is up to 6.5× final during the added-mass peak). Only 8° rises above it (4.4 %).
- **Higher orders beyond 4°.** The doubling ratios of e_final are 4.7 (2→4) and 7.3 (4→8). E(40)/Δα³ is −12.2, −14.4,
  −26.2 rad⁻³. The cubic fit (a3 = −12.8) predicted 5.1 % at 8°; the measured value is 10.4 %.
- **Shape (§7): neither Hammerstein nor Wiener.** The residual is positive during the build-up (u ≲ 3) and changes sign
  at u ≈ 3–5. It reaches its static value slowly: 50 % at u ≈ 7 and 90 % at u ≈ 18.5. Those ages are the same for
  2°, 4°, 8° and both T_p, so the nonlinearity has its own slow time scale, much slower than the linear deficit (6 % left
  at u = 7). Static-map shapes misfit by 25–37 % rms. Since the run is on R = 30, the slow approach may partly be
  the domain.
- Phase 2 (harmonic) remains unapproved.
