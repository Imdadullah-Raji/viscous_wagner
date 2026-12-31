# Lift decomposition of the plunge kernel K_h(u), HS0.01, Re 200/300/400: plan, results, hypothesis register
(Public copy: entry X1, a collaborator's unpublished results, is reduced to a pointer.)
(Original plan written 2026-12-26 before any computation; results under "Outcome" below.)

## Hypothesis register (opened 2026-12-26; update status here, keep the history)
Clock: s = u/u_min.  "Fall" = s 0.25 -> 1, "rise" = s 1 -> 3.  Numbers from decomp.out, te.out, cross_re FINDINGS.
Phase labels of K_h(u) (user, 2026-12-31); always written "phase A" etc., because B is also the plate-impulse term and
A1-A4 its sign split in this note (and A_c, B were the old kernel names):
  phase A = early high transient (starts above Wagner, ~u^-1/2) and the fast fall, down to phase B;
  phase B = the minimum, the band K_h < 1.05 K_h,min = s 0.63-1.59 at every Re (definition used in FINDINGS 2026-12-31);
  phase C = the intermediate rise after the minimum;
  phase D = the slow tail towards the static value. C/D boundary not pinned yet.
C_TE is named the "trailing-edge singularity strength" (measured analogue of T&R 2019's B_s, up to normalisation).

### H1 (user). The fall is negative leading-edge vorticity carried away from the LE.  STATUS: secondary.
- A2 (aft motion of the negative group's centroid) = ~21 % of the fall of 2B, about a quarter of the net fall of K_n.
- A2 keeps growing after the minimum (-0.19 to -0.27 at s = 3) instead of reversing, so it cannot set the minimum.
- No negative vorticity is shed into the wake in the window (2W is monotone).
- Caveat: A2 is the motion of a centroid; it includes new negative vorticity appearing further aft, not only transport.

### H1b (user). The rise is trailing-edge vorticity convected downstream.  STATUS: confirmed (bookkeeping).
- s 1 -> 3: 2W gains +0.46 to +0.50 while 2B changes by -0.14 to +0.03.  The viscous wake is weaker (Gamma_w 12-15 %
  below Wagner at s = 1) and slower (U_w = 0.80-0.96 U at s = 1, 0.75-0.85 U at s = 3).

### H1c (user). The negative "shed" vorticity seen at s = 3 cannot come out of the boundary layer.  STATUS: resolved.
- It is the old base wake shifted relative to the plate: omega' ~ -delta d(omega_base)/dy, profile correlation 1.000,
  delta = 0.9-1.3 x the plunge displacement.  Zero net circulation per column; no lift.

### H2 (Claude). The minimum is set by the viscous trailing edge relaxing to the Kutta condition.  STATUS: lead, timing only.
- For: C_TE (strength of the 1/sqrt(1-x) pressure jump at the TE) is positive early, crosses zero at
  s = 1.04 / 1.00 / 0.98 (Re 200/300/400), overshoots to -0.05 at s ~ 2.  The shedding slows as C_TE -> 0, and the
  shedding (A1 + A3, ~80 % of the 2B fall net of A4) is what falls.
- Against / open: the coincidence is approximate and drifts with Re (see H4); the zero time depends on the band used
  (0.83-0.94 in 3e-4..3e-3 c).  The band is deep inside the triple deck (streamwise length Re^-3/8 c = 0.14/0.12/0.11 c).
- Tests (ids in the consolidated list below): (a) = P1, (b) = P3, (c) = P5, (d) = P6.
  (a) C_TE in a band scaled with Re (x in units of Re^-3/8) instead of fixed chord fractions;
  (b) Re 100 and 1000: check whether the HS rate steps saved wall-pressure surfaces; if not, dense restarts;
  (c) relaxed-Kutta Wagner: impose the measured C_TE(u) as the TE condition in unsteady thin-airfoil theory and see how
      much of the dip it reproduces (the slow wake and the LE build-up would still be missing);
  (d) causal: change the TE condition (geometry, or a more viscous edge region at fixed Re); u_min should follow the C_TE zero.

### H3 (user). Taha & Rezaei's TE singularity (JFM 868, 2019) as a reduced-order model of the Kutta lag.
STATUS: right slot, wrong dynamics as published.  (Full linearisation: viscous-wagner/moving_airfoil/reports/taha_rezaei/.)
- Their B_v is a relaxed-Kutta singular term in the TE pressure, the same form as C_TE/sqrt(1-x).
- For 0 < k << R^{1/4} (k = omega b/U) the time derivative drops out of the lower deck.  They stress this is not
  quasi-steady: the equivalent angle alpha_s is built from the unsteady thin-airfoil coefficients (a0, a1, a2), which
  carry C(k).  But the lower deck answers that angle instantly, so the model has no clock of its own: linearised,
  K_v = phi - kappa(phi/2 + w*phi) - 2 b kappa w (w = d phi(2u)/du), with Re entering only through the amplitude kappa.
  The only clock is convective; K_v is monotone (0.39 -> 0.78 at Re 500 with kappa from the static slope), no minimum.
- Validity: the dip band (|C^| minimum, k = 2.1 / 2.8 / 3.6 at Re 200/300/400; 6.3 at Re 1000) against
  R^{1/4} = 3.8 / 4.2 / 4.5 (5.6): k/R^{1/4} = 0.56-0.81 (1.1), not << 1.  In time: (b/U) R^-1/4 = 0.13/0.12/0.11
  against u_min = 0.124/0.097/0.081.
- Already found (taha_rezaei_note, Re 500): kappa_TR is twice the kappa implied by the static slope; no single kappa fits
  both the slope and the pitch-plunge difference; it predicts a large loss of added mass and a positive early pitch
  kernel, both contradicted.
- Caveat: at Re 200-1000 there is no overlap region (Re^-3/8 c = 0.11-0.14 c is not small) where an outer B_v could be
  read off; the measured C_TE is the near-edge jump.  Compare shapes, not magnitudes.
- ROM candidate: keep the slot, give it its own relaxation on the s clock, B_v = kappa (g * S) with
  g(u) = G(u/u_min(Re)), G fitted to C_TE(s) (P4), then tested by P5.

### H4 (user). u_min ~ Re^-0.61 is an effective exponent: a blend of LE creep and Kutta relaxation.  STATUS: open, first look supports.
- First look (no new computation; u_TE = s_TE u_min from te.out):

  | band (1-x) | u_TE Re 200 / 300 / 400 | exponent 200-300 / 300-400 / 200-400 |
  |---|---|---|
  | 3e-5..3e-4 | 0.1288 / 0.0966 / 0.0791 | -0.710 / -0.696 / -0.704 |
  | 1e-4..1e-3 | 0.1253 / 0.0931 / 0.0758 | -0.733 / -0.714 / -0.725 |
  | 3e-4..3e-3 | 0.1160 / 0.0841 / 0.0672 | -0.793 / -0.784 / -0.789 |
  | u_min      | 0.1241 / 0.0967 / 0.0811 | -0.615 / -0.612 / -0.614 |

  The TE clock alone is steeper than u_min in every band.  If u_min blends two clocks, the other must be shallower
  than -0.61 (a diffusive -1/2 would qualify).
- The local exponent of u_min drifts from -0.624 (Re 100-200) to -0.603 (500-1000): the steeper process weighs more at
  low Re, the direction a steep + shallow blend gives.  Not discriminating alone: one process with a slowly varying
  exponent does the same.
- Prediction that separates H4 from strict H2: s_TE drifts as ~Re^-0.09 (band 1), giving s_TE ~ 1.10 at Re 100 and
  ~ 0.90 at Re 1000; strict H2 says s_TE = 1 at every Re.
- Tests: (a) = P2, (b) = P1, (c) = P3.
  (a) define an LE clock from decomp_re*.npz (e.g. when dGamma-/du or the LE share of shedding reaches a fixed
  level, or the X- drift) and fit its exponent; (b) H2(a), to remove the band dependence; (c) H2(b), Re 100/1000 TE timing.

### H5 (Claude, 2026-12-30). The early excess above Wagner is the diffusive wall layer answering the sudden slip.  STATUS: candidate.
- Facts (EARLY_RESOLVE_DESIGN.md sec. 7-8, FINDINGS): at Re 500 A_c = 13.2 (u = 1e-3), 9.13 (2e-3), 3.66 (0.01), 2.61 (0.02)
  against Wagner's pi..3.2; mesh-converged to 1 % only down to u ~ 1.5e-3; local exponent p = -dlnA/dlnu = 0.53-0.62 on
  2e-3..1e-2 (close to 1/2); singular vs finite u -> 0 limit OPEN.  Linear in amplitude down to u = 2e-4 (1 deg vs 0.5 deg,
  |d| <= 1.3e-3), so not Graham's nonlinear starting-vortex term.  Excess impulse I(0.02) - I_inv = 0.173, 0.110, 0.082,
  0.065, 0.055, 0.023 (Re 100..1000): larger at low Re, no single power law (local exponents -0.65 to -1.23).
  A collaborator's force partition (X1, numbers not reproduced here) bears on this.
- Candidate: the step in w makes the potential flow slip along the plate (slip singular at both edges); no-slip cancels it
  with a wall layer of thickness sqrt(nu u), whose wall vorticity ~ slip / sqrt(pi nu u).  The viscous force element
  (wall vorticity x tangential gradient of the plate potential) then goes as sqrt(nu/u) = Re^-1/2 u^-1/2: the measured
  u-exponent.  Wagner builds the same bound sheet instantly (no time scale), so it has no such excess.
- Against: predicts the coefficient ~ Re^-1/2 (times an edge log); the measured early excess falls faster with Re
  (-0.65 to -1.23).  The edges (where slip and potential gradient are both singular) must matter and are not modelled.
- Tests: the collaborator's viscous wall term split by location at u < 0.02 for Re 100/500/1000 (dense restarts running
  2026-12-30), checked for u^-1/2 and Re^-1/2; the Re 500 tau = 0.005 run gives more of the u < 0.01 range.

### External input X1 (2026-12-30)
A collaborator computed a force partition (vortex-induced / viscous / acceleration parts, split by edge zones) of the
Re 500 dense restart and asked for the further dense restarts (ratestep/*_w0.0025, re100/re1000 HS0.01_w0.0025).
Their numbers are not reproduced in this public copy until they agree to publication.

### Observation O1. C_TE crosses zero near s = 1.  STATUS: holds at Re 200-400, drifting.
- Sign checked against the velocity field (2026-12-30, Re 300, cache_re300.npz, Savitzky-Golay d/dt / wdot0): step-problem
  vertical velocity on the wake line just behind the TE (x = 1.0005, 1.002) is +0.55 / +1.20 at s = 0.26, ~0 at s = 1.01
  (+0.004 / +0.032), negative after (-0.08 / -0.15 at s = 2), ~0 by s = 5; the lower side near the TE moves aft and the
  upper side forward early.  So C_TE > 0 = flow round the TE from below (plate short of its Kutta circulation), as stated.
  Note: this is the viscous-region sign (pressure pushes fluid round the edge); the inviscid Bernoulli reading of the
  same flow would give the opposite sign of the pressure jump, so the measured C_TE must not be read with inviscid intuition.
- Zero at s = 1.04 / 1.00 / 0.98 (Re 200/300/400, band 3e-5..3e-4 c); earlier in wider bands (0.83-0.94).
- It is the only evidence for H2, and it is a coincidence in time, not a mechanism.  It is weakened if the drift continues
  (H4 prediction: s ~ 1.10 at Re 100, ~ 0.90 at Re 1000); it would be strengthened if a Re-scaled band (P1) puts the zero
  at s = 1 at every Re.  Settled by P1 + P3.

### Observation O2 (2026-12-31). The pitch trailing edge relaxes on the same s clock, scaled by the 3/4-chord rule.  STATUS: measured.
pitch_te.py / pitch_te.out / fig_pitch_te.py (figs/D6_pitchTE), Re 200/300/400, PS0.01-x50 minus HS0.01, wall pressure from the
plate faces' owner cells (side by geometry; patch names plate_upper/lower are swapped in these meshes; = surfaces p to 4e-12).
Pitch-rate load l_B = (J_PS - J_HS)/thetadot0 (no time derivative; integrates to B from forces within 0.005). Plunge C_TE reproduced exactly.
- C_TE,B = 0.25 C_TE,h within ~10 % for s <= 0.75 (s 0.25: 0.106/0.098, 0.091/0.084, 0.090/0.083 for Re 200/300/400).
- C_TE,B crosses zero at s = 1.21 / 1.12 / 1.08 (band 3e-5..3e-4; 0.91-1.17 in wider bands), a little after plunge (1.04/1.00/0.98);
  overshoot about half the rule's (-0.004..-0.008 vs -0.012 at s = 2); back through zero at s = 2.7 / 3.3 / 3.7 (plunge 5.5 at Re 400).
- B = 0.25 K_h + deficit. The rule part carries the dip; the deficit (-1.21/-1.09/-1.06 at s = 0.25 -> -0.66/-0.60/-0.56 at s = 3)
  rises faster than the dip falls, so B is monotone. After removing the inviscid pointwise difference of the two loads
  (sqrt(1-x)(4x-1)/sqrt(x): pitch-rate load is elliptic 4 sqrt(x(1-x)), no LE singularity) the deficit is spread over 0.05 < x < 0.95,
  not concentrated at either edge: the rotation's camber-like load is weaker than inviscid and recovers with time.
- Bearing on H2: the TE Kutta relaxation is common to plunge and pitch and on the same s clock; B has no minimum because a separate,
  chord-distributed deficit masks the rule part's dip, not because the TE behaves differently. H2 is not weakened by "B has no dip".
  The deficit's own clock is not yet characterised.

- (2026-12-31, user: "the 3/4 breakdown and the negative lift come mostly from the leading edge") Where B's load sits vs inviscid.
  Inviscid estimate per region: l_B,inv = 4 sqrt(x(1-x)) + (phi(2u) - 1)/4 * 4 sqrt((1-x)/x) (exact Wagner phi; totals exact, e.g. 0.823
  at u = 0.1 as in FINDINGS; the regional shape of the wake-induced part is approximated by the flat-plate shape). At u = 0.1,
  regions 0-.05 / .05-.25 / .25-.5 / .5-.75 / .75-.95 / .95-1:
    inviscid  -0.182 +0.033 +0.322 +0.386 +0.238 +0.026  (sum +0.823)
    Re 200    -0.184 -0.147 +0.029 +0.052 -0.012 -0.007  (sum -0.269)
    Re 400    -0.181 -0.114 +0.080 +0.094 -0.000 -0.014  (sum -0.135)
  The negative load does sit in the front quarter, but the first 5 % carries the inviscid value (rotation load has no LE suction;
  the starting wake removes LE-shaped load). The shortfall against inviscid is over 0.05 < x < 0.95, largest at 0.25-0.75.

### Observation O3 (2026-12-31). Which vorticity carries the deficit of B against inviscid theory. STATUS: measured (Re 200/300/400).
Scripts: pitch_impulse.py (split), pitch_impulse_inv.py (inviscid regional reference), pitch_impulse_sign.py (sign split),
fig_pitch_impulse.py -> figs/D7_pitch_impulse.  Outputs pitch_impulse*.out / .npz.
- Impulse of the pitching plate about the TE, linearised in theta (plate axes):  B = T + Rot + Shed.
  T = 2 d/dt int_{x<=1,|y|<=1} (x-1)(omega'_PS - omega'_HS) dA / thetadot0  (disturbance vorticity ahead of the TE);
  Rot = 2 (thetadot/thetadot0) int_{x<=1} y omega_PS dA  (attached vorticity turned with the plate);  Shed = B_load - T - Rot.
  T and Rot change < 0.002 with the box (|y| <= 0.5..3.9, x_in = -0.5..-1.9).  Behind the TE the plate-axis split is unusable
  (the old base wake does not rotate with the plate; T_wake + Rot_wake swing by O(1) with x_out), hence Shed as remainder.
- Rot = -4 int_0^1 delta* dx exactly (integrate y omega across each boundary layer); measured -0.315 / -0.257 / -0.222,
  Rot sqrt(Re) = -4.45 at all three Re (Blasius -4.59).  A viscous DIRECT FEEDTHROUGH on thetadot, absent in inviscid theory.
- Deficit B - B_inv (inviscid = 3/4 rule on exact Wagner):
    Re 200: s 0.18: -1.21 = dT -0.90, Rot -0.32, dS 0.00 | s 1: -1.06 = -0.59, -0.32, -0.16 | s 3.5: -0.86 = -0.23, -0.32, -0.31
    Re 300: s 0.23: -1.15 = -0.88, -0.26, -0.01        | s 1: -1.02 = -0.63, -0.26, -0.14
    Re 400: s 0.28: -1.11 = -0.86, -0.22, -0.02        | s 1: -0.99 = -0.65, -0.22, -0.12
- dT by region (measured minus the inviscid Wagner bound sheet in the same region; inviscid c = 0.500 check within 3 %):
  early the whole dT sits in the LE region x < 0.1 (Re 200 s 0.18: LE -0.98, plate +0.08, TE 0.00); later it moves to
  the plate region 0.1-0.9 (min -0.50 at all three Re) while LE returns to the inviscid value. LE/plate handover at
  s = 0.85 / 1.09 / 1.33, i.e. u = 0.105 / 0.105 / 0.108: a CONVECTIVE clock (about the time to cross the 0.1-chord region),
  not the s clock.  LE dT zero at u = 0.18 / 0.155 / 0.15.
- Sign split: the LE-region dT is counter-clockwise (+) disturbance vorticity building up at the LE (Gamma+_LE 0.14 -> 0.18 per
  thetadot0, max at u ~ 0.16); afterwards Gamma+ grows on the plate (0.02 -> 0.19 by s = 4) as it is carried aft.  TE region ~ inviscid.
- Reading: in vorticity terms the user's statement holds: the early breakdown of the 3/4 rule is counter-clockwise vorticity made
  at the LE (about 3/4 of the early deficit), plus the BL-rotation feedthrough (about 1/4); shed vorticity matters only later.
  In load terms the same LE vorticity lowers the pressure jump over the mid and rear chord (O2 regional loads), so the two
  pictures agree.  Caveats: region boundaries are fixed lines, so "LE -> plate" includes transport across x = 0.1; the
  inviscid regional split uses the Wagner wake (flat, at U); plate-normal, not wind axes (tilt cancels between the twins).
- CORRECTION (2026-12-31, same day): the regional attribution is NOT invariant.  Moving the impulse origin x0 (T_R(x0) =
  T_R(1) + 2(1-x0) dGamma_R/dt, inviscid reference recomputed with the same origin; pitch_impulse_origin.out):
    Re 200 s 0.24, dT LE / plate / TE | sum:  x0=1 (TE) -0.84 -0.02 0.00 | -0.86;  x0=0.5 -0.41 -0.07 -0.01 | -0.49;  x0=0 (LE) +0.02 -0.12 -0.02 | -0.12
  With the LE origin the LE share vanishes and the deficit moves into S (vorticity behind the TE).  Same at Re 300/400.
  So "the LE carries 3/4 of the deficit" is a property of the TE-origin bookkeeping, not of the flow.  Likewise Rot merges into
  T in inertial axes (a near-wall dipole layer).  Invariant facts: total B; Rot's value -4 int delta* thetadot as the turning rate of
  the steady-BL impulse (conditional on rigid co-rotation as the reference); the counter-clockwise circulation Gamma+_LE ~ 0.14-0.18
  per thetadot0 that the pitch rate creates at the LE, saturating at u ~ 0.16; the convective handover time u ~ 0.105.
  Causal test proposed (P7): linear superposition by INPUT location - apply the pitch-rate wall input only on x < 0.1 and only on
  x > 0.1 (transpiration + first-order BL-shift slip on a fixed plate), validate the full-input sum against PS - HS, and read the
  share of the deficit caused by the front input.  Not started.
- Open: why does a pure pitch rate make counter-clockwise vorticity at the LE?  Candidate: the LE wall moves up at thetadot/2
  (rotation about mid-chord), so the LE boundary layer sees the moving wall.  Not tested.

### Proposed work (consolidated 2026-12-26; nothing started)
| id | what | tests | data | cost |
|---|---|---|---|---|
| P1 | C_TE in a band scaled with Re (1-x in units of Re^-3/8) instead of fixed chord fractions | O1, H2, H4 | existing decomp_re*.npz | minutes |
| P2 | LE clock: a time scale of the negative group (when dGamma-/du, or the LE share of shedding, reaches a fixed level; or the X- drift), and its Re exponent; is it shallower than -0.61, and does a combination with u_TE give u_min? | H4 | existing decomp_re*.npz | minutes-hour |
| P3 | Re 100 and 1000 TE timing: first check whether the HS rate steps saved postProcessing/surfaces at dense times; if not, restart HS0.01 from t = 0.1 with dense surface (and field) output | O1, H2, H4 | Re 100/1000 runs | check: minutes; restarts: hours (Re 1000 ~8 h on machine B) |
| P4 | C_TE dynamics: fit one shape G(s) to C_TE(s) (candidates: damped second-order, difference of two exponentials), g(u) = G(u/u_min(Re)), as a relaxation for the TE singular term, B_v = kappa (g * S) | H3 (ROM) | existing te.out / decomp npz | hour |
| P5 | Relaxed-Kutta Wagner: unsteady thin-airfoil theory with the measured C_TE(u) (or the P4 fit) imposed at the TE instead of Kutta; how much of the dip does the TE lag alone give? (the slow wake and LE build-up stay missing) | H2, H3 | existing | hours (new code) |
| P6 | Causal run: change the TE condition at fixed Re (TE geometry, or a locally more viscous edge region); u_min should follow the C_TE zero if H2 holds | H2 | new mesh/case, needs design | days |

### Literature checked
- Graham (1983, JFM 133, section 2.6): viscous delay after an impulsive start ~ (c/U) Re^(1-2K), K = 2 for a flat plate:
  Re^-3.  It compares the nonlinear spiral roll-up scale with sqrt(nu t).  For a non-impulsive input that argument makes
  the delay depend on amplitude, which the linear u_min does not (cross-convolution checks), so it is not the source of
  -0.61.  Taha & Rezaei (JFS 93, 2020) quote it as motivation for viscous high-frequency effects.
- Files: viscous-wagner/references/taha_2019.pdf, taha_rezaei2020.pdf, Graham_1983_JFM.pdf.

## Original plan (2026-12-26, written before any computation)
### Question
Why does K_h start high, drop to a minimum at u_min, then rise? The user's hypothesis: negative leading-edge vorticity
carried downstream (along the surface or shed) causes the drop, and positive trailing-edge vorticity convected into the
wake causes the later rise.

### Basis (checked 2026-12-26)
- Vortex impulse: C_L = 2 d/dt ∫ x ω' dA (ρ = U = c = 1). In the near-field box x ∈ [−0.5, 1.5], |y| < 1 it reproduces
  the measured C_L of HS0.01: 1.711 vs 1.711 (s = 0.1), 1.968 vs 1.987 (s = 1), Re 200. The full domain overshoots by
  ~25 % from weak far-field vorticity (|x| > 10) multiplied by x: always use a near-field box plus a flux term
  through its boundary once vorticity leaves it.
- The run is a ramp in w, so K_h(u) = (2/ẇ0) d²/dt² ∫ x ω' dA. The Z/P sheets show the ramp response (a running
  average of the step response); the minimum is in the rate field ∂ω'/∂t.
- The off-axis negative wake lobes at s ≈ 3 are the old base wake shifted relative to the plate: ω' ≈ −δ ∂ω_base/∂y,
  profile correlation 1.000, δ_fit = 0.9–1.3 × h(t) = ∫w dt. Each column has zero net circulation → no lift.

### Decomposition to compute
Linearised vorticity transport, x-moment taken over the box (per unit ẇ0, against s = u/u_min, Re 200/300/400):
1. Wall generation: vorticity flux created at the plate faces, σ = −ν ∂ω'/∂n, weighted by x (upper + lower faces).
2. Disturbance vorticity carried by the base flow: ∫ U_base,x ω' dA, split by sign of ω' and by region (front half,
   rear half, wake).
3. Base vorticity carried by the disturbance velocity: ∫ u'_x ω_base dA (contains the "old wake shift").
4. Viscous diffusion inside the box, plus the flux through the box boundary.
Check: sum of terms = 2 dM/dt = measured C_L(t) − C_L(t0) and its time derivative = ẇ0 K_h.
Prediction of the hypothesis: the negative-vorticity transport term produces the drop toward u_min, and the positive
wake term the later rise.

### Notes
- Data: cache_re{r}.npz (U, u', ω', Q'), foammesh.py (LSQ gradient, cell areas), circ.py (regions), plate_field.py.
- ω' near the leading edge is under-resolved on the plotting grid; do the integrals on the cells, not on the grid.

## Outcome (2026-12-26): built as decomp.py / wagner_split.py / fig_decomp.py (figs D1-D4), output decomp.out
- The planned Eulerian split was changed: for a stationary plate the first moment of the wall vorticity flux equals the
  pressure lift exactly (Lighthill: sigma = dp/ds on the wall), so "wall generation" = K_n identically, and the
  transport terms integrate to zero.  That split is a tautology, so it was replaced by:
  1. chordwise step load l(x,u) from wall pressure (= the generation term resolved along the chord; exact, origin-free);
  2. impulse about the trailing edge, K_n = 2B (bound, x <= 1) + 2W (near wake, 1 < x <= 2) + R (outside), compared
     with the same split of inviscid Wagner (wagner_split.py: Wagner's integral equation, phi matches exact to 5 digits);
  3. 2B split by the sign of the bound column vorticity: A1 (negative builds up), A2 (negative centroid moves aft),
     A3 (positive released at the TE), A4 (positive centroid moves).
- Numerics: discrete Stokes circulation from face velocities (telescopes exactly); the LSQ vorticity gave the same answer.
  The impulse can only be closed in a near box: the old base wake shifts at unit speed in the step problem, giving
  column-cancelling lobes to the outlet whose discrete residue is multiplied by x.  R stays within +-0.12 (Re 300/400),
  up to 0.26 at Re 200 late.  K_h (paper, wind axes) = K_n - C_D,base (0.239, 0.190, 0.161).
- Results (s = u/u_min; per unit step in w):
  * The wake term 2W rises monotonically from the start (0.74-0.77 at s = 0.25 to 0.91-0.98 at s = 1, ~1.5 at s = 3);
    no part of the dip is in the wake.  The rise after the minimum is the wake (s 1 -> 3: 2W +0.46 to +0.50, 2B ~flat).
  * The dip is in the bound term: 2B falls from 2.31-2.46 (s = 0.25) to 1.17-1.20 (s = 1), then stays at 1.03-1.24.
    Inviscid 2B over the same u falls only to 1.94/2.06/2.15 and keeps decaying.
  * Inside 2B (s 0.25 -> 1): A1 -0.70 to -0.83 (~63 % of the fall), A3 -0.38 to -0.44 (~35 %), A2 -0.24 to
    -0.27 (~21 %), A4 +0.21 to +0.30 (~-21 %).  The user's mechanism (A2: negative vorticity moving aft) is real but secondary, and it keeps
    growing in magnitude after the minimum (it does not reverse).  The negative group stays at the leading edge
    (X- = 0.095-0.098 at s = 1, centroid drifting aft at 0.02-0.05 U).
  * Viscous vs inviscid wake: shed circulation close to Wagner early (0.344 vs 0.345 at s = 0.25, Re 200; -12 % at
    s = 1), but the shed vorticity moves at only U_w = W/Gamma_w = 0.80-0.96 U (s = 1) -> 0.75-0.85 U (s = 3).
  * Load: the leading-edge 10 % carries a near-constant 1.12-1.17 from s = 0.75 on (all Re); the drop s 0.25 -> 1 is
    spread over 0-0.1 (-0.12 to -0.15), 0.1-0.5 (-0.35 to -0.37), 0.5-0.9 (-0.24 to -0.29) and 0.9-1 (-0.15 to -0.19); at s = 1 the rear 50 % of
    the chord carries zero or negative step load (0.5-0.9: +0.02/-0.06/-0.11, 0.9-1: -0.10/-0.13/-0.16).
- Open: why the bound build-up rate (A1) and TE release rate (A3) collapse on the u_min clock; and the viscous
  start (K ~ singular as u -> 0) is only seen from u = 0.02 (input tau = 0.01, 0.02 differentiation window).
- Follow-up (2026-12-26): Kelvin check: dG-/du + dG+/du = -dGw/du within 0.05.  Shedding rate dGw/du (Re 200, s 0.25 ->
  1 -> 3): 4.28 -> 2.12 -> 1.20, 75-80 % of inviscid (5.69 -> 2.66 -> 1.37) at all three Re.  Share of the shed
  circulation supplied by the negative LE group: 0.18-0.23 at s <= 1, rising to 0.37-0.49 at s = 3; the rest by
  emptying the positive TE group (lever 0.13 vs 0.9).  Effective lever 2B/(2 dGw/du) at s = 1: 0.28 viscous vs 0.36
  inviscid.  Status of the "LE negative vorticity convected away" hypothesis: secondary (A2 ~21 %, does not reverse
  after the minimum, no negative shedding into the wake: 2W monotone).  Open: what sets the shedding history (viscous
  TE / Kutta relaxation) and its u_min clock.
- Trailing-edge pressure jump (2026-12-26, fig_te.py -> figs/D5_TE, te.out): near the TE the step load behaves like
  C_TE(u)/sqrt(1-x) from 1-x ~ 1e-3 down to the last face (~1e-5).  C_TE(s) collapses on s = u/u_min at Re 200/300/400:
  +0.3-0.4 at s = 0.25, ZERO at s = 1.04 / 1.00 / 0.98 (band 3e-5..3e-4 c; 1.01/0.96/0.94 for 1e-4..1e-3; 0.94/0.87/0.83
  for 3e-4..3e-3), most negative -0.046..-0.051 at s = 2.0, back to zero at s = 5.5 (Re 400; other Re end earlier).
  Reading: the kernel minimum coincides with the instant the viscous trailing edge first satisfies the Kutta condition
  (edge flow round the TE stops); before it the circulation lags Kutta, after it overshoots.  The band is inside the
  viscous TE region (triple-deck length Re^-3/8 c = 0.11-0.14 c; corrected 2026-12-26 from a wrong Re^-3/4), so C_TE is the sign/strength of the local edge pressure jump, not an
  inviscid singularity strength.  Coincidence in time at three Re, not yet a causal proof.
