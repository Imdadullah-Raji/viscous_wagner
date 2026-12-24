# Re 100 campaign: pilots (started 2026-12-17)

Goal: decide mesh/domain/time-step plan for a Re 100 repeat of the A + B kernel campaign (cost est. ~30-40 machine B-h vs ~190 at Re 1000).

## Meshes (static_airfoil/zero_thickness_plate/meshes/), Re-scaling rule h1 = 0.05/sqrt(Re), n_nu = 800 sqrt(Re/500)
- ell_scaled_nnu358_nmu210_re100.msh  : R = 30, 75 180 cells, tip cell 7.70e-5, first wake cell 2.5e-5, mid-chord h1 5e-3.
- ell_scaled_nnu358_nmu236_R100_re100.msh : R = 100, inner (R0 = 30, 210 cells) kept exactly, 26 outer cells, outer ratio
  1.0045 (inner 1.0071); 84 488 cells. (nmu 227 as at Re 500 gave an outer ratio of 1.057 -> rejected; >= 240 impossible.)
- checkMesh OK on both, max non-orth 4.4, max skewness 3.77 (same tip shape as every scaled mesh).

## Pilots (local)
1. Static, SIMPLE 10 000 it, 2 ranks each, started 23:50 12-17 (run_batch.sh; pids 15737/15738/15739,
   ell_re_scaling/re100_pilot_{a0,a2,R100}.log):
   - steady_re100/steady_aoa0 (R30) -> plate-frame base for the moving runs
   - steady_re100/steady_aoa2 (R30) and steady_re100_R100/steady_aoa2 (R100) -> domain effect on C_L at 2 deg
     (Re 500 at 0.5 deg: R30 -> R100 +0.86 %).  ~0.5-0.7 s/it at start.
2. Rate step HS0.01 (re100/, tau 0.01, Tr 0.5, dA 0.5, t0 0.1, dt 5e-5, to 1.11, 6 ranks): re100/pilot_chain.sh (pid 17027)
   waits for the 0 deg case, builds re100/frame_base (make_frame_base.sh, nu reset 2e-3 -> 1e-2, checked), builds HS0.01,
   waits for the 2 deg pilots, then runs. Purpose: where the early A_c structure sits at Re 100 (Re 1000: dip at u ~ 0.05)
   -> can tau / dt be larger for the rate steps.  Reusable as production if the R30 domain is kept.

## 2026-12-18 00:30 static pilots done (10 000 it, 0.16 s/it on 2 ranks, ~25 min each)
| case | C_L | C_D | dC_L last 1000 it |
|---|---|---|---|
| 0 deg R30 | 7e-11 | 0.357933 | 1e-10 |
| 2 deg R30 | 0.1462887 | 0.359908 | -1e-8 |
| 2 deg R100 | 0.1473096 | 0.359229 | -1.5e-8 |
Domain R30 -> R100: C_L +0.70 % (Re 500 at 0.5 deg: +0.86 %) -> domain effect NOT larger at Re 100; keep R = 30.
Lift slope (R30) 4.19 /rad (Re 500 ~4.9, Re 1000 5.19).
- HS0.01 first launch FAILED at start (00:24): pilot_chain.sh never decomposed the case (coded BC needs decompose_coded.sh).
  Fixed in the script; decomposed by hand and relaunched 00:28 (run_HS001.sh, pid 22450).  0.063 s/step on 6 ranks,
  max Co 0.03 at dt 5e-5 (Co ~ 600 dt, as predicted) -> ~25 min for 22 200 steps.

## 2026-12-18 01:00 HS0.01 pilot done (00:28-00:54, 22 200 steps, 0.069 s/step on 6 ranks local, max Co 0.031)
re100/analysis/early_A_re100.py: A_c reading (dC_L/dt / vdot0, wind axes) vs Re 500 R10 and Re 1000 HS0.01:
| | Re 100 | Re 500 | Re 1000 |
|---|---|---|---|
| static slope a1 (R30) | 4.191 | 4.934 | 5.192 |
| A_c min (dip) at u | 0.19 (2.08) | 0.070 (1.87) | 0.046 (1.77) |
| A_c(0.01) | 7.69 | 3.70 | 2.76 |
| A_c(0.45)/a1 | 0.580 | 0.614 | 0.611 |
Dip location scales ~Re^-0.6 (500->1000: x1.52, 100->1000: x4.1).  Early structure 3-4x wider in u at Re 100 -> tau
could be larger, but at 0.07 s/step there is no need: keep the Re 1000 tau set and the Re 1000 dt schedule (Co 10x lower).
Revised cost, Re 1000 schedule unchanged, local only: ~12-14 h for the whole campaign (static sweep ~2 h).

## 2026-12-18 06:37: static sweep 0-6 deg (R = 30 mesh)
- 11 new angles (0.5, 1, 1.5, 2.5 ... 6) built with make_steady.sh (10 000 SIMPLE it, writePrecision 12, Mesh OK, nu 1e-2);
  0 and 2 deg reuse the pilots.  Local, three run_batch.sh chains of 2 ranks, WARM=1 (seeded from nearest finished angle):
  a = 0.5 1 1.5, b = 2.5 3 3.5 4, c = 4.5 5 5.5 6 (logs ell_re_scaling/re100_sweep_{a,b,c}.log).
  About 0.32 s/it with 3 jobs -> about 53 min per angle; done about 10:15.

## 2026-12-18 07:17: plunge smootherstep ramps HR0.05 ... HR1 (user: machine B + cfd-test)
- Built: `cd re100 && SRC=frame_base ../make_plunge.sh HR<T_p> 0.5 <T_p>`; cases differ only in T_p (diff checked);
  nu 1e-2; decompose_coded.sh to 8 locally, coded block present in processor0/7 0/U.
- PHASES exactly as Re 1000 (RE1000_DESIGN.md §1; Co about 600*dt here, so 10x below Re 1000):
  HR0.05 `1.25e-4:0.65 5e-4:2 1.25e-3:40:2:2`, others `2.5e-4:<t0+Tp+0.5> 5e-4:2 1.25e-3:40:2:2`.
- machine B $REMOTE_B_DIR/ztp_re100: series.sh 8 HR1 -> HR0.5 -> HR0.2 (pid 150198, series_B.log), 0.046 s/step.
- cfd-test /home/raji/cases/ztp_re100: series.sh 8 (oversubscribed) HR0.05 -> HR0.1 (pid 174006, series_cfdtest.log), 0.078 s/step.
- First readings: max Co 0.15 (HR1 ramp, dt 2.5e-4), 0.077 (HR0.05, dt 1.25e-4).  ~37 000 steps each ->
  ~30 min per ramp on machine B, ~50 min on cfd-test (if the hold costs the same per step); all done about 09:00.

## 2026-12-18 09:05: static sweep DONE
- steady_re100/lift_coeffs_re100.csv.  All 13 angles: |dC_L| over the last 1000 it <= 1e-8 (relative <= 7e-8).
  C_L(0.5) = 0.03669865, C_L(2) = 0.14628865, C_L(6) = 0.42558544.  Slope (0-1 deg) 4.202/rad; C_L/alpha falls
  4.205 -> 4.064 /rad from 0.5 to 6 deg (Re 1000: 5.19).  C_D(0) = 0.3579.

## 2026-12-18 09:45: plunge ramps DONE, pulled, checked
- machine B HR1 07:17-07:39, HR0.5 -07:59, HR0.2 -08:22 (~21 min each); cfd-test HR0.05 07:18-08:01, HR0.1 -08:42.
- Pulled to re100/results_B/{HR1,HR0.5,HR0.2}, results_cfdtest/{HR0.05,HR0.1}: md5 match, 1555 files each.
  machine B processor dirs deleted; cfd-test copies kept (disk 2.9 GB free).
- Max Co per phase 0.08-0.15 / 0.31 / 0.77; no NaN/fatal.  Pre-t0 max|C_L| 9e-6 (Re 1000 <= 5e-6).
- Wind C_L(40) = 0.036768-0.036769 = 1.0019 x steady (all five agree to 2e-7).  HR1 relative to steady:
  t 10 -3.4e-2, 20 -8.9e-3, 30 +3.9e-4 (crosses at ~29.5), 35 +1.5e-3, 40 +1.9e-3, still rising but slowing.
  Same open problem as Re 500 §11 (+3.9e-4 at t = 40) and Re 1000 (+8.6e-5), but 5-20x larger at Re 100.
  Test proposed (DECONVOLUTION_REPORT.md §11): continue the 0.5 deg steady state with the transient solver, freestream fixed.

## 2026-12-18 09:50: cross-convolution and five-ramp deconvolution (re100/analysis)
- crossconv_re100.py (copy of Re 1000's, STEADY 0.03669865) -> crossconv_re100_2026-12-18.txt.  All 10 pairs, 4 windows:
  worst rel 9.2e-4 (HR0.05-HR0.1, t < 0.5); [10, 40] <= 2.3e-5; quadrature floor check identical.  Re 1000 worst 2.3e-3.
- deconv5_re100.py (copy of deconv5_re1000.py; same nodes, rows, weights, penalty, LOO rule) -> deconv_5run/
  (A.dat, fit.npz, report.txt, deconv_5run.png via fig_deconv_5run.py).
  LOO minimum 3.80e-4 at lambda 1e-14 (interior: checked on 1e-18 .. 1e-12), chosen 3.2e-13 (Re 1000 3.2e-9, Re 500 1e-9).
  BLIND HR0.5 from the four: rel rms 5.7e-5 (Re 1000 1.7e-4, Re 500 1.1e-4); max|dL|/peak 3.9e-4 | 1.9e-4 | 3.6e-6;
  insensitive to lambda x 1e-2 .. 1e2 (5.6-5.9e-5).  Final fit rel rms 3.3e-5 .. 2.8e-4.
- m = 1.575 at the chosen lambda but 1.53-1.65 over lambda (not resolved, as before); I(0.02) = 1.807 fixed
  (inviscid 1.634; Re 500 1.689, Re 1000 1.657): early excess impulse 0.17, 3x Re 500 and 7x Re 1000.
- A_c(u) 0.1/0.25/0.5/1/2/5/10/39.9: 2.312 2.121 2.514 3.127 3.519 3.900 4.075 4.213; A_c(39.9)/steady slope = 1.0019.
  Against the HS0.01 direct reading: within 0.03 % for u = 0.15-0.4, 0.5 % at 0.1, 1-3.5 % below 0.05 (unresolved range).
- A/A(39.9): Re 100 0.742 at u = 1 (Re 1000 0.709), 0.835 at u = 2 (0.810): after its later dip, Re 100 rises faster.

## 2026-12-18 09:33: drift test (open problem §11 of the Re 500 report)
- re100/drift_a0.5_dt1.25e-3: steady 0.5 deg solution (U, p, phi at it 10000) continued with the ramps' transient
  settings (fvSchemes backward, fvSolution PISO from HR1), inertial frame, freestream fixed, dt 1.25e-3, to t = 40, 4 ranks.
  Start-up odd-even wobble 1e-4 dies by t = 0.1; then a smooth rise: +3.1e-4 (t 0.1), +5.1e-4 (1), +7.0e-4 (2.4) relative.
  FINISHED (t = 40): relative to steady +5.1e-4 (t 1), +9.8e-4 (5), +1.44e-3 (10), +2.22e-3 (20), peak +2.55e-3 (t ~ 25),
  +2.45e-3 (30), +2.16e-3 (35), +2.11e-3 (40).  HR1 ends at +1.9e-3 (all 5 ramps agree to 2e-7): the ramps' late
  offset is the transient solver's own level, not a flow overshoot.  The transient level has not settled by t = 40
  (still moving ~1e-5/unit t); the last ~0.2 % of A_c(39.9) at Re 100 is therefore solver drift, inside the tail
  uncertainty already quoted.
- re100/drift_a0.5_dt2.5e-3 (2 ranks): odd-even sawtooth from step 1, grew from t ~ 0.25 (Co 1.54), C_L -52 by t 0.89;
  stopped.  Not used by any campaign run (ramps hold at 1.25e-3 with the coded farfield, max Co 0.77, clean).

## 2026-12-18 10:20: early-time resolution and the minima (answer to the user)
- Re 1000 calibration of a single rate-step reading (HS0.01 vs HS0.005): 3e-2 at u = 0.005, 3.5e-3 at 0.0075, <= 8e-4 for
  u >= 0.01; HS0.02 vs HS0.005: 0.8 % at 0.02, 0.4 % at 0.03, 0.1 % at 0.05.  Crude blur estimate (tau^2/56 A''/A) gives
  the SAME relative size for Re 100 HS0.01 as for Re 1000 HS0.01 at u >= 0.01 (1.9e-2 vs 1.6e-2 at 0.01, 8e-3 both at
  0.015; it overpredicts the measured Re 1000 differences ~20x) -> Re 100 HS0.01 likely good to ~0.1 % from u ~ 0.01,
  UNVERIFIED until HS0.005 / HS0.02 run at Re 100.
- Plunge A_c minimum (rate-step readings, quadratic fit): Re 100 2.085 at u 0.191; Re 500 1.873 at 0.0711; Re 1000 1.768
  at 0.0470.  u_min ~ Re^-0.61 (pairwise -0.614, -0.598, -0.609).  A_min/A_inf 0.495 / 0.380 / 0.341.  Width
  (A < 1.05 A_min) / u_min = 0.64-1.58 at all three Re: same dip shape in u/u_min.
- Pitch B: no resolved interior minimum at Re 500 or 1000 (most negative at the earliest resolvable u, then monotone up).
  B(0.005) -0.338 / -0.247, zero crossing u 0.151 / 0.084 (Re 500 / 1000; ~Re^-0.85 from two points).  Re 100: no pitch runs yet.

## 2026-12-18 17:45: cross-Re report (kernels, minimum shape, frequency responses)
- analysis/cross_re/cross_re_kernels.py -> figs/, cross_re_numbers.txt, cross_re_kernels.npz; CROSS_RE_REPORT.pdf (6 pp).
  Re 100 A_c = deconv_5run + HS0.01 reading on u in [0.005, 0.15] (wider than Re 500/1000's [0.005, 0.1]: deconv
  lambda spread 2.5 % at 0.1 at Re 100).  Re 100 reading has a 0.5 % rms wiggle at u 0.044-0.062 (not removed).
- Minimum: A_c/A_min vs u/u_min one shape (curvature in ln u / A_min 0.481 / 0.466 / 0.467); scaled by A_inf the dip
  is shallower at Re 100 but its curvature / A_inf is larger (0.238 / 0.177 / 0.159).  For u >= 0.3 A_c/A_inf ~ Re-independent
  in plain u (3 %).  u_min exponent 3-point fit -0.614.
- B: min of B/(3/4 rule) -0.48 at u 0.032 (Re 500), -0.40 at 0.020 (Re 1000); late ratio 0.52 / 0.54.
- C^ uses the INVISCID added mass (Brunton & Rowley) since m is unresolved.  Plunge C^ phase lead from k 1.4 / 4.1 / 6.4
  (Re 100/500/1000).  Mid-chord pitch |C_L/theta| / Theodorsen 0.80-0.85 (low k), 0.72-0.75 (k 1), 0.60-0.66 (k 5).

## 2026-12-18 17:50: Re 100 pitch rate step + two more plunge rate steps (user: PS0.01-x50 on machine B, HS0.005/HS0.02 local)
- PS0.01-x50 = re100/frame_base + the Re 1000 PS0.01-x50 edits (0/U inertial farfield uniform (1 0 0), plates
  movingWallVelocity; constant/fvModels removed; dynamicMeshDict copied (rate-step pitch, mid-chord, dA 0.5, tau 0.01,
  Tr 0.5, t0 0.1); correctPhi yes; writePrecision 12 / timePrecision 9).  Each edit diff-identical to Re 1000's.
  moveMesh check (dt 0.05 to 0.7, serial): rotation = formula to 6 digits, nose up, rigid to 3e-16.
- machine B: decomposePar 8; `pitch_chain.sh 8 PS0.01-x50 5e-5:0.65:0.05 5e-5:1.11:0.05:0.65` (Re 1000 recipe), pid 165953
  (chain_PS001.pid, log chain_PS001.log), started 17:50.  0.076 s/step in the rise, max Co 0.03, pcorr ~11 its.
- local: HS0.02, HS0.005 via make_ratestep.sh (SRC=frame_base), decompose_coded.sh 6;
  `series.sh 6 HS0.02:1e-4:1.12:0.05 HS0.005:2.5e-5:1.105:0.05` (Re 1000 recipes), pid 58515 (series_local_rs.pid,
  log series_local_rs.log), started 17:50.  HS0.02 0.081 s/step, max Co 0.06.  ETA: machine B ~18:20, local ~19:05.

## 2026-12-18 18:45: PS0.01-x50 done (machine B 17:50-18:14), first B reading; HS0.02 done (local 17:50-18:05)
- Pulled to re100/results_B/PS0.01-x50 (+ stageA/B logs, chain log), md5 2174 files match; machine B processor dirs deleted.
  max Co 0.031; no fatal/nan.  Pre-motion |DeltaC_L| < 1e-7 after the first-step start-up (2e-5 at t = 1e-4).
- re100/analysis/pitch_B_rs_re100.py (-> .out, .npz).  B (rate step): -0.617 (u 0.005), -0.589 (0.01), -0.493 (0.05),
  -0.420 (0.1), -0.212 (0.3), -0.085 (0.5), +0.033 (1).  Zero crossing u = 0.766 (Re 500 0.149, Re 1000 0.084):
  exponent -1.02 (100->500), -0.83 (500->1000).  Still no interior minimum (most negative at u = 0.005).
- Mover-off switch at t = 0.65: DeltaC_L transient +1.1e-4 at the first step, +4e-5 after 0.001, ~+2.5e-5 residual
  vs a cubic extrapolation of [0.62, 0.65] (Re 1000: one-step 7e-5 glitch, back on trend).  In B: 0.006 peak,
  ~0.0014 residual on u in [0.545, 1].  Check queued: PS0.01-x50-monchk (copy at t = 0.65, mover ON to 0.70,
  8 ranks oversubscribed, local, after HS0.005).
- Plunge readings, Re 100 (HS0.005 partial to t 0.83): HS0.005/HS0.01 - 1 = -1.3e-2 (u 0.01), -5.9e-3 (0.015),
  -3.5e-3 (0.02), <= 1.6e-3 for u >= 0.04 except an isolated HS0.005 glitch at u 0.0295-0.031 (-2.3 %);
  HS0.02/HS0.01 - 1 = +6.7e-2, +2.2e-2, +1.2e-2, +5e-3 (0.03), <= 3e-3 from 0.04.  tau^2 pattern -> HS0.01 bias ~+2 %
  at u 0.01, +0.7 % at 0.015, +0.4 % at 0.02, ~0.1 % at 0.03-0.05.  The 12-18 10:20 estimate (~0.1 % from u 0.01) was
  too optimistic: A_c is much steeper there at Re 100.

## 2026-12-18 19:15: HS0.005 done (local 18:05-18:54, max Co 0.015); mover-on check; report updated
- PS0.01-x50-monchk (copy at t = 0.65, mover ON to 0.70, local 8 ranks oversubscribed, 18:54-18:57): off - on =
  +7.1e-5 (first step), +1.07e-4 (peak, 3rd step), +2.1e-5 (0.652), +1.4e-5 (0.66), +4.8e-6 (0.68), +1.7e-7 (0.70).
  A transient of the mover-off restart, gone by t = 0.70; pitch_B_rs_re100.py now takes (0.65, 0.70] from monchk.
  B at the tabulated u unchanged; zero crossing 0.766.
- Re 100 B / 3/4 rule: min -0.73 at u 0.097 (Re 500 -0.48 at 0.032, Re 1000 -0.40 at 0.020); +0.04 at u = 1.
  B(0.005) ~ Re^-0.37 (100->500), Re^-0.45 (500->1000).
- All three Re 100 plunge readings show 0.4-1 % local wiggles on u 0.044-0.062, different in detail (reading noise).
- cross_re: Re 100 A_c splice now HS0.005 on [0.005, 0.025], HS0.01 on (0.025, 0.15]; Fig 3 has Re 100 B (u <= 1).
  CROSS_RE_REPORT.pdf rebuilt (6 pp).

## 2026-12-18 19:11: Re 100 pitch ramps PR1-x50 (machine B) and PR0.5-x50 (cfd-test) started (user)
- Built as Re 1000: re100/PS0.01-x50 (0/, system/, constant/) + the Re 1000 PR1-x50 / PR0.5-x50 dynamicMeshDict
  (smootherstep pitch about mid-chord, dA 0.5, Tp 1 / 0.5, t0 0.1).  moveMesh check (dt 0.05 to 1.2): angle = formula
  to 6 digits, nose up, rigid to 3e-16, both.  Twins HR1, HR0.5 (Re 100, done).
- machine B: decomposePar 8, `pitch_chain.sh 8 PR1-x50 2.5e-4:1.6,5e-4:2 1.25e-3:40:2:2`, pid 169886 (chain_PR1.pid,
  chain_PR1.log).  0.086 s/step in stage A, max Co 0.15.  ETA ~19:50.
- cfd-test: decomposePar 8, MPIRUN --oversubscribe `pitch_chain.sh 8 PR0.5-x50 2.5e-4:1.1,5e-4:2 1.25e-3:40:2:2`,
  pid 181033 (chain_PR05.pid, chain_PR05.log).  0.17 s/step in stage A, max Co 0.15.  ETA ~20:20.
- Mover OFF for the hold (stage B), as Re 1000 (user's choice).  Because the Re 100 rate step showed a 1e-4 mover-off
  restart transient, a mover-on overlap check of the t = 2 switch (2 -> 2.1, local) follows each run.

## 2026-12-18 20:05: findings write-up (user: results only, clean graphs, uncertain items in an appendix)
- analysis/cross_re/findings_figs.py -> figs_findings/ (F1 static, F2 A_c, F3 dip, F4 B, F5 Re 1000 blind, F6/F7 Bode,
  X1 trends, X2 Re 100 readings); FINDINGS.tex -> FINDINGS.pdf (7 pp).  Numbers checked against cross_re_kernels.npz.

## 2026-12-18 20:20: plunge C^(k) has two regimes (user spotted the difference)
- Low k (<~1): |C^| collapses in plain k (0.903 / 0.894 / 0.889 at k 0.1), above Theodorsen.
- High k: collapses in k u_min: |C^| min at k u_min 0.334 / 0.322 / 0.326 (k 1.75 / 4.54 / 6.99); phase lag->lead at
  k u_min 0.276 / 0.292 / 0.296 (k 1.44 / 4.13 / 6.35); |C^|_min / (A_min/A_inf) 0.88 / 0.84 / 0.82.
  Frequency-domain image of the dip (viscous clock) vs recovery (convective clock).  C^ uses the total lift minus the
  inviscid added mass, so it does not depend on the unresolved m / early-A_c split; only u < 0.005 (k >~ 10) is unresolved.
- findings_figs.py F6b_Chat_scaling; FINDINGS.pdf updated (8 pp).

## 2026-12-18 20:45: Re 100 pitch ramps DONE; switch check + hold dt check
- PR1-x50 (machine B) done 19:38, PR0.5-x50 (cfd-test) done 20:01 local.  PR0.5-x50 pulled to results_cfdtest/, md5 1921
  files match; max Co 0.15 / 0.31 / 0.77 (stage A x2, B); no fatal/nan.  PR1-x50 pull from machine B in progress (slow link).
- Switch check (re100/PR0.5-x50-monchk: cfd-test t = 2 state, mover ON, dt 1.25e-3, local 8 ranks oversubscribed, to t = 4):
  OFF - ON = -1.14e-4 (first step), -4e-5 (2.01), -8e-6 (2.1), then +1.1e-5 (2.5), +8.9e-6 (3), +6.3e-6 (4):
  ~2 % of DeltaC_L = pitch - twin.  Same pattern as Re 1000 check M (there shown to be the dt error of the mover-ON scheme).
- Hold dt check (check T, run_dtcheck.sh): PR0.5-x50-dt2 (mover off) and HR0.5-dt2 from t = 2 at dt 6.25e-4 to 4.
  d(DeltaC_L) base - half: 1.3e-6 (2.05), 5.7e-7 (2.5), 1.1e-6 (3), 2.5e-6 (3.5), 1.2e-6 (4) = 0.1-0.7 % of DeltaC_L;
  pitch and twin each move ~6e-6 by t = 4, same sign, cancelling in DeltaC_L.  The OFF-ON gap (1e-5) is 5-10x the OFF dt
  error -> the gap is the mover-ON scheme's error, as at Re 1000.  Production (mover off) stands; no splice.
  kernels_final_re100.py: SPLICE=1 gives the mover-on sensitivity variant only.

## 2026-12-18 21:40: Re 100 pitch kernel B complete
- PR1-x50 pulled to results_B/, md5 1921 files match; max Co 0.15/0.31/0.77; no fatal/nan; machine B processor dirs deleted
  (machine B /home 97 %, 32 GB free).  Pre-motion |C_L| 4.3e-6; held |pitch - twin| on [39,40] 6.5e-7 (both ramps).
- re100/analysis/kernels_final_re100.py -> kernels_final/{kernels.npz, report.txt}: B(u <= 1) = PS0.01-x50 rate step,
  B(u > 1) jointly from PR1-x50 and PR0.5-x50 (minus HR1 / HR0.5), mover-off record (no splice).
  LOO rms flat in lambda (7.4-7.7e-6 for lam_rel 1e-5..0.1); chosen 0.1 (as Re 1000); lambda x0.1 / x3 moves B by <= 0.008.
  Joint residual rms 6e-6 / 9e-6, max on t > 1.6 1.1e-5.
- B: -0.617 (0.005), -0.420 (0.1), -0.085 (0.5), +0.033 (1), 0.108 (2), 0.229 (5), 0.310 (10), 0.383 (20), 0.402 (39.9).
  B_inf/A_inf 0.095 (Re 500 0.130, Re 1000 0.135; inviscid 0.25); B / 3/4-rule at 39.9: 0.38 (0.52, 0.54).
- Pitch frequency response (cross_re_kernels.py now uses the full Re 100 B): C^ pitch 0.91 -11 deg at k 0.1 (all Re
  0.89-0.91); lags the plunge C^ by 31 / 17 / 14 deg at k 1 and 80 / 34 / 26 at k 2 (Re 100 / 500 / 1000); no collapse in
  k u_min.  |C_L/theta| / Theodorsen 0.72 / 0.74 / 0.66 / 0.65 / 0.58 at k 0.1 / 0.5 / 1 / 2 / 5.
- FINDINGS.pdf updated (pitch table, Fig 4, Fig 8, frequency table, A.5).

## 2026-12-18 21:30: Re 100 blind tests SET UP (user: "set up the Re 100 blind tests") -- predictions FROZEN, runs NOT launched
Same two tests as Re 1000 (and Re 500 P4 / V-k2), same pass rules.
- re100/PR1-x25 = re100/PR1-x50 with constant/dynamicMeshDict = re1000/PR1-x25's (CofG (0.25 0 0)); 0/, system/,
  physicalProperties (nu 1e-2) identical to PR1-x50.  re100/PK2-x50 = re100/PR1-x50 with re1000/PK2-x50's dynamicMeshDict
  (sinPitchK2: theta = 0.5 deg E(s) sin 4s, s = t - 0.1, smootherstep envelope over the first period).
- moveMesh check (scratch, dt 0.05, t 0-2): plate angle = formula to 6 digits at t 0.5/1/1.25/2 for both; PR1-x25
  LE y = +2.1816e-3 = 0.25 sin 0.5 deg, TE y = -6.5449e-3 (quarter-chord pivot fixed).
- re100/analysis/predict_blind_re100.py (= Re 1000 script, Re 100 kernels) -> analysis/blind/ (files read-only):
    5c18d1a7b0d8e99d0830f45e8cb5ca74e220410834c3431152dbce8ef8d25ab1  prediction_PR1-x25.dat
    10194d04e37656ae3caeb61d4e903c3bb0aa386a70f6823f84e66708f7f9d40f  prediction_PK2-x50.dat
    30aeb7660c0c87580e9e2aa148bc21ccc949e12b2b8db4037242b26bd3699175  kernels.npz
  PR1-x25: two-kernel peak 4.831e-2 at t 0.487 (pass band 9.66e-4); 3/4 rule differs by 31 % of peak, no pivot shift by 57 %.
  PK2-x50: two-kernel amplitude 5.550e-2, phase +61.12 deg; 3/4 rule 7.692e-2 / +83.07; Theodorsen 8.571e-2 / +68.59.
- score_PR1x25.py / score_PK2x50.py (Re 1000 scripts, Re 100 sha, forces from results_*/<case>).
- Proposed schedules (as Re 1000, restart writes every 0.1 in the moving phase):
    PR1-x25: pitch_chain.sh 8 PR1-x25 2.5e-4:1.6:0.1,5e-4:2:0.1 1.25e-3:5:1:2   (6800 moving + 2400 static steps)
    PK2-x50: series.sh 8 PK2-x50:5e-4:10:0.5                                    (20 000 moving steps)
  Estimates: machine B PK2 ~30 min, PR1-x25 ~12 min; cfd-test ~2x; local ~2.5x.  Awaiting machine choice.
- 2026-12-18 21:33 LAUNCHED (user: "Yes do."):
  machine B: PK2-x50 decomposed 8 (plain decomposePar); `series.sh 8 PK2-x50:5e-4:10:0.5`, pid 174966 (series_PK2.pid,
  log series_PK2.log); max Co 0.30; ~0.075 s/step -> ~25 min.
  cfd-test: PR1-x25 decomposed 8; `MPIRUN="mpirun --oversubscribe" pitch_chain.sh 8 PR1-x25 2.5e-4:1.6:0.1,5e-4:2:0.1
  1.25e-3:5:1:2`, pid 185522 (chain_PR1x25.pid, log chain_PR1x25.log); max Co 0.15; ~0.13 s/step -> ~25 min. cfd-test disk 2.6 GB free.
  Blind: run health from Time/Courant lines only until scored.

## 2026-12-18 22:30: PR1-x25 blind test SCORED: FAIL (2.83 %)
- cfd-test run 15:33-15:59 UTC (21:33-21:59 local); pulled to results_cfdtest/PR1-x25 (+ logs), md5 2371 files match;
  max Co 0.15/0.31/0.77, no fatal/nan; pre-motion max|C_L| 6.3e-9.  cfd-test copy (incl. processor dirs) NOT deleted.
- score_PR1x25.py (sha 5c18d1a7... OK): CFD peak 4.958e-2 at t 0.490 (pred 4.831e-2 at 0.487).  Two-kernel max|err|
  1.40e-3 = 2.83 % of peak at t 0.598 -> FAIL (ramp 2.83 %, after 0.17 %).  3/4 rule 27.7 % FAIL; no pivot shift 57.0 % FAIL.
  Re 500 P4 1.19 %, Re 1000 0.61 %: same sign (prediction low through the ramp), growing as Re falls.
- POST-HOC (verdict unchanged): the miss is ~0.088 thetadot (fit of e to m thetadot leaves 8.5e-5).  Data-only identity
  (rotation about 0.25 = mid-chord rotation + mid-chord plunge hdot = thetadot/4):
  C_L(PR1-x25) vs C_L(PR1-x50) + 0.25 dC_L(HR1)/dt (all CFD, no kernels) misses by the SAME amount:
  Re 100 +5.6e-4/+1.3e-3/+1.4e-3/+1.0e-3 at t 0.3/0.5/0.6/0.8 (kernel prediction +5.9e-4/+1.3e-3/+1.4e-3/+9.9e-4);
  Re 1000 +9e-5/+2.8e-4/+3.3e-4/+3.1e-4 (kernel +2.1e-4/+3.1e-4/+3.3e-4/+2.2e-4).
  -> the kernels reproduce the data they were built from; the CFD itself departs from pivot superposition by a term
  ~ pivot-plunge velocity, ~4x larger at Re 100 than at Re 1000.  Candidate: the pivot plunge is realised by mesh
  translation (moving-mesh, ALE) in PR1-x25 but by the frame BC in HR runs; B itself is ALE pitch - frame plunge.
  Proposed decisive test (not run): HR1 as a moving-mesh plunge at Re 100 vs frame HR1.

## 2026-12-18 22:45: PK2-x50 blind test SCORED: PASS
- machine B run 21:32-22:06; pulled to results_B/PK2-x50, md5 2112 files match; max Co 0.31, no fatal/nan; machine B
  processor dirs deleted (machine B 32 GB free).  Pre-motion max|C_L| 2.0e-8.
- score_PK2x50.py (sha 10194d04... OK): measured amplitude 5.505e-2, phase +61.28 deg; two-kernel 5.550e-2 / +61.12.
  1. amplitude -0.81 % PASS  2. phase +0.16 deg PASS  3. time domain 1.21 % of peak (t 1.29, ease-in) PASS; periods 3-6 0.86 %.
  3/4 rule: amplitude -28.4 %, phase -21.8 deg, time domain 63 %.  (Re 1000: -0.45 % / +0.34 deg / 1.54 %; Re 500 -1.19 / +1.01 / 3.64 FAIL.)
- Consistent with the PR1-x25 diagnosis: the mid-chord motion (no pivot translation) passes; the quarter-chord one fails.

## 2026-12-19 21:36: HR1-ALE (user: "yes do that") -- moving-mesh twin of the frame plunge HR1
- Purpose: PR1-x25 post-hoc found the CFD violates pivot superposition (x25 = x50 + plunge hdot = thetadot/4) by
  ~0.088 thetadot at Re 100.  Test whether a moving-mesh (ALE) plunge equals the frame-BC plunge HR1.
- re100/HR1-ALE = PR1-x50 (same 0/, system/, freestream (1 0 0), movingWallVelocity plates, correctPhi) with
  sixDoFMotion translation coded: y = -V [Tp F(xr) + max(t - t0 - Tp, 0)], F = x^6 - 3x^5 + 2.5x^4, V = tan 0.5 deg,
  Tp 1, t0 0.1 (plate velocity (0, -V s(t)) = relative inflow (1, V s(t)) as HR1); rotation 0.  moveMesh check
  (dt 0.05 to t 3): uniform y-displacement = formula to 7 digits, spread 2e-15, no x motion.
- machine B unreachable (ssh timeout x3) -> cfd-test (user choice).  `MPIRUN="mpirun --oversubscribe" series.sh 8
  HR1-ALE:2.5e-4:1.6:0.1,5e-4:2:0.1,1.25e-3:5:0.5:2` (HR1's dt schedule, mover on throughout), pid 194529
  (series_HR1ALE.pid), started 15:35 UTC.  max Co 0.15.
- Compare: raw C_L, C_D (fixed axes, magUInf 1) of HR1-ALE vs HR1 (frame inflow (1, V s)): equal if the two plunge
  realisations agree.  If the ALE plunge causes the x25 miss, HR1-ALE - HR1 should be ~ +0.35 x (plunge-velocity
  history filtered like the x25 miss), i.e. a transient during the ramp, not a steady offset (both must reach the same steady state).
- Context (corrects my framing when proposing the run): moving-mesh translation vs plate frame WAS checked at Re 500
  (PITCH_DESIGN.md §2 / §4.5: Oct, 3e-6 after the ramp; 12-08, <= 1.25e-5 to t = 0.3, half-step shift) but with
  correctPhi OFF and only to t = 0.3.  All pitch / x25 runs use correctPhi ON; the x25 miss peaks at t ~ 0.6 and grows
  as Re falls.  HR1-ALE = correctPhi on, Re 100, to t = 5.

## 2026-12-19 22:20: HR1-ALE result -- ALE = frame; the PR1-x25 miss is the drag-tilt term C_D0 * hdot
- HR1-ALE done 16:04 UTC (29 min, cfd-test); max Co 0.15/0.31/0.77, no fatal/nan; postProcessing + logs pulled to
  results_cfdtest/HR1-ALE (processor dirs left on cfd-test).
- Fixed-axis C_L(HR1-ALE) - raw y-force C_L(HR1 frame): +2e-6 (0.12), -6e-6 (0.3), -6.4e-5 (0.6), -7.5e-5 (0.8, max),
  -2e-5 (2-5) = <= 0.2 %; C_D <= 1.1e-6.  The two plunge realisations agree (correctPhi on, Re 100); implied effect on
  PR1-x25 ~4e-5, 30x below its miss.  Hypothesis "ALE vs frame" REJECTED.
- Cause found: for a TRANSLATION the fixed-axis lift = wind-axis lift + D sin(alpha) ~ L_wind + C_D0 hdot.  The plunge
  kernel A was built from wind-axis HR lift (correct for pitch twins: plate rotation = inflow rotation), so the model
  omits +C_D0 (w0 - theta) = C_D0 [hdot + (1/2 - x_p) thetadot] when the motion contains a translation.  Mid-chord pitch
  has none (PK2-x50 passes); the quarter-chord ramp has hdot_mid = thetadot/4.
  C_D0 (pre-motion HR1): 0.358 (Re 100), 0.0968 (Re 1000) -> C_D0/4 = 0.0895 / 0.0242; fitted miss coefficients 0.0860 / 0.0211.
  Frozen PR1-x25 predictions + C_D0 thetadot/4 (post-hoc): Re 100 2.83 % -> 0.17 %; Re 1000 0.61 % -> 0.36 %.
  Data identity x25 = x50 + 0.25 d/dt(HR1) with HR1 RAW y-force instead of wind-axis: Re 100 2.89 % -> 0.62 %.
- Blind verdict stays FAIL (rule fixed in advance; the model statement lacked the term).  The term is quasi-steady and
  known (C_D0 from the static run), not a kernel error.  Re 500 P4 (1.19 %) expected to shrink likewise (not computed).
- Consequence for reporting: the plunge frequency response C_L/w0 and C^ are in WIND axes (lift normal to the relative
  wind); in fixed axes the plunge transfer function gains + C_D0 (real constant; 8.5 % of A_inf at Re 100, 1.9 % at Re 1000).

## 2026-12-19 23:00: cfd-test cleanup (user: "delete all that is in local and also on cfd-test. Also delete the processor files on cfd-test where reconstructions have been done")
- md5 of all 50 057 files under cfd-test ~/cases/ztp_* vs local mapped paths (housekeeping/cfdtest_cleanup_2026-12-19/: match.py, plan.py, plan.txt, lists).
- Deleted on cfd-test: 59 whole cases (every file md5-identical locally, or processor times reconstructed), processor* of 32 cases whose
  processor times exist reconstructed (on cfd-test or locally), and every remaining file with an md5-identical local copy (27 198 in all).
- Kept (unique to cfd-test): HR1-ALE fields, R300 plunge fields, onset marg_a9.5/a12, pitch rs_E1120 / qc_Tp1, plunge_test(+noslip_INVALID),
  rate steps tau0.005 / tau2e-4 F1 F2 / da1 F2, the reconstructed 12000 fields of Re 1000 static 2.5/3/3.5, re700 9000/12000, fold 10000,
  ell_tip, bench_a12, parked*, and files differing from local.  eldredgeRamp* untouched.
- cfd-test /home: 47 GB used (98 %) -> 23 GB (49 %), 25 GB free; 7 029 files left under ztp_*.
- MISTAKE (mine): the whole-case list contained the PARENT folder ztp_fold/re500_desc (its 7 loose files were identical
  locally), so `rm -rf` removed its six subcases too, although five held data found nowhere else.  LOST: the converged
  iteration-10000 fields (U, p, phi, Cp, wallShearStress, reconstructed + decomposed) of the Re 500 descending-branch
  steady cases aoa 9, 9.5, 10.5, 11, 12.  Kept locally: their forces/surfaces to iteration 10000, logs, setup (0 = mapped
  start), aoa10's 10000 fields.  Regenerable only by re-running the descending chain.  The same bug also hit
  ell_re_scaling/steady_re700 and steady_re800, but all their subcases were fully covered locally (checked): no loss there.
  Every other deleted file was md5-identical locally, or a processor file whose time exists reconstructed (with U, p) locally.

## 2026-12-22: Re 500 rate step rs_da0.5_tau0.01 re-run with fine field writes (user request)
- New case `ratestep/rs_da0.5_tau0.01_w0.0025`: copy of `ratestep/rs_da0.5_tau0.01` restarted from its t = 0.1 fields,
  local, v14, 6 ranks, 11:26-14:01. Only change: endTime 0.4, writeInterval 0.0025 (121 field sets). Original untouched.
- C_L, C_D agree with the original continuous run at every step to <= 1e-10 (restart carries U_0/phi_0).
- U reconstructed with the coded-BC swap (reconstructPar v14 segfaults in the coded Function1 destructor); coded block
  restored in root and processor U; processor internal fields verified bitwise unchanged.
- Delivery tarball: `ratestep/rs_da0.5_tau0.01_w0.0025_U_t0.1-0.4.tar.gz` (430 MB, md5 3ce517fe28bf8810d6e83ad677a5b8b4).

## 2026-12-24: mid-chord moment kernels from the existing runs (no new runs)
analysis/moment/ (README.md there). Recipe of the lift kernels applied to C_m about mid-chord (nose-up):
m_M = -0.0001 / -0.0004 / -0.0004 (inviscid 0), n_M = -0.0544 / -0.0517 / -0.0510 (inviscid -pi/64 = -0.0491) at Re 100 / 500 / 1000.
M_h(39.9) = 1.0316 / 1.2218 / 1.2981 = static dCm_mid/dalpha (1.0298 / 1.2214 / 1.2980 at 0.5 deg); x_cp of the steady lift
0.2551 / 0.2525 / 0.2500. M_th(39.9) = -0.091 / -0.079 / -0.060 (inviscid -> 0). Held out (not used in the fit):
PR1-x25 max err 0.99 / 0.64 / 0.46 % of peak; PK2-x50 first harmonic +1.6 / +2.7 / +1.5 % amplitude, +0.7 / +1.0 / +0.7 deg.
