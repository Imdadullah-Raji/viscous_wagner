# Re 1000 kernel campaign: design (started 2026-12-13)

Goal: repeat the Re 500 recovery of the plunge kernel A (K_v) and the pitch kernel B (K_θ) at Re 1000. Run ids follow
NAMING.md. Everything lives in `moving_airfoil/re1000/`.

## 0. Static base (DONE 2026-12-13)

- Mesh `static_airfoil/zero_thickness_plate/meshes/ell_scaled_nnu1132_nmu210_re1000.msh`: Re-scaling rule
  n_ν = 800·sqrt(Re/500), h1 = 0.05/sqrt(Re), 210 layers, R = 30; 237 720 cells; tip cell 7.70e-6 (E800 at Re 500:
  1.54e-5).
- Steady sweep 0–6° (`ell_re_scaling/steady_re1000/`, `lift_coeffs_re1000.csv`); all angles pass the 1e-5 criterion.
  a1 = 5.193 (odd fit 0–3°), C_L(0.5°) = 0.0453072 = the final value of the 0.5° ramps. C_D(0) = 0.0968372.
- Plate-frame base `re1000/frame_base` (make_frame_base.sh from steady_aoa0 at iteration 10000). **make_frame_base.sh
  copies constant/ from the Re 500 plunge_frame, so nu was 2e-3 and was reset by hand to 1e-3.** Any later base built
  that way needs the same fix.

## 1. Plunge smootherstep ramps HR0.05, HR0.1, HR0.2, HR0.5, HR1

Same inputs as Re 500: v = V S((t − t0)/T_p), V = tan 0.5°, t0 = 0.1, to t = 40. Built with
`SRC=re1000/frame_base make_plunge.sh HR<T_p> 0.5 <T_p>`. Role as at Re 500: A by deconvolution with HR0.5 held out
as the blind test; HR1 is also the plunge twin of PR1-x50.

### Time step

Measured at Re 500 (E800): max Co ≈ 3000·dt in every phase (0.75 at 2.5e-4, 1.48 at 5e-4, 2.98 at 1e-3, 7.53 at
2.5e-3). The Re 1000 tip cell is half as large, so Co ≈ 6000·dt. Re 500's hold step 2.5e-3 would give Co ≈ 15, the
regime where 5e-3 at Re 500 (Co ≈ 15) gave the odd–even sawtooth instability. **Every phase dt is halved, so each phase
runs at Re 500's Courant number:**

| phase | Re 500 | Re 1000 | expected max Co |
|---|---|---|---|
| ramp, to t0 + T_p + 0.5 | 5e-4 (HR0.05: 2.5e-4) | **2.5e-4 (HR0.05: 1.25e-4)** | 1.5 (0.75) |
| settle, to t = 2 | 1e-3 | **5e-4** | 3 |
| hold, to t = 40 | 2.5e-3 | **1.25e-3** | 7.5 |

At Re 500 the plunge response was dt-converged at the hold Co of 7.5 (TW1-h: max |ΔC_L| 1.1e-4, 0.26 % of peak).
The pitch runs failed their dt check at that Co, so if PR1-x50 needs a finer hold step, its twin is run at that step
too (HR1-dt2).

Writes: the end of each phase, then every 2 time units in the hold (restart points; machine B has rebooted mid-run).
About 28 MB per write, ~0.6 GB per case.

### Launch lines (decompose first: coded BC, `./decompose_coded.sh <case> <np>`)

| case | ramp end | PHASES | steps |
|---|---|---|---|
| HR0.05 | 0.65 | `1.25e-4:0.65 5e-4:2 1.25e-3:40:2:2` | 5 200 + 2 700 + 30 400 = 38 300 |
| HR0.1 | 0.7 | `2.5e-4:0.7 5e-4:2 1.25e-3:40:2:2` | 2 800 + 2 600 + 30 400 = 35 800 |
| HR0.2 | 0.8 | `2.5e-4:0.8 5e-4:2 1.25e-3:40:2:2` | 3 200 + 2 400 + 30 400 = 36 000 |
| HR0.5 | 1.1 | `2.5e-4:1.1 5e-4:2 1.25e-3:40:2:2` | 4 400 + 1 800 + 30 400 = 36 600 |
| HR1 | 1.6 | `2.5e-4:1.6 5e-4:2 1.25e-3:40:2:2` | 6 400 + 800 + 30 400 = 37 600 |

`PHASES="..." setsid nohup ./run_plunge.sh /opt/openfoam14/etc/bashrc <np> <case> 40 > <case>.run.log 2>&1 < /dev/null &`
plus a pidfile (on cfd-test also `MPIRUN="mpirun --oversubscribe"`).

### Cost (estimate, about 37 000 steps each)

Re 500 plunge ramps ran at 0.86 s/step locally (168k cells); ×1.41 for the cells gives about 1.2 s/step locally,
roughly 12 h per ramp. From the steady sweep, machine B (8 ranks) and cfd-test (8 oversubscribed) were each about 1.7×
faster than local, about 7 h per ramp. The first minutes of each run will replace these estimates.

### Checks

- Pre-launch: the five cases differ from each other only in T_p (diff of 0/U and constant/fvModels); nu = 1e-3.
- After landing: zero baseline before t0; final C_L against the steady 0.0453072 (Re 500 overshot by 3.9e-4 at t = 40,
  a domain effect); max Co per phase.
- Optional dt check (as Re 500's T_p 0.05 check): HR0.05-dt2 to t = 2.

### Launch record and rebalance (2026-12-13)

- 10:57 launched: machine B `HR1` → `HR0.5` (series.sh, 8 ranks); cfd-test `HR0.05` → `HR0.2` (8, oversubscribed); local
  `HR0.1` (6). Measured speeds in the hold: machine B 0.96 s/step, cfd-test 2.0, local 5.0 (same GAMG counts; the local
  machine is just slow on this mesh).
- Health at 21:45: hold max Co 7.5–7.6, pre-t0 |C_L| ≤ 8e-6, no sawtooth. NB the raw forceCoeffs C_L is in the plate
  frame (tilted 0.5°): rotate to wind axes, L = (C_L cos θ − C_D sin θ) cos²θ, before comparing with the steady value
  (raw HR1 C_L at t 29.4 is 0.046026, wind-axes 0.045178 = 99.7 % of steady).
- Rebalance (user approved 21:50): `HR0.2` moved to machine B, queued by `after_series.sh` behind `HR1`/`HR0.5`
  (starts only on SERIES COMPLETE). cfd-test's copy renamed `HR0.2.moved_to_B`, so its series ends after `HR0.05`
  with an expected "FAILED HR0.2". When cfd-test is free (~10:20 on 12-14), `HR0.1` moves there from its latest local
  write: stop local, copy processor dirs + postProcessing, reconstruct (reconstruct_coded.sh; binary U, so the
  foamDictionary swap keeps full precision), redecompose to 8, resume with the same PHASES.

## 2026-12-14 morning: first two ramps done, HR0.1 moved to cfd-test

- **HR0.05** (cfd-test) DONE 12-14 00:35 (cfd-test clock); **HR1** (machine B) DONE 12-13 23:22.
  Full cases copied to `re1000/results_cfdtest/HR0.05` and `re1000/results_B/HR1`, md5 of all 1537 files each
  matches the remote. machine B HR1 processor dirs then deleted (disk rule); cfd-test HR0.05 left in place for now.
- Health: no NaN, no gaps/duplicates, pre-t0 |C_L| <= 8.4e-6, max Co 0.74/2.99/7.60 by phase, detrended
  residual (t > 30) 2.2e-7 rms.  Wind-axes C_L(40) = 0.045308 for both, = 1.0000 of steady (0.0453072);
  slope at t = 40 about 5e-6 per c/U.
- **HR0.1 move**: local run stopped (process group 43632) at t = 15.54; restart from the t = 14 write.
  t = 14 reconstructed locally (coded block swapped out of processor*/14/U, `reconstructPar -time 14`, restored),
  re-decomposed to 8 in `re1000/HR0.1_np8` (same swap), copied to cfd-test `ztp_re1000/HR0.1`, launched
  `series.sh 8 HR0.1:...` with `MPIRUN="mpirun --oversubscribe"` (pid 43200, log series_cfdtest2.log).
  Continuity check against the local history: C_L identical at t = 14, then within 1e-8 (last printed digit).
  Speed 1.83 s/step -> ETA about 17:30 (+06) on 12-14.  Local history past t = 14 (14..15.54) is superseded:
  when joining, cut forceCoeffs/2 at t = 14.  Local `re1000/HR0.1` kept as backup until cfd-test finishes.
- machine B HR0.5 at t = 13.46 at 06:53, 1.66 s/step in the hold (the owner is using the machine; HR1 ran at 0.96)
  -> ETA about 16:40; HR0.2 then starts automatically (after_series.sh).

## 2026-12-14: cross-convolution (LTI) check, first pass

`re1000/analysis/crossconv_re1000.py` (same test as Re 500 `superposition_check.py`, report Sec. 4.2):
y_A * xdot_B vs y_B * xdot_A for all 6 pairs of HR0.05, HR1 (complete), HR0.1 (to t = 18.2), HR0.5 (to t = 19.9).
Output: `re1000/analysis/crossconv_re1000_2026-12-14.txt`.  Worst relative mismatch by window:
t < 2.5: 2.4e-3 | 2.5-10: 5.7e-4 | t >= 10: 2.2e-5.   Re 500 (10 pairs): 2.4e-3 | 7.8e-4 | 2.2e-5.
Halving the analysis grid step changes nothing (not quadrature).  PASS at the Re 500 level.
Amplitude scaling (Re 500 Sec. 4.1, runs at 0.25/1 deg) has NOT been tested at Re 1000.
Rerun when HR0.1, HR0.5, HR0.2 finish (the script picks up results_*/ automatically).

## 2026-12-14: first deconvolution, two ramps (HR0.05 + HR1)

`re1000/analysis/deconv_re1000.py` (Re 500 method unchanged, lambda 1e-9 carried over, not tuned) ->
`re1000/analysis/deconv_2run/` (A.dat, report.txt, fit.npz, deconv_2run.png via fig_deconv_2run.py).
m = 1.588, A_c(39.9) = 5.192 (= static a1 5.192).  A_c for u >= 0.25 changes < 0.1 % over lambda 1e-11..1e-6.
BLIND (unused, partial) HR0.1 to t 18.2: rel rms 5.5e-4, max err/peak 2.0e-3 | 5.5e-5 | 6.7e-6;
HR0.5 to t 19.9: rel rms 2.1e-4, 1.4e-3 | 2.5e-4 | 1.6e-5  (Re 500 5-run blind HR0.5: 1.1e-4, 1.9e-3 | 2.3e-4 | 1.6e-5).
Shape A_c/A_c(39.9) within ~1 % of Re 500 for u >= 0.3; Re 1000 is 5.3 % higher in absolute terms (= a1 ratio).
Bug found and fixed while doing this: arange drift put the last row 4e-13 past t = 40 -> NaN -> 0 in the fit.

## 2026-12-14: rate-step cases built (HS0.005, HS0.01, HS0.02, PS0.01-x50) -- ON HOLD, pitch ramps first (user)

- `make_ratestep.sh` from frame_base (dA 0.5, Tr 0.5, t0 0.1); PS0.01-x50 = frame_base + Re 500 P3's dynamicMeshDict,
  0/U text-edited (farfield freestreamValue uniform (1 0 0), plates movingWallVelocity; internalField identical),
  correctPhi yes, writePrecision 12 / timePrecision 9.  All nu 1e-3.
- Local bench (6 ranks, 320 steps through the rise): HS0.01 4.5 s/step, PS0.01-x50 10.4 s/step, max Co 0.28-0.29.
  p needs ~1300 GAMG its/step in motion (Re 500 R10: ~600).  pcorr hits the 1000-iteration cap every step
  (residual ~3e-6 instead of 1e-8; Re 500 converged in ~530) -> cap test below.

## 2026-12-14: mid-chord pitch smootherstep ramps PR1-x50, PR0.5-x50 (user: T_p 1 and 0.5; hold with mover OFF)

Twins: HR1, HR0.5 (same mesh, same t = 0 state, same dt schedule).  Cases = PS0.01-x50 (0/, system/, constant/)
+ Re 500 P1's dynamicMeshDict with Tp edited.  moveMesh check (dt 0.05, t 0-1.2): angle = formula to 6 digits,
nose up, rigid to 1e-14, for both.
- **Stage A, mover on** (inertial frame, rigid rotation about (0.5, 0)), the twin's schedule to t = 2:
  PR1: `2.5e-4:1.6 5e-4:2`;  PR0.5: `2.5e-4:1.1 5e-4:2`.  The mesh stops moving at t0 + T_p (1.1 / 0.6).
- **Stage B, mover off**, from the t = 2 write: constant/dynamicMeshDict moved aside; the static mesh reads the
  rotated points from processor*/2/polyMesh/points (OpenFOAM finds the latest points instance).  Hold `1.25e-3:40:2:2`
  as the twin.  Saves correctPhi/pcorr (up to 1000 GAMG its every step) in 30,400 hold steps.
- **Check M (fixed before results):** copy at t = 2, continue mover ON to t = 2.5 at dt 1.25e-3; compare with
  stage B over 2-2.5.  PASS: |dC_L| <= 1e-6 on (2, 2.5] (Re 500 P1-h's hold-phase dt effect was 1.1e-4).
  An unrotated mesh would show a jump of order 1e-2, so this also proves the rotated points were read.
- **Check T (dt, later):** PR1-x50-dt2 and HR1-dt2, hold 6.25e-4 from t = 2 to 6 (both mover off / plate frame,
  plunge-like cost); same B-deconvolution rule as Re 500 §9 (|dB| <= 0.01, |da0| <= 0.01 on 1 < u <= 4.9).

## 2026-12-14 14:20: schedule for the pitch ramps and the rate steps (PROPOSED, not yet approved)

pcorr cap test (local, PS0.01-x50 bench state, 40 steps from t = 0.115, cap 1000 vs maxIter 5000): max|dC_L| 1.3e-11,
max|dC_D| 1e-14 -> the cap is irrelevant; keep the default.

**Cost basis** (measured): s/step on machine B = 1.0 (plunge / static mesh), ~2.2 (moving mesh, correctPhi);
cfd-test = 1.7 x machine B, local = 4.7 x machine B (local bench: 4.5 plunge rate step, 10.4 pitch).
Work in machine B-hours: PR1 A 4.4 + B 8.4; PR0.5 A 3.8 + B 8.4; check M 0.25; check T 2 x 1.8;
HS0.02 3.1; HS0.01 6.2; HS0.005 ~10-12; PS0.01-x50 13.6 (mover on throughout) or ~8 (mover off after t = 0.61,
if check M passes).  Total ~62 machine B-h; the three machines together deliver ~1.8 machine B-h per hour.

**Order principle:** check M decides whether ~70,000 hold/tail steps run at static-mesh cost (3x cheaper), so the
first thing to obtain is ONE pitch ramp's t = 2 state; the slow local machine takes jobs with no dependants.
Check T is done on T_p = 0.5 (PR0.5-x50-dt2 / HR0.5-dt2) instead of Re 500's T_p = 1: its t = 2 state comes first.

| machine | job (in order) | from -> to (estimate, +-30-50 %) |
|---|---|---|
| local | HR0.5-dt2: HR0.5 restarted at t = 2 (results_B/HR0.5), hold dt 6.25e-4 to t = 6 | now -> ~23:15 |
| local | check M: PR0.5-x50 copy at t = 2, mover ON to 2.5 (400 steps) | ~23:00 -> ~00:30 12-15 |
| local | PR0.5-x50-dt2: mover off from t = 2, hold 6.25e-4 to t = 6 | ~00:30 -> ~09:30 12-15 |
| local | HS0.02 | ~09:30 12-15 -> ~02:30 12-16 |
| cfd-test | PR0.5-x50 stage A (mover on to t = 2), then stage B (mover off, to 40) | ~16:00 -> ~22:45 -> ~13:15 12-15 |
| cfd-test | HS0.005 | ~13:15 12-15 -> ~06:00 12-16 |
| machine B | PR1-x50 stage A + B | ~02:00 12-15 (after HR0.2) -> ~14:50 12-15 |
| machine B | HS0.01 (twin of PS0.01-x50) | ~14:50 -> ~21:00 12-15 |
| machine B | PS0.01-x50 (mover off after t = 0.61 if check M passed) | ~21:00 12-15 -> ~05:00-10:40 12-16 |

Milestones: check M ~00:30 12-15; both pitch ramps ~15:00 12-15 (B tail); dt check of the tail ~09:30 12-15;
all rate steps ~06:00-10:40 12-16 (B early part needs PS0.01-x50 + HS0.01).
machine B jobs still need the user's explicit go (standing rule).

### 2026-12-14 14:20: schedule STARTED (user: "yes, start the schedule")
- local: `HR0.5-dt2` (HR0.5 t = 2 reconstructed from results_B/HR0.5 in scratch, re-decomposed to 6; coded block
  restored and checked in all processors), `series.sh 6 HR0.5-dt2:6.25e-4:6:2:2`, pid 133674 (series_local2.pid).
  Joins HR0.5 exactly at t = 2; first steps differ by <= 6e-6 (dt effect); max Co 3.73.
- cfd-test: `pitch_chain.sh 8 PR0.5-x50 2.5e-4:1.1,5e-4:2 1.25e-3:40:2:2 <HR0.1 series pid 43200> series_cfdtest2.log`,
  MPIRUN --oversubscribe, chain pid 56394 (chain_PR05.pid, log chain_PR05.log).
- machine B: `pitch_chain.sh 8 PR1-x50 2.5e-4:1.6,5e-4:2 1.25e-3:40:2:2 <HR0.2 series pid 178749> series_B2.log`,
  chain pid 259701 (chain_PR1.pid, log chain_PR1.log).
- pitch_chain.sh: stage A mover on; checks processor*/2/polyMesh/points exist and latest time = 2; moves
  dynamicMeshDict aside AND copies the t = 2 rotated points over processor*/constant/polyMesh/points (originals kept as
  points.unrotated); stage B static.  Both PR cases decomposed to 8 on their machines (scotch).
- Next by hand: check M on local when PR0.5-x50 reaches t = 2 (~22:45), then PR0.5-x50-dt2, then HS0.02.

## 2026-12-14 23:55: status
- HR0.5-dt2 (local) DONE 21:59, max Co 3.77. Twin dt effect: max|dC_L| over 2<t<=6 = 2.5e-5 (Re 500: <=3e-5).
- HR0.1 (cfd-test) DONE 14:39 local. Pulled to results_cfdtest/HR0.1, md5 1072 files match. pre-t0 |C_L|<=5.1e-6, wind C_L(40)=0.0453092 (1.00004 of steady), late noise 2.4e-7. cfd-test copy kept (disk 4.3 GB free, enough).
- PR0.5-x50 stage A (cfd-test) started 14:40 local; slower than estimated: 7.3 s/step (0-1.1), 6.6 s/step (1.1-2). At t=1.18 at 23:51 -> t=2 ~03:00 12-15. Stage B (30 400 static steps, ~1.8 s/step) -> done ~18:00 12-15.
- HR0.2 (machine B) at t=39.0 -> done ~00:30 12-15; PR1-x50 chain then starts (estimate ~4.3 s/step moving mesh -> t=2 ~09:00, done ~17:30 12-15).
- Local idle until check M (~03:00).
- Note: cfd-test clock is UTC (logs read 6 h behind local).

## 2026-12-15 02:10: mover-off check (check M) -- FAILS the pre-set rule
- Run from PR0.5-x50's t = 1.1 restart point (plate at rest since t = 0.6), not t = 2: same question, no wait.
  Local, 8 ranks oversubscribed (cfd-test's decomposition), dt 5e-4. Cases re1000/PR0.5-x50-moffchk (1.1->1.3),
  re1000/PR0.5-x50-monchk (1.1->1.13); script mover_check.sh; reference = cfd-test PR0.5-x50 forceCoeffs/1.1.
- Noise floor (mover ON local vs mover ON cfd-test, 60 steps): bitwise identical (0.0).
- Mover OFF vs ON: dC_L -1.4e-5 at the first step (oscillating 2-3 steps), -1.8e-5 at 1.1025, through 0 at ~1.14,
  then a slow drift +7.3e-6 (1.2), +9.2e-6 (1.25), +1.04e-5 (1.3), still growing slowly. C_L ~0.032 -> ~3e-4 relative.
  dC_D <= 1.6e-7.  Rule |dC_L| <= 1e-6: FAIL.
- Likely cause (not yet tested): with the mover on, the moving-mesh solver rebuilds phi from Uf and runs correctPhi
  every step even with the mesh at rest -> a different time discretisation of the flux than the static solver
  (the plunge twin runs the static one). If so the difference should scale with dt. Re 500's P1 dt-check failure
  (pitch dt-sensitivity 1.1e-4 vs twin 3e-5) would fit the same cause.
- Proposed diagnosis: repeat both from t = 1.1 at dt 2.5e-4 to 1.3; if the ON-OFF gap halves, both converge to the
  same answer and the gap is a time-step error of the mover-ON scheme. Awaiting user decision.

## 2026-12-15 07:00: mover-off check, half-step diagnosis
- Same start (PR0.5-x50 t = 1.1), dt 2.5e-4 to 1.3, mover OFF (PR0.5-x50-moffchk-dt2) and ON (PR0.5-x50-monchk-dt2);
  script mover_check_dt2.sh. Local, 8 ranks oversubscribed, 04:10-06:59.
- Gap OFF-ON, dt 5e-4 -> 2.5e-4: t 1.105 -1.63e-5 -> -5.1e-6; 1.15 +3.1e-6 -> +1.4e-6; 1.2 +7.3e-6 -> +2.2e-6;
  1.3 +1.04e-5 -> +2.8e-6 (ratio 0.27-0.44, ~ dt^1.9). The gap goes to zero with dt: both schemes converge to
  the same answer; the gap is time-discretisation error, not a modelling difference.
- dt sensitivity of each at t = 1.3: ON 1.97e-5, OFF 1.21e-5 -> mover OFF is the more accurate of the two.
- The pre-set rule (|dC_L| <= 1e-6 at the production dt) still FAILS; it assumed the two solvers identical at rest,
  which they are not (the moving-mesh solver rebuilds phi from Uf + correctPhi every step).
- Recommendation: keep mover OFF; the hold-phase error is then governed by the dt check (check T, PR0.5-x50-dt2).
  Awaiting user decision.

## 2026-12-15 11:50: user decision + launches
- User: keep mover OFF for the pitch hold phases (the production stage-B runs stand).
- PR0.5-x50-dt2 (check T, pitch half) started 11:38 local, pid 9443 (re1000/run_PR05dt2.pid, log run_PR05dt2.log):
  cfd-test PR0.5-x50's t = 2 state (processor*/2 + rotated constant points, verified identical to 2/polyMesh/points),
  8 ranks oversubscribed, mover off, PHASES=6.25e-4:6:2:2. max Co 3.74. ~3.75 s/step at start (6400 steps).
- HR0.2 (machine B) DONE 12-14 23:56; pulled to results_B/HR0.2, md5 1555 files match; machine B processor dirs deleted.
  max Co 1.48/2.99/7.60; pre-t0 |C_L| <= 6.2e-6; wind C_L(40) = 0.045309 (1.00004 of steady); late noise 2.3e-7;
  peak 0.1403. All five plunge ramps now complete.
- PR1-x50 (machine B): stage A 12-14 23:57 -> 12-15 08:23 (8.5 h); stage B at 1.75 s/step -> done ~23:10 12-15.
- PR0.5-x50 (cfd-test): stage B at 2.6 s/step -> done ~01:00 12-16.
- Local machine rebooted ~10:00 12-15 while idle; nothing lost.

## 2026-12-15 17:20: check T (dt of the pitch hold, mover off) -- PASS; HS0.02 started
- PR0.5-x50-dt2 (local) DONE 17:11, max Co 3.78 (11:38-17:11).
- analysis/pitch_dtcheck_re1000.py (-> pitch_dtcheck_re1000.out, .npz): base pair PR0.5-x50 (cfd-test, partial forces
  to t = 33) - HR0.5; half pair PR0.5-x50-dt2 - HR0.5-dt2 (identical to base for t <= 2). B deconvolved on u in
  [0, 5.9] (linear hats every 0.05, 2nd-difference penalty, same operator/lambda for both), samples t in [0.12, 6].
  Result: DeltaC_L(half) - DeltaC_L(base) max 1.7e-5 on (2, 6] (Re 500 P1-h: 1.96e-4).
  max|dB| on [1, 4.9] = 0.0013 / 0.0009 / 0.0006 / 0.0006 for lambda_rel 1e-3 / 3e-3 / 1e-2 / 3e-2; max|da0| <= 0.0006.
  Rule |dB| <= 0.01, |da0| <= 0.01: PASS at every lambda (Re 500 failed with 0.024).
  B (lambda 1e-2, provisional: u < 1 from a T_p = 0.5 ramp alone, no rate step yet): 0.41 (u 1), 0.47 (2), 0.53 (3),
  0.56 (4), 0.58 (4.9); a0 = B/(b A_c) ~ 0.22-0.25.
- Mover-off switch transient at t = 2 (seen in both pitch runs, not in the twin): first step after the switch
  C_L dips ~9e-5 (base) / 1.2e-4 (half), back on trend within 2-3 steps, then a ~1e-5 offset (the check-M gap).
  Merge fix in the script: the boundary sample comes from the earlier restart directory (first sample of a restart
  directory dropped, as Re 500).
- HS0.02 (local, 6 ranks) started 17:16, pid 28191 (run_HS002.pid, log HS0.02.run.log): Re 500 R20 recipe,
  DT1 = 1e-4 single phase to 1.12, writes every 0.05. max Co 0.56 (Re 500 R20: 0.30). ~3.8 s/step -> ~05:00 12-16.

## 2026-12-15 20:00: final plunge kernel A (five ramps) + 10-pair cross-convolution
- crossconv_re1000.py on the five finished ramps -> analysis/crossconv_re1000_2026-12-15_final.txt. Worst rel mismatch
  over all 10 pairs: 2.4e-3 (t < 2.5), 5.7e-4 (2.5-10), 2.2e-5 (>= 10); Re 500: 2.4e-3 / 7.8e-4 / 2.2e-5. DT/2 identical.
- analysis/deconv5_re1000.py -> deconv_5run/ (A.dat, report.txt, fit.npz, deconv_5run.png via fig_deconv_5run.py).
  Same operator as Re 500 deconvolve.py. lambda by leave-one-run-out over HR0.05/0.1/0.2/1 (HR0.5 never used),
  grid 1e-14..1e-2 in half decades, parsimony rule (largest lambda within 10 % of the LOO minimum).
  LOO curve flat (3.7-4.3e-4) from 1e-14 to 3e-9, rising steeply above 1e-8; minimum at 1e-9, chosen 3.2e-9
  (Re 500 chose 1e-9). The LOO error is dominated by HR0.05 (~8e-4, its non-LTI floor).
  Blind HR0.5 from the four: rel rms 1.71e-4; windows 1.5e-3 / 2.8e-4 / 2.1e-5 (Re 500: 1.1e-4; 1.9e-3/2.3e-4/1.6e-5).
  (2-ramp kernel on HR0.5: 1.4e-4.)  The blind error is a shared systematic dip of -1.4e-3 x peak during the ramp.
  Final (all five): m = 1.591 (lambda-dependent 1.576-1.633; pi/2 = 1.571), I(0.02) = 1.657 (stable),
  A_c(39.9) = 5.1920 vs static a1 5.1917. A_c(0.25/0.5/1/2/5/10/20) = 2.790/3.222/3.681/4.203/4.728/4.987/5.128,
  unchanged to <0.1 % for lambda x 1e-2..1e2; equal to the 2-ramp first look to <=0.2 % for u >= 0.1.

## 2026-12-16 00:20: both pitch ramps DONE; HS0.005 started on cfd-test
- PR1-x50 (machine B) stage B DONE 12-15 17:38 (max Co 7.59). Pull to results_B/PR1-x50 in progress (slow link).
- PR0.5-x50 (cfd-test) stage B DONE 12-15 18:22 local (max Co 1.49/2.99 stage A, 7.59 stage B). Pulled to
  results_cfdtest/PR0.5-x50 (+ stageA/B logs, chain log), md5 1921 files match. pre-t0 |C_L| <= 5.7e-6;
  C_L(40) = 0.0453091 (1.00004 of steady); |pitch - twin| <= 3.4e-6 on [30,40], 7.2e-7 on [39,40]; late noise 2e-7.
- Both machines sat idle from the afternoon (the rate steps were not auto-queued behind the pitch chains).
- HS0.005 (cfd-test, 8 ranks oversubscribed) started 00:12 local 12-16, pid 106930 (run_HS0005.pid on cfd-test):
  Re 500 R5 recipe DT1 = 2.5e-5 single phase to 1.105, writes every 0.05; max Co 0.14. 44 200 steps.
- HS0.02 (local) at t = 0.617 at 00:00, 3.9 s/step -> ~05:30 12-16.
- machine B idle: HS0.01 then PS0.01-x50 await the user's explicit go (standing rule).

## 2026-12-16 00:50: machine B HS0.01 + PS0.01-x50 started (user: "yes, start that run on machine B")
- Deployed HS0.01, PS0.01-x50; decomposed 8 on machine B (HS0.01 via decompose_coded.sh; PS0.01-x50 plain decomposePar,
  no coded BC). Scripts md5-identical to local.
- HS0.01: `series.sh 8 HS0.01:5e-5:1.11:0.05` (Re 500 R10 recipe, dt tau/200, writes 0.05), pid 11906
  (series_B3.pid, log series_B3.log). max Co 0.28.
- PS0.01-x50 queued: `pitch_chain.sh 8 PS0.01-x50 5e-5:0.65:0.05 5e-5:1.11:0.05:0.65 11906 series_B3.log`,
  pid 12583 (chain_PS001.pid, log chain_PS001.log). Stage A mover on to t = 0.65 (motion ends 0.61), stage B mover
  off at the same dt 5e-5 (no dt change at the switch) to 1.11. Starts only if HS0.01 reports SERIES COMPLETE.
  Note: the switch at t = 0.65 lies in the window that informs B for u in ~[0.04, 0.55] via the stop pulse; the
  one-step switch transient (check M: ~1e-5 at dt 5e-4, shrinking ~dt^2) is expected to be ~1e-7 at dt 5e-5.
- PR1-x50 pulled to results_B/PR1-x50 (+ stageA/B logs, chain log), md5 1921 files match; machine B processor dirs
  deleted. max Co 1.49/2.98 (stage A), 7.59 (stage B); pre-t0 |C_L| <= 6.0e-6; C_L(40) = 0.0453082 (1.00002 of
  steady); |pitch - twin| <= 3.5e-6 on [30,40], 7.5e-7 on [39,40]; late noise 1.8e-7. Switch transient at t = 2:
  one-step dip -7.6e-5, back on trend in ~3 steps (as PR0.5-x50).

## 2026-12-16 09:30: blind tests (user: "Go for blind tests") -- cases built, NOT launched (machines to be chosen)
Re 500 §10 (V-k2) and §11 (P4) repeated at Re 1000.
- `re1000/PR1-x25` = PR1-x50 with `CofG (0.25 0 0)` only (diff checked). Schedule: stage A mover on `2.5e-4:1.6 5e-4:2`
  (PR1's), stage B mover off `1.25e-3:5:1:2` to t = 5 (Re 500 P4 ran to 5). 7200 moving + 2400 static steps.
- `re1000/PK2-x50` = PR1-x50 with the rotation block of Re 500 `pitch/pitch_mid_sin_k2` (theta = 0.5 deg E(s) sin 4s,
  s = t - 0.1, smootherstep envelope over the first period); mover on throughout. dt 5e-4 (Re 500 used 1e-3 at
  Co 3.0; Re 1000 cells half the size -> same Co), to t = 10, fields every 1: 20 000 moving-mesh steps.
- moveMesh check (scratch, dt 0.05, t 0-2): mesh angle = formula to 6 digits for both, nose up, rigid to 6e-14;
  PR1-x25 LE y = +2.182e-3 = 0.25 sin(0.5 deg), TE y = -6.545e-3 = -0.75 sin(0.5 deg) (pivot fixed).
- Blind protocol: prediction scripts written and their outputs sha256-hashed AFTER the kernels are final (needs
  PS0.01-x50 + HS0.01 for early B, HS0.005/HS0.01/HS0.02 for the early A splice) and BEFORE any force of PR1-x25 / PK2-x50
  is read. Run health is checked from Time/Courant lines only until then.
- Pass rules (fixed now, = Re 500): PR1-x25: two-kernel max|C_L,CFD - C_L,pred| over t in [0.1, 5] <= 2 % of peak
  |C_L,CFD|.  PK2-x50: first-harmonic amplitude within 2 %, phase within 2 deg (fit over the last 4 periods), and
  time-domain max|err| for t >= 0.1 <= 2 % of peak.  Also scored: 3/4-chord rule with the same A_c, Theodorsen (k2).
- Proposed machines: PR1-x25 local now (6 ranks; ~20-22 h -> ~07:00 12-17); PK2-x50 machine B after PS0.01-x50
  (~23:30; ~20 h -> ~20:00 12-17). cfd-test free after HS0.005 (~01:00 12-17).
- 2026-12-16 12:00 LAUNCHED (user: "launch the local and queue machine B"):
  local `pitch_chain.sh 6 PR1-x25 2.5e-4:1.6,5e-4:2 1.25e-3:5:1:2`, pid 66331 (re1000/chain_PR1x25.pid, log chain_PR1x25.log),
  decomposed 6 (plain decomposePar).  machine B: PK2-x50 deployed, decomposed 8; waiter `after_PS.sh` pid 45316
  (series_B4.pid, log series_B4.log) waits for the PS0.01-x50 chain (pid 12583), requires SERIES COMPLETE in
  chain_PS001.log, then `series.sh 8 PK2-x50:5e-4:10:1`.

## 2026-12-16 22:40: added mass m, free vs fixed, Re 500 and Re 1000 (user request)
re1000/analysis/m_fixed_compare.py -> m_fixed_compare.out/.png. Same test as Re 500 report §10, each Re with its own
machinery and chosen lambda (1e-9 / 3.2e-9).
- Free m: 1.585 (Re 500), 1.591 (Re 1000); pi/2 = 1.5708 (+0.9 %, +1.3 %). Total-misfit optimum 1.575 / 1.585.
- Preferred m per run (T_p 0.05/0.1/0.2/0.5/1): Re 500 1.575/1.545/1.570/1.600/1.625 (brackets pi/2);
  Re 1000 1.585/1.580/1.585/1.620/1.625 (all 0.6-3.4 % above pi/2). Both: slower ramps prefer larger m.
- m held at pi/2: Re 500 fits as well as free (total data misfit x0.87, blind 1.5 vs 1.1e-4); Re 1000 a little
  worse (x1.9; blind 2.6 vs 1.7e-4; HR0.05 8.9 vs 6.0e-4). Both still well inside "m = pi/2 to a few percent".
- Fixing m moves only the split inside u < ~0.05: I(0.02) unchanged to 3e-4, A_c(u >= 0.1) unchanged to 0.1 %.
- I(0.02) - inviscid 1.6339: +0.055 (Re 500) -> +0.024 (Re 1000). Mesh also differs (finer edges at Re 1000), so
  viscous vs numerical not separated; the early-time mesh check would.

## 2026-12-17 00:05: local reboot; PR1-x25 lost, restarted on cfd-test
- Local machine rebooted ~00:04 (failure). PR1-x25 stage A had reached t = 0.719 (2876 / 7200 moving steps, last
  log 23:57); NO checkpoint (stage A wrote only at t = 1.6) -> ~12 h lost. Kept unread (blind) as
  re1000/PR1-x25.crashed_local_t0.719. Lesson: long phases must write restart points (here every 0.1).
- machine B (PS0.01-x50 stage B since 22:42) and cfd-test unaffected.
- HS0.005 (cfd-test) DONE 12-16 22:10 local, max Co 0.148. Pulled to results_cfdtest/HS0.005 (+ run logs), md5 1613
  files match. HR0.05 (1555) and HR0.1 (1072) re-verified against cfd-test; then HR0.05, HR0.1, HS0.005 deleted on
  cfd-test (user approved) -> 4.7 GB free.
- PR1-x25 restarted from t = 0 on cfd-test (user: "yes, restart PR1-x25 on cfd-test"): clean case (0/ identical to
  PR1-x50, system/ = PR1-x50's, CofG 0.25), decomposed 8; `MPIRUN="mpirun --oversubscribe" pitch_chain.sh 8 PR1-x25
  2.5e-4:1.6:0.1,5e-4:2:0.1 1.25e-3:5:1:2`, pid 141885 (chain_PR1x25.pid on cfd-test), started 00:14 local.
  Writes every 0.1 in stage A, every 1 in stage B. ~7 s/step -> stage A ~14 h, total ~16 h -> ~16:00 12-17.

## 2026-12-17 22:54: final kernels and FROZEN blind predictions (before any PR1-x25 / PK2-x50 force was read)
- Pulled + md5-verified: PR1-x25 (cfd-test, 2371 files), PS0.01-x50 (2174), HS0.01 (1612); machine B processor dirs of PS0.01-x50, HS0.01 deleted.
- re1000/analysis/kernels_final_re1000.py -> kernels_final/ : A_c = 5-ramp fit + HS0.01 reading on [0.005, 0.1];
  B(u<=1) from PS0.01-x50 - HS0.01 (step-down recursion), B(u>1) joint PR1/PR0.5 deconvolution, lam_rel 0.1 by leave-one-ramp-out.
  m 1.5911; B(0.005/0.1/0.5/1/5/39.9) = -0.247/+0.044/0.375/0.420/0.588/0.702; a0 late 0.27; k* (0.1-40) 0.132.
  Rate-step B -> ramps zero-fit (t <= 1.1): 1.1e-4 (PR1, 2 % of gap), 3.7e-4 (PR0.5, 3 %); Re 500 P3->P1 was 2.7e-4 (5 %).
- re1000/analysis/predict_blind_re1000.py -> analysis/blind/ (read-only):
    05d4a6861827a594c9c9ce562c72d3157cc08734245a6b739742d721863d36ef  prediction_PR1-x25.dat
    fc006350bdea15e17868ca0a3ca39f8dad134ce5cec9f3b916a2a9197aa1e5ab  prediction_PK2-x50.dat
    29b2d9b3775e7dc14f32e01dc64185b7705078e4953be29a9d77aac10624c2f7  kernels.npz
  PR1-x25 predicted peak 5.287e-2 at t 0.546 (pass band 1.06e-3). PK2-x50 two-kernel amp 6.539e-2, phase +61.11 deg
  (3/4 rule 7.537e-2 / +68.82; Theodorsen 8.571e-2 / +68.59).
- 2026-12-17 22:54 PR1-x25 SCORED (score_PR1x25.py, sha OK): CFD peak 5.319e-2 at t 0.546 (pred 5.287e-2 at 0.546).
  two-kernel max|err| 3.26e-4 = 0.61 % of peak -> PASS (Re 500 P4: 1.19 %). 3/4 rule 12.7 % FAIL; no pivot shift 46.8 % FAIL.
  Prediction ~0.6 % low through the ramp (same sign as Re 500), tail clean (<= 0.3 %).

## 2026-12-18 06:55: PK2-x50 blind test SCORED: PASS
- Run on machine B 12-17 00:57 -> 12-18 05:50 (dt 5e-4 to t = 10, 8 ranks). Pulled to results_B/PK2-x50, md5 match 1142 files;
  processor dirs deleted on machine B.  Pre-motion max|C_L| 1.9e-9.
- analysis/score_PK2x50.py (sha fc006350... checked first) -> blind/score_PK2x50.out.  Harmonic fit s in [pi, 3 pi]:
  measured amplitude 6.510e-2, phase +61.46 deg (2nd harmonic 8e-6); two-kernel 6.539e-2 / +61.11 deg.
  1. amplitude -0.45 % PASS   2. phase +0.34 deg PASS   3. time-domain max|err| 1.54 % of peak (t = 1.33, in the ease-in period) PASS
  (later periods 0.73-0.76 %).  3/4 rule: amplitude -13.6 %, phase -7.4 deg, time domain 21.7 % FAIL.  Theodorsen amplitude 8.571e-2 (+32 % over CFD).
- Re 500 V-k2 for comparison: amplitude -1.19 %, phase +1.01 deg, time domain 3.64 % (FAIL).  Both Re 1000 blind tests PASS.
