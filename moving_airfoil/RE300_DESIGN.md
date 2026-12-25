# Re 300 kernel campaign (kernels + 1 check; plan: ~/.claude/plans/cheerful-booping-glade.md, RE200_DESIGN.md)

## 2026-12-24 16:40 static base
- steady_re300/steady_aoa0 (mesh ell_scaled_nnu620_nmu210_re300, 130 200 cells, Mesh OK; Oct 2026 run, OpenFOAM dev,
  10000 it) extended 10000 -> 12000 with OpenFOAM 14 (extend_case.sh + run_batch.sh ONLY="0", 6 ranks, ~10 min).
  C_D 0.1896257146402 -> 0.1896257133253; |dC_D| over last 1000 it 2.7e-10; C_L -8.8e-11.  Converged.
- The other 12 angles (6000 it, Oct) still need 6000 -> 12000 (local, after the Re 200 statics).

## 2026-12-24 16:45 cases built (not launched)
- re300/: scripts copied from re200 (md5 identical); `./build_cases.sh 300 <steady_aoa0>` -> frame_base (nu 3.333333333e-03),
  HR0.05/0.1/0.2/0.5/1, HS0.005/0.01/0.02, PS0.01-x50, PR1-x50, PR0.5-x50.
- diff vs re200: only mesh, fields, nu (and decomposeParDict np / HS controlDict rewritten by run_plunge.sh in re200);
  0/U and 0/p boundary structure identical.
- moveMesh check (scratch copy, ascii) to t = 0.6: PR1-x50 -0.2500000 deg, PS0.01-x50 -0.4950000 deg (ccw = nose up),
  rigid to 1.2e-10, angle spread 7e-9 deg (12-digit ascii points near the pivot).
- Decomposed: HR* 8 ranks (decompose_coded.sh; coded farfield block restored in every processor, identical to re200),
  HS* 6 ranks (decompose_coded.sh), PS/PR 8 ranks (decomposePar).

## 2026-12-24 16:48 launched (user: same split as Re 200, launch now)
- md5 of transferred files match: machine B 723, cfd-test 436.
- machine B $REMOTE_B_DIR/ztp_re300 (chain_B.pid = 72300 = chain.sh, 8 ranks): HR1 -> HR0.5 -> HR0.2 -> PS0.01-x50 (dense)
  -> PR1-x50, PHASES = Re 200.  (A stray ~/chain_B.pid written by the launch wrapper in machine B's home was removed.)
- cfd-test /home/raji/cases/ztp_re300 (chain_cfdtest.pid = 25032, 8 oversubscribed): HR0.05 -> HR0.1 -> PR0.5-x50.
- local re300/local_master.sh (local_master.pid = 48185): Re 200 hold dt check (re200/run_dtcheck.sh: PR0.5-x50-dt2,
  HR0.5-dt2, t 2 -> 4 at dt 6.25e-4) -> re300/local_chain.sh: HS0.01 (dense 0.0025 on [0.1, 0.6]) -> HS0.005 -> HS0.02
  -> static extension of the 12 other angles 6000 -> 12000.

## 2026-12-25 07:20: Re 300 runs complete; checks launched on the machines holding the states
- All 11 transient runs + the 12-angle static extension (6000 -> 12000, done 03:17) finished overnight (machine B chain
  01:31, cfd-test 02:04 local time, local HS0.02 + statics 03:17); no NaN/fatal.
- Checks (user 2026-12-25: "do the Re300 time-step check and moving mesh splice run across the machines"):
  - machine B ztp_re300: HR0.5-dt2 (copy of HR0.5: 0, constant, system, processor*/{0,constant,2}; t 2 -> 4 at dt 6.25e-4)
    then PS0.01-x50-monchk (PS0.01-x50 t = 0.65 state, dynamicMeshDict.stageA -> dynamicMeshDict, points.unrotated ->
    points; md5 of both = the original local build) t 0.65 -> 0.70 mover on.  Runner: after_re300b.sh (pid in
    after_re300b.pid; it replaced after_re300.sh at 07:17, whose HR0.5-dt2 run continued untouched), then the Re 400 chain.
  - cfd-test ztp_re300: PR0.5-x50-dt2 (copy of PR0.5-x50 after stage B: dynamicMeshDict.stageA only, constant points =
    rotated t = 2 points (cmp)), t 2 -> 4 at dt 6.25e-4, mover off.  Runner after_re300.sh (pid 43653), then the Re 400 chain.

## 2026-12-25 18:05: machine B Re 300 data pulled, processor dirs deleted on machine B
- `re300/pull_B.sh`: rsync of the whole ztp_re300 folder (dynamicCode excluded) to `re300/results_B/` (8.3 GB),
  16:36-17:54; md5 of all 27 825 files match (pull_B.md5.{local,remote}).
- On machine B: the 56 processor dirs (7 cases x 8) deleted by user instruction; ztp_re300 now 492 MB; machine B 20 GB free.
- Local power outage 15:40-15:56 (Re 400 HS0.005 resumed from t = 0.55; see RE400_DESIGN.md).

## 2026-12-26 01:25: cfd-test Re 300 pulled; Re 300 deconvolution, dt check, moment kernels
- cfd-test ztp_re300 -> re300/results_cfdtest (moving_airfoil/pull_remote.sh): md5 of 5432 files match. Processor dirs
  still on cfd-test (deletion needs the user's go).
- re300/analysis: copies of re200/analysis (sed re200 -> re300) with Re 300 constants: STEADY = C_L(0.5) 0.0411505910,
  early_A static C_L(2) 0.1640072459 (steady_re300, 12000 it); monchk path results_B/; zero-crossing exponent line
  fixed to use the actual Re ratios (also in re400).  run_all.sh runs the chain.
- Cross-convolution: worst pair HR0.1-HR1 1.3e-3 of peak (u < 0.5); <= 3.6e-4 for t >= 2.5; same at DT/2.
- 5-ramp deconvolution: LOO min 3.73e-4 at lambda 3.2e-14, chosen 3.2e-12; blind HR0.5 rel rms 1.02e-4;
  m = 1.5774; A_c(39.9) = 4.7191 vs static C_L(0.5)/V 4.7154 (+0.08 %).
- Rate steps: A_c min 1.945 at u = 0.0964 (trend 3.22 Re^-0.614 -> 0.097).
- Pitch: splice off - on 9.3e-5 (2nd difference at the joins 6.0e-6 / 5.9e-8); B(0.005) = -0.4171, zero crossing
  u = 0.2306, B(39.9) = 0.5323; ramp deconvolution lam_rel 0.1, joint residual max 2.38e-4 (PR0.5) / 9.4e-5 (PR1).
- Hold dt check (analysis/dtcheck.py -> dtcheck_re300.out): DeltaC_L base vs dt/2 -0.18 % (2.05), -0.47 (2.1), -0.33
  (2.25), -0.54 (2.5), -0.12 (3), -0.21 (3.5), -0.43 % (4); max Co 1.125.  Passes (~1 %).
- Moment kernels (analysis/moment, RUNS[300]/[400] added to momdata.py; moment_kernels.py splice for Re 300/400 reads
  re<RE>/results_B/PS0.01-x50-monchk; backups *.bak_20261226): m_M -0.0002, n_M -0.0524, M_h(39.9) 1.1606,
  x_cp(39.9) 0.2541, M_th(39.9) -0.0733.
