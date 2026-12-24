# Re 200 campaign (started 2026-12-24) -- first of Re 200 / 300 / 400 (plan: ~/.claude/plans/cheerful-booping-glade.md)

Run set per Re (user): static sweep, HR0.05/0.1/0.2/0.5/1, HS0.005/0.01/0.02, PS0.01-x50, PR1-x50, PR0.5-x50, one
halved-dt hold check (HR0.5-dt2 + PR0.5-dt2).  No blind tests.  Dense fields (all, every 0.0025 on t = 0.1-0.6) in
HS0.01 and PS0.01-x50 only.

## 2026-12-24 11:15: static base
- steady_re200 (Oct 2026, OF 14, mesh ell_scaled_nnu506_nmu210_re200, 106 260 cells, same schemes/solution as Re 100)
  had stopped at 6000 it (0 deg: 10000).  0 deg extended to 12000 (6 ranks, 0.043 s/it): C_D 0.2391038454 -> ...443,
  C_L ~ 6e-11.  Other 12 angles: extension 6000 -> 12000 queued after the local rate steps (local_chain.sh).

## 2026-12-24 11:40: cases built and launched
- re200/build_cases.sh 200 <steady_aoa0> (reusable for 300/400): frame_base (nu 5e-3), HR x5 (make_plunge.sh), HS x3
  (make_ratestep.sh), PS0.01-x50 / PR1-x50 / PR0.5-x50 = frame_base + Re 100 edits (inertial farfield, movingWallVelocity,
  no fvModels, Re 100 controlDict/fvSolution/dynamicMeshDict).  diff vs Re 100 counterparts: only mesh, fields, nu,
  decomposeParDict np, HS controlDict (rewritten by run_plunge.sh).  moveMesh check to t = 0.6: PR1-x50 0.2500000 deg,
  PS0.01-x50 0.4950000 deg nose up, spread < 1e-11, rigid < 1e-13.
- Scripts = Re 100 (md5) + chain.sh (runs plunge/pitch items in sequence).  Decomposed locally (decompose_coded.sh for
  coded BCs); md5 of all transferred files match (machine B 718, cfd-test 431).
- machine B $REMOTE_B_DIR/ztp_re200 (chain_B.pid/log, 8 ranks): HR1 -> HR0.5 -> HR0.2 -> PS0.01-x50 (dense) -> PR1-x50.
- cfd-test /home/raji/cases/ztp_re200 (chain_cfdtest.pid/log, 8 oversubscribed): HR0.05 -> HR0.1 -> PR0.5-x50.
- local re200 (chain_local.pid/log, 6 ranks): HS0.01 (dense) -> HS0.005 -> HS0.02 -> static extension.
- PHASES = Re 100.  Dense: HS0.01 `5e-5:0.1:0.05 5e-5:0.6:0.0025:0.1 5e-5:1.11:0.05:0.6`; PS0.01-x50 stage A
  `5e-5:0.1:0.05 5e-5:0.6:0.0025:0.1 5e-5:0.65:0.05:0.6`, stage B `5e-5:1.11:0.05:0.65` (mover off).

## 2026-12-24 16:55 transients and statics done; hold dt check started
- All 11 transient runs reached End, no NaN/fatal (machine B chain complete 16:11, cfd-test 16:33, local HS 15:28).
  PS0.01-x50 max Co <= 0.061 in every phase; dense: 201 time dirs on [0.1, 0.6] (HS0.01 ~2 GB, PS0.01-x50 5.3 GB with
  mesh points/meshPhi per write).
- Static extension of 12 angles 6000 -> 12000 done 16:51 (run_batch, 6 ranks, ~6.6 min per angle).
- Pull of machine B ztp_re200 -> re200/results_B running (pull_B.pid); processor dirs on machine B deleted only after md5.
- Hold dt check: HR0.5-dt2 (from machine B t = 2) and PR0.5-x50-dt2 (from cfd-test t = 2, mover off, rotated points) copied
  with 0, 2, constant only; run_dtcheck.sh path edited re100 -> re200; started 16:54 via re300/local_master.sh.

## 2026-12-24 20:50 Re 200 deconvolution (re200/analysis, copies of re100/analysis with Re 200 constants/rows)
- machine B pull results_B: md5 27217 files match; machine B ztp_re200 processor dirs deleted (378 MB left, 28 GB free).
  cfd-test Re 200 pulled without processor dirs (results_cfdtest); its processor dirs still on cfd-test.
- Hold dt check: Delta C_L (pitch - twin) base vs dt/2: +0.03 % (2.05), 0.21 (2.1), 0.81 (2.5), 0.00 (3), 1.00 (3.5),
  0.43 % (4); pitch and twin each move <= 1.3e-5, same sign.  Max Co 0.754.  Re 100: 0.1-0.7 %.  Passes (~1 %).
- Cross-convolution (crossconv_re200_2026-12-24.txt): worst pair 9.5e-4 of peak (u < 0.5), <= 3e-4 for t >= 2.5,
  same at DT/2 (quadrature floor not reached).
- 5-ramp deconvolution: LOO min 3.6e-4 at lambda 1e-14 (grid edge, as Re 100), chosen 1e-12 (Re 100 3.2e-13);
  blind HR0.5 rel rms 7.95e-5 (Re 100 5.7e-5, Re 1000 1.7e-4); m = 1.5757; A_c(39.9) = 4.5350 vs static C_L(0.5)/V
  4.5293 (+0.13 %).  A_c/A_c(39.9) at u = 0.1: 0.448 (Re 100 0.549, Re 500 0.389, Re 1000 0.387).
- Rate steps: A_c min 1.999 at u = 0.1256 (trend 3.22 Re^-0.614 predicted 0.124).  HS0.005/HS0.01/HS0.02 agree to
  <= 1.5 % for u >= 0.015.
- Pitch B (PRELIMINARY until PS0.01-x50-monchk splice): B(0.005) -0.487; zero crossing u = 0.336 (Re 100 0.766,
  Re 500 0.149, Re 1000 0.084: local exponents -1.19, -0.89, -0.83).  B(39.9) = 0.482; B/A_c(39.9) = 0.106
  (Re 100 0.095).  Rate-step B predicts the pitch ramps on t in [0.15, 1.1] to 8.2e-5 / 1.9e-4 (1.6 / 2.0 % of max
  DeltaC_L; Re 100 1.0 / 0.9 %; PR1 max sits at t = 0.71 = the unspliced switch window).  Ramp tail lam_rel 0.1.
- PS0.01-x50-monchk (t 0.65 -> 0.70, mover ON, local 8 oversubscribed) running slowly beside Re 300 HS0.005;
  analysis/rerun_after_monchk.sh (pid 60010 in analysis/rerun.pid) reruns pitch_B_rs + kernels_final with the splice when it ends.
  Preliminary outputs kept: pitch_B_rs_re200_PRELIM_nosplice.out, kernels_final/report_PRELIM_nosplice.txt.

## 2026-12-25 00:25: splice done, Re 200 pitch kernel final
- PS0.01-x50-monchk reached t = 0.70 (no NaN/fatal); rerun_after_monchk.sh finished 2026-12-24 21:59:58 ("RERUN DONE (spliced)").
- Splice (0.65, 0.70] mover-on: off - on max 1.00e-4, 2.8e-6 at t = 0.70 (Re 100: 1.7e-7).  Residual kink at the
  t = 0.65 join: max |2nd difference| 2.8e-6 (Re 100 1.7e-7; elsewhere median 1.5e-10), i.e. 3e-4 of DeltaC_L there;
  the t = 0.70 join 8.6e-9.
- Spliced vs preliminary: B(u <= 1) table and zero crossing unchanged to 4 digits (B(0.005) -0.4871, u0 = 0.3360);
  rate-step-B prediction of the ramps on [0.15, 1.1]: PR1 8.20e-5 (was 8.24e-5), PR0.5 1.91e-4 (unchanged), so the
  1.6 / 2.0 % (Re 100 1.0 / 0.9 %) is NOT the switch transient.  lam_rel 0.1 again (min rms 1.114e-5); joint-fit
  residual max 8.20e-5 at t = 0.71, t > 1.6 max 1.56e-5.  B(39.9) = 0.482 unchanged.
- Final outputs: analysis/pitch_B_rs_re200.out, kernels_final/{report.txt,kernels.npz}; *_PRELIM_nosplice kept for reference.

## 2026-12-25 00:50: cfd-test cleanup; Re 200 moment kernels
- cfd-test ztp_re200: HR0.05, HR0.1, PR0.5-x50 were never reconstructed -> processor dirs pulled first to
  re200/results_cfdtest/ (4816 files, md5 match), then deleted on cfd-test (now 222 MB, 24 GB free). Re 300 untouched.
- Moment kernels (analysis/moment/re200/report.txt): m_M -0.0002, n_M -0.0530 (inviscid -0.0491; Re 100 -0.0544,
  Re 1000 -0.0510); C_m LOO lambda 3.2e-9, held-out HR0.5 4.3e-5; M_h(39.9) 1.111 (Re 100 1.032, Re 500 1.222,
  Re 1000 1.298); x_cp(39.9) 0.2550; M_th(39.9) -0.0786 (Re 100 -0.0907, Re 500 -0.0789, Re 1000 -0.0595);
  ramp tail lam_rel 0.3, joint residual max 2.7e-4 (PR0.5) / 7.7e-5 (PR1).  Splice (0.65, 0.70] off - on 1.3e-4 in C_m.
