# Re 400 kernel campaign (kernels + 1 check; plan: ~/.claude/plans/cheerful-booping-glade.md, RE200/RE300_DESIGN.md)

## 2026-12-25 07:05 static base
- steady_re400/steady_aoa0 (mesh ell_scaled_nnu716_nmu210_re400; Oct 2026, 10000 it) extended 10000 -> 12000 with
  OpenFOAM 14 (ell_re_scaling/re400_aoa0_ext.sh: extend_case.sh + run_batch.sh ONLY="0", 6 ranks).
  C_D 0.1611464775698 -> 0.1611464760139; |dC_D| over the last 1000 it 3.3e-10; C_L -1.0e-11.  Converged.
- The other 12 angles (6000 it, all with End) are extended 6000 -> 12000 at the end of the local chain.

## 2026-12-25 07:12 cases built
- re400/: scripts copied from re300 (md5 identical); `./build_cases.sh 400 <steady_aoa0>` -> frame_base (nu 2.5e-3),
  HR0.05/0.1/0.2/0.5/1, HS0.005/0.01/0.02, PS0.01-x50, PR1-x50, PR0.5-x50.
- diff vs re300: only fields (0/U, p, phi incl. boundary value lists), nu, decomposeParDict; 0/U and 0/p boundary
  structure identical (value lists stripped).
- moveMesh check (scratch, ascii) to t = 0.6: PR1-x50 -0.2500000 deg, PS0.01-x50 -0.4950000 deg; rigid to 1.3e-10,
  angle spread 1.7e-9 deg.  Same as Re 300.
- Decomposed: HR* 8 (decompose_coded.sh), HS* 6 (decompose_coded.sh), PS/PR 8 (decomposePar).  Coded farfield block
  (value list excluded) identical on every processor and identical to re300.

## 2026-12-25 07:20 distributed and launched (user: "build Re400 cases and distribute the workload")
- md5 of transferred files match: machine B 867, cfd-test 292 (+144 for HR0.1, moved later).  READY files created.
- Split = the Re 300 one (Re 300 times: machine B 8.7 h, cfd-test 9.3 h, local ~10 h; x ~1.54 at Re 400):
  - machine B $REMOTE_B_DIR/ztp_re400 (started by ../ztp_re300/after_re300b.sh after the Re 300 checks; chain_B.pid):
    HR1 -> HR0.5 -> HR0.2 -> PS0.01-x50 (dense 0.0025 on [0.1, 0.6]) -> PR1-x50.
  - cfd-test /home/raji/cases/ztp_re400 (8 oversubscribed; ../ztp_re300/after_re300.sh after PR0.5-x50-dt2; then
    after_chain2.sh): HR0.05 -> PR0.5-x50, then HR0.1.
    (HR0.1 was first queued on machine B on a wrong speed ratio; moved back to cfd-test at 07:18 before anything of Re 400 ran.)
  - local re400/local_master.sh (local_master.pid): HS0.01 (dense) -> HS0.005 -> HS0.02 -> static extension of the
    12 other angles 6000 -> 12000 (6 ranks).
- Estimated finish (Re 300 x 1.54, +-30 %): machine B ~21:00, cfd-test ~22:00, local ~22:15.
- Still to do afterwards: Re 400 time-step check (HR0.5-dt2 + PR0.5-x50-dt2) and PS0.01-x50-monchk splice run.

## 2026-12-25 16:34: local power outage, restart
- Local host lost power ~15:40 (rebooted 15:56). HS0.01 (dense) had finished at 11:30. HS0.005 died at t = 0.5646;
  last write t = 0.55 complete on all 6 processors. machine B and cfd-test unaffected.
- local_master.sh relaunched 16:33 (user instruction). The chain re-ran HS0.01's last 200 steps (1.10 -> 1.11: the run end
  1.11 is not on the 0.05 write grid, so the last write is 1.10). Its forceCoeffs rows are bit-identical to the original;
  the duplicate moved to HS0.01/postProcessing/forceCoeffs_dup_rerun_1.1_after_outage. Old logs: *.attempt_163401/163542,
  HS0.0{1,05}.series.log.pre_outage.
- HS0.005 resumed from 0.55 at 16:35. Local ETA now ~01:30 (HS0.005 -> HS0.02 -> statics).

## 2026-12-25 23:10: all Re 400 transients done; checks launched (user: "run the checks on 400 on the idle machines")
- machine B chain complete 21:51 (HR1 HR0.5 HR0.2 PS0.01-x50 PR1-x50); cfd-test 22:56 local (HR0.05 PR0.5-x50 HR0.1);
  local HS0.01/0.005/0.02 done; no NaN/fatal. Local static extension running (0.5-4 deg done at 22:54).
- machine B `ztp_re400/check_B.sh` (copy of re400/check_B.sh, md5 54da8af4): HR0.5-dt2 (copy of HR0.5: 0, constant,
  system, freestreamValue.coded, processor*/{0,constant,2}; t 2 -> 4, dt 6.25e-4) then PS0.01-x50-monchk (t = 0.65 state,
  dynamicMeshDict.stageA -> dynamicMeshDict, points.unrotated -> points; t 0.65 -> 0.70 mover on).  Started 23:09.
- cfd-test `ztp_re400/check_cfdtest.sh` (md5 b44afe6b): PR0.5-x50-dt2 (copy after stage B; constant points = rotated
  t = 2 points, cmp checked), t 2 -> 4 at dt 6.25e-4, mover off, oversubscribed.  Started 23:10 local.

## 2026-12-26 01:35: Re 400 pulled (cfd-test complete; machine B force histories staged, full machine B pull running); deconvolution
- cfd-test ztp_re400 -> re400/results_cfdtest: md5 of 5397 files match.  machine B: full pull (pull_remote.sh re400 machine B,
  ~9.5 GB) running; postProcessing + logs were rsynced first (separate rsync into the same results_B) so the
  analysis could run.  The full pull's md5 check covers those files too.
- POWER-OUTAGE ARTEFACT: HS0.005/postProcessing/forceCoeffs/0/forceCoeffs.dat ended in a partial line (t = 0.56462,
  cut by the 15:40 power loss) -> loadtxt failed.  Original kept as forceCoeffs.dat.truncated_by_outage; only that
  partial line removed.  The 585 rows on t in (0.55, 0.5646] in that file match the restart's 0.55 directory to 3e-11.
- re400/analysis (as Re 300; STEADY 0.0422466093, C_L(2) 0.1684172962):
  - Cross-convolution: worst HR0.1-HR1 1.5e-3 of peak (u < 0.5); <= 3.9e-4 for t >= 2.5.
  - 5 ramps: LOO min 3.71e-4 at 1e-13, chosen 3.2e-12; blind HR0.5 rel rms 1.17e-4; m = 1.5754;
    A_c(39.9) = 4.8438 vs static 4.8410 (+0.06 %).  A_c min 1.905 at u = 0.0816 (trend 3.22 Re^-0.614 -> 0.082).
  - Pitch: splice off - on 8.7e-5; B(0.005) -0.3711, zero crossing u = 0.1794, B(39.9) 0.5705; lam_rel 0.1;
    joint residual max 2.75e-4 (PR0.5) / 1.0e-4 (PR1).
  - Hold dt check (dtcheck_re400.out): +0.19, -0.08, -0.84, -0.41, +0.01, -0.59, +0.12 % at t = 2.05 .. 4; max Co 1.50.
    Passes (~1 %).
  - Moment kernels (analysis/moment/re400): m_M -0.0002, n_M -0.0520, C_m held-out HR0.5 7.5e-5, M_h(39.9) 1.1954,
    x_cp(39.9) 0.2532, M_th(39.9) -0.0699.

## 2026-12-26 02:00: Re 200/300/400 added to the findings report and the paper draft
- analysis/cross_re: cross_re_kernels.py (6 Re, new ordered plasma palette), findings_numbers.py -> findings_numbers.txt (every
  quoted number at six Re), findings_figs.py; moment figures (analysis/moment) regenerated; FINDINGS.tex/.pdf updated (11 pp).
  Backups: *_2026-12-18.bak, findings_figs_2026-12-19.py.bak, figs_findings_2026-12-24.bak/, FINDINGS_2026-12-26_pre6re.tex.bak.
- reports/kernels_paper: paper_figs.py (6 Re; blind/drag-tilt figures stay Re 100/500/1000), main.tex updated (22 pp; no moment
  kernels). Backups: paper_figs_2026-12-20.py.bak, figs_2026-12-pre6re.bak/, main_before_6re.tex.bak.
- Out-of-sample check: u_min law from Re 100/500/1000 (3.22 Re^-0.614, in the plan before the runs) predicted 0.1245/0.0970/0.0813,
  measured 0.1241/0.0967/0.0811.
- Dense early fields (HS0.01, PS0.01-x50 at Re 200/300/400) are still decomposed (209 times in processor dirs), not reconstructed.

## 2026-12-26 07:20: dense early fields reconstructed (Re 200/300/400, user request)
- `recon_dense.sh <case> <coded>` (+ `recon_swap.py`), driven by `recon_dense_all.sh`: `reconstructPar -time 0.1:0.6`,
  201 times each, all fields (U, U_0, p, phi, Cp, wallShearStress; pitch also polyMesh/points, meshPhi, Uf, Vc0).
- HS0.01 (local re{200,300,400}/HS0.01): coded farfield block stripped byte-exactly from processor*/t/U for the
  reconstruction, originals moved back (md5 check: 1206/1206 bitwise), coded block re-inserted into every root t/U.
- PS0.01-x50 (re{200,300,400}/results_B/PS0.01-x50): reconstructed mesh is a rigid rotation, angle = rate-step
  formula to 6e-14 deg at all 201 times.
- Processor dirs kept (they also hold t = 0, 0.05 and 0.65-1.11).

## 2026-12-26 08:00: coherent-structure sheets of the plunge rate step HS0.01, Re 200 and 300 (user request)
Plan: ~/.claude/plans/cheerful-booping-glade.md.  Code, caches and figures: `analysis/coherent/` (README.md there).
- Clock s = u/u_min (u = t - t0 - tau/2); panels s = 0.1 ... 3.9; input constant from s_tau = 0.040 / 0.052.
- Disturbance u' = U - U_base - (0, w) (lab frame), omega', Q' from a least-squares cell gradient (`foammesh.py`):
  foamPostProcess v14 here runs grad/mag/vorticity/writeCellCentres but writes no file (strace: no open for write).
- FTLE of the total velocity (flowkit.ftle) through `plate_field.py` (no interpolation through the plate); Delta FTLE vs base.
- Also reconstructed t = 0.05 in re{200,300}/HS0.01 (pre-onset drift check: <= 4e-6 in the view box).
- 2026-12-26: added full-velocity sheets (D) and FTLE-ridge sheets (E, X_compare_E); ridges move <= 0.003 c (95th pct) by s = 3.9 at dA = 0.5 deg.
- 2026-12-26: plain disturbance-field sheets P_{omega,u,v} and x-s diagrams X_xs (fig_plain.py).
- 2026-12-26: Re 400 cache, zoomed one-range omega'/w sheets (Z_*), circulation budget G_circ/circ.npz: total ~0, LE x<0.1 holds ~-0.7w at all s (no pile-up beyond w), rear-half +vorticity sheds into the wake.
- 2026-12-26: decomposition plan for K_h(u) via vortex impulse written to analysis/coherent/PLAN_lift_decomposition.md (not started).
- 2026-12-26: kernel decomposition built (coherent/decomp.py, figs D1-D4, outcome in coherent/PLAN_lift_decomposition.md): dip is in the bound term (slower LE build-up ~63 %, slower TE release ~35 %, negative vorticity moving aft ~21 %, positive centroid term -21 %), rise is the wake term; wall-generation split of the original plan is identically the lift (Lighthill), replaced.
- 2026-12-26: TE pressure jump (coherent/fig_te.py, D5_TE): near-edge step load ~ C_TE/sqrt(1-x); C_TE collapses on s and crosses zero (Kutta) at s = 1.04/1.00/0.98 (Re 200/300/400) = kernel minimum; overshoot to -0.05 at s = 2.
- 2026-12-26: hypothesis register (H1-H4, T&R, Graham) added at the top of analysis/coherent/PLAN_lift_decomposition.md; first look: TE Kutta-crossing time ~Re^-0.70 vs u_min ~Re^-0.61. FINDINGS A.7: TE-region scale corrected to Re^-3/8 c, drift caveat added.
- 2026-12-30: collaborator's dense restarts (U every 0.0025, t 0.1-0.4, forces kept), cases built by scratch mk_restart.py
  (copy case + per-rank t = 0.1 state; endTime 0.4, writeInterval 0.0025):
  local chain (dense_chain_local.sh, pid file): ratestep/rs_da0.5_tau0.005_w0.0025 (Re 500, tau 0.005, restarted from the
  tau = 0.01 pre-onset t = 0.1 state, tau/Tp edited in processor*/0.1/U + fvModels + 0/U + coded; dt 5e-5 [the original
  tau 0.005 run used 2.5e-5: dCl 0.6 % lower mid-rise, 0.05 % at rise end]) -> rs_da0.5_tau0.01_W2_w0.0025 -> re100/HS0.01_w0.0025.
  machine B: ztp_re1000/HS0.01_w0.0025 (8 ranks; forces match the original run to 2e-11), then ztp_ratestep/
  rs_da0.5_tau0.01_E1120_w0.0025 (staged, NOT started; from t = 0, dt 5e-5 instead of 4e-5 so writes land on the 0.0025 grid,
  331,520 cells, ~4.5 h). Re 200/300/400 HS0.01 dense archives (U t 0.1-0.6) sent to machine B ztp_re{200,300,400}/, md5 OK.
- 2026-12-30 16:00-17:10: machine B Re 1000 dense restart COMPLETE 15:59 (121 writes, no nan/fatal); E1120 started on machine B 16:00
  (phase 2 from 16:24). Re 1000 pulled to re1000/HS0.01_w0.0025_B, U reconstructed locally (strip/restore trick, processor U
  md5 restored; machine B-built dynamicCode .so does not load locally), forces vs original HS0.01: |dCl| <= 7.6e-11 over 6001 steps.
  machine B processor dirs of ztp_re1000/HS0.01_w0.0025 deleted after pull. Archive re1000_HS0.01_w0.0025_U_t0.1-0.4.tar.gz
  (670 MB, md5 ddf42520700bdcbf5da64bf71ef3859c) -> machine B ztp_re1000/, md5 OK.
  Local tau 0.005 COMPLETE 16:11; vs original cfd-test tau 0.005 (dt 2.5e-5): Cl -0.60 % at t 0.1025, <= 0.01 % for t >= 0.11.
  Archive ratestep/rs_da0.5_tau0.005_w0.0025_U_t0.1-0.4.tar.gz (450 MB, md5 94ac064d9c4089254464edea6b8d174a) -> machine B
  ztp_ratestep/, md5 OK. Local chain now on W2.
- 2026-12-30 18:43: local chain ALL DONE. W2 (vs original W2: |dCl| <= 4.5e-10, 6001 steps) and Re 100 (vs re100/HS0.01: |dCl| <= 1.8e-11)
  reconstructed (U only, strip/restore), archives -> machine B, md5 OK:
  ztp_ratestep/rs_da0.5_tau0.01_W2_w0.0025_U_t0.1-0.4.tar.gz (517 MB, 900a8dfc72e540016382e6282815564c),
  ztp_re100/re100_HS0.01_w0.0025_U_t0.1-0.4.tar.gz (203 MB, b1d22daa30718e70dd6502bd95cc766a). E1120 on machine B at t 0.304 (19:26).
- 2026-12-30 20:49: E1120 COMPLETE on machine B (no nan/fatal). machine B link fell to ~64 KB/s, so the pull was stopped (partial local
  copy ratestep/rs_da0.5_tau0.01_E1120_w0.0025_B holds only constant/system/forces). On the user's go, U reconstructed ON machine B
  (tools/recon_B.sh + tools/recon_swap.py in $REMOTE_B_DIR/, single core, 15 s; processor U md5 restored). Forces vs the
  earlier E1120 run (ratestep_B/rs_da0.5_tau0.01_E1120_partial, dt 5e-5): |dCl| <= 1.2e-10 over 8001 steps; vs E800 delivery
  +0.35 % at t 0.105, <= 0.01 % for t >= 0.2. Archive built on machine B: ztp_ratestep/rs_da0.5_tau0.01_E1120_w0.0025_U_t0.1-0.4.tar.gz
  (934 MB, md5 a167da2fdf64ff2e7cf5dc6227fc004d). E1120 processor dirs (3.9 GB, the only copy of p/phi) still on machine B.
- 2026-12-31: pitch trailing-edge singularity strength (analysis/coherent/pitch_te.py, fig_pitch_te.py -> figs/D6_pitchTE; register O2):
  C_TE,B follows the 3/4-chord rule 0.25 C_TE,h through phase A, zero at s 1.08-1.21; B = 0.25 K_h (has the dip) + monotone chord-wide deficit.
  Note: in the Re 200-400 meshes the patch named plate_upper is the LOWER side (owner cells at y < 0).
- 2026-12-31: pitch disturbance-vorticity sheets Zp_omega_{th,rate}_re{200,300,400} (analysis/coherent/pitch_vort.py, README).
  PlateTri wall-side bug (patch names swapped) fixed; latent, no figure changed.
