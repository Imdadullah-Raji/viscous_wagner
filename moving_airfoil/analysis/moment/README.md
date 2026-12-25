# Mid-chord moment kernels (2026-12-24)

Moment about MID-CHORD, nose-up positive, C_m = M/(1/2 rho U^2 c^2). Same inputs as the lift model:

    C_m(t) = m_M (c/U^2) w0'(t) + (1/U) int M_h(u) w0'(t') dt' + n_M (c^2/U^2) theta''(t) + (c/U) int M_th(u) theta''(t') dt'

Inviscid (Theodorsen, a = 0): m_M = 0, M_h = (pi/2) Phi(2u) (Wagner/4), n_M = -pi/64, M_th = -(pi/8)[1 - Phi(2u)].
Any other pivot x_p: same kernels, with w0 = U theta + h' + (c/2 - x_p) theta' (the pivot shift is a plunge of mid-chord).

- `momdata.py`: loaders. Plate x = 0..1, forceCoeffs CofR = LE, Cm counter-clockwise; Cm_mid = 0.5 C_y - Cm_O for plunge and
  mid-chord pitch (pivot fixed), exact transfer with the moving mid-chord for the quarter-chord pivot.
- `moment_kernels.py RE`: recipe of the lift kernels (deconv5 + rate-step splice for M_h; PS0.01-x50 minus HS0.01 for M_th(u <= 0.97);
  joint ramp deconvolution for the M_th tail); held-out PR1-x25 and PK2-x50. Output `re<RE>/{kernels_M.npz, heldout.npz, report.txt}`.
- `fig_moment.py` -> `moment_kernels.{pdf,png}`.

Data repairs (all in the report): Re 500 HR0.1 has no forceCoeffs on t in (0.2635, 0.6995) -> those rows weight 0;
the step-down impulse at u = 0.5 of the pitch rate step bridged on |u - 0.5| < 0.02; Re 1000 PS0.01-x50 mover-off transient
(t = 0.65..0.70) bridged (no mover-on check run exists at Re 1000; Re 100 uses its monchk run as for the lift).

2026-12-25: Re 200 added (`python3 moment_kernels.py 200` -> re200/, log re200.log). momdata.RUNS[200]; the mover-on splice
(0.65, 0.70] now applies to Re 100 and Re 200 (re<RE>/PS0.01-x50-monchk); M_h splice HS0.005 / HS0.01 as Re 100; K_h, K_th
read from re200/analysis/kernels_final/kernels.npz (Re 200 not yet in cross_re_kernels.npz); no held-out runs at Re 200
(section 6 skipped). Figures: Re 200 in pink (#CC79A7); held-out panel (d) still Re 100/500/1000. FINDINGS.tex uses its own
copies (F8_*), unchanged.
