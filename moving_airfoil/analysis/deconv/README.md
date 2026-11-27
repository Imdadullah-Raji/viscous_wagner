# Indicial lift function of the Re 500 plate, from the plunge ramps (2026-10-31)

`analysis/deconvolve.py` -> `A.dat`, `fit.npz`, `report.txt`;  `analysis/plot_deconv.py` -> `figs/deconv_indicial.png`.

Model: L_k(t) = m xdot_k(t) + int A_c(u) xdot_k(t-u) du, x = tan(dA) s(t), all five ramps (T_p 0.05-1, dA 0.5 deg)
fitted jointly by regularised least squares in the time domain (no FFT: spectral zeros of the smootherstep, non-periodic
records, the added-mass delta).  Penalty: curvature of A_c in ln(u + 0.01).  lambda: largest within 10 % of the
leave-one-run-out minimum over T_p = 0.05, 0.1, 0.2, 1 (T_p = 0.5 held out).

What the data determine (stable over 7 decades of lambda):
- cumulative early impulse I(0.02) = m + int_0^0.02 A_c = 1.688 +- 0.003 (thin airfoil 1.634); I(0.1) = 1.845.
- A_c(u) for u >~ 0.25 to 4 digits.  A_c(39.9) = 4.936/rad (0.79 x 2 pi) is L(40)/V of the runs, NOT the static
  secant slope 4.934 (steady SIMPLE C_L(0.5 deg) = 0.0430567, same mesh).  The record crosses the steady value at
  t ~ 35.6 and is still rising +1e-4/unit t at 40 (PITCHUP_DESIGN section 12.6): the true A_c(inf) is not pinned
  better than ~0.1-0.4 %.
- normalised, the viscous response starts LOWER than Wagner (0.39 vs 0.52 of final at u = 0.1) and then
  approaches its final value FASTER (0.916 vs 0.879 at u = 5, 0.963 vs 0.933 at u = 10).
What they do not: the split of I between m (1.55-1.66) and A_c inside u < 0.05 (the fastest ramp).

Checks: blind prediction of T_p = 0.5 rel rms 1.1e-4 (max 1.9e-3 of peak, at ramp end and the dt switches);
final-fit residuals <= 4e-3 of peak during ramps (non-LTI floor: dt-dependent lag + amplitude nonlinearity, cf.
amplitude test), <= 7e-4 for t 2.5-10, <= 2e-5 for t > 10.  A per-run half-step lag term (c dt) did not reduce it.
Residual spikes at t = T_p + 0.6 and 2 are the solver's dt switches (one Euler step each), not model error.

Figure convention (panel a): A_c drawn solid only from u = 0.1, dashed over 0.05-0.1 (~+-8 %), omitted below 0.05.
Any curve there would be the regulariser's pick from a family that fits equally; the data fix only I(0.02).
