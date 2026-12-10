#!/usr/bin/env python3
"""BLIND prediction for P4 (2026-12-10): pitch ramp about the QUARTER chord, written BEFORE the run is launched.

Motion (case pitch/pitch_qc_da0.5_Tp1, inertial frame, E800, Re 500): identical to P1 except the pivot,
    theta = 0.5 deg * smootherstep((t - 0.1)/1),  pivot x_p = 0.25 (plate x = 0..1; P1 had 0.5).
Model (paper eq. model; kernels referred to MID-CHORD, pivot enters through kinematics only):
    w0 = theta + (1/2 - x_p) thetadot          (normal velocity of the mid-chord, per unit U)
    C_L = m w0' + (A_c * w0')(t) + (B * theta'')(t),   B = 2 pi K_theta,  A_c = 2 pi K_v.
Nothing in this prediction has seen a quarter-chord run.  Kernels:
    A_c : deconv/fit.npz with the R10 rate-step reading spliced in on u in [0.005, 0.1] (as empirical_C.py)
    B   : u <= 1 from P3 (pitch_B_P3.npz, held at B(0.005) below);  1 < u <= 4.9 from P1-h - TW1-h (half time step,
          pitch_B_P1h.npz, the dt-checked deconvolution; P4 runs on the same half-step schedule); flat beyond (unused, t <= 5).
Comparison: (i) 3/4-chord rule B = (b/2) A_c with the same A_c; (ii) mid-chord kernels WITHOUT the pivot shift (w0 = theta),
i.e. what one gets by reusing P1's response for another axis -- shows the size of the kinematic term being tested.
Pass rule (fixed now): two-kernel max|C_L,CFD - C_L,pred| over t in [0.1, 5] <= 2 % of peak |C_L,CFD|.
Output: analysis/pitch/prediction_P4.dat (t, theta, C_L two-kernel, C_L 3/4 rule, C_L no-shift); sha256 printed.
Run: cd moving_airfoil && python3 analysis/predict_P4.py
"""
import numpy as np, os, hashlib
from scipy.signal import fftconvolve
H_ = os.path.dirname(os.path.abspath(__file__))
f = np.load(os.path.join(H_, 'deconv', 'fit.npz')); rs = np.load(os.path.join(H_, 'pitch_B_P3.npz'))
ph = np.load(os.path.join(H_, 'pitch_B_P1h.npz'))
b = 0.5; du = 2.5e-4; TEND = 5.0; t = np.arange(0, TEND + du / 2, du); U = t
m = float(f['m']); Ac = np.interp(U, f['nodes'], f['Ac'])
Ar = np.median(np.lib.stride_tricks.sliding_window_view(np.pad(rs['A_rs'], 10, mode='edge'), 21), axis=1)
ur = rs['u']; sel = (ur >= 0.005) & (ur <= 0.1); mm = (U >= 0.005) & (U <= 0.1); Ac[mm] = np.interp(U[mm], ur[sel], Ar[sel])
B0 = rs['B'][ur >= 0.005][0]
B = np.where(U <= 1.0, np.interp(U, ur, rs['B'], left=B0), np.interp(U, ph['nodes'], ph['B_half']))
XP, t0, Tp, th_f = 0.25, 0.1, 1.0, np.radians(0.5)
x = np.clip((t - t0) / Tp, 0, 1); inr = (t > t0) & (t < t0 + Tp)
th = th_f * x**3 * (6 * x * x - 15 * x + 10)
th1 = th_f * 30 * x**2 * (1 - x)**2 / Tp
th2 = np.where(inr, th_f * 60 * x * (1 - x) * (1 - 2 * x) / Tp**2, 0.0)
w1 = th1 + (0.5 - XP) * th2                                   # w0'
conv = lambda K, g: fftconvolve(g, K)[:len(t)] * du
CL = m * w1 + conv(Ac, w1) + conv(B, th2)
CL34 = m * w1 + conv(Ac, w1) + conv(b / 2 * Ac, th2)
CLns = m * th1 + conv(Ac, th1) + conv(B, th2)
out = os.path.join(H_, 'pitch', 'prediction_P4.dat')
np.savetxt(out, np.column_stack([t, th, CL, CL34, CLns])[::2], fmt='%.10e',
           header='P4 blind prediction 2026-12-10: pitch about x_p = 0.25, 0.5 deg smootherstep, Tp = 1, t0 = 0.1\n'
                  f't  theta[rad]  CL_two_kernel  CL_3/4_rule  CL_no_pivot_shift   (m = {m:.5f})')
h = hashlib.sha256(open(out, 'rb').read()).hexdigest()
pk = np.abs(CL).max()
print(f"m = {m:.4f};  peak |C_L| two-kernel {pk:.5e} at t = {t[np.abs(CL).argmax()]:.3f}")
for T in (0.15, 0.2, 0.3, 0.5, 0.6, 0.8, 1.0, 1.1, 1.5, 2, 3, 5):
    i = int(round(T / du)); print(f"  t {T:4.2f}  two-kernel {CL[i]:+.5e}  3/4 rule {CL34[i]:+.5e}  no shift {CLns[i]:+.5e}")
print(f"max|3/4 rule - two-kernel| = {np.abs(CL34-CL).max():.3e} ({np.abs(CL34-CL).max()/pk*100:.1f} % of peak);"
      f"  max|no shift - two-kernel| = {np.abs(CLns-CL).max():.3e} ({np.abs(CLns-CL).max()/pk*100:.1f} %)")
print(f"pass band: 2 % of peak = {0.02*pk:.3e}\nwrote {out}\nsha256 {h}")
