#!/usr/bin/env python3
"""Parameter-free LTI test across plunge ramp durations (2026-10-26).

If C_L responds linearly and time-invariantly to the incidence input x(t) = dA*s((t-t0)/T_p), then
y_T = g * xdot_T for ONE indicial function g, and therefore  y_A * xdot_B = g * xdot_A * xdot_B = y_B * xdot_A
for every pair of runs A, B.  No deconvolution, no model.  xdot is analytic (smootherstep), supported only on the
ramp, so the convolutions are short.  Lift is in INSTANTANEOUS relative-wind axes.  Same dA (0.5 deg) everywhere.
"""
import numpy as np, os
from plunge_data import *
Y = {T: lift(p, T) for T, p in RUNS.items()}
GAP = {}   # T_p = 0.1 gap 0.2635-0.7 closed from log.run_0.7 (frame_Tp0.1_clean/README)
g = Y[0.05][0]
XD = {T: s_sd(g, T)[1] for T in RUNS}                 # unit-amplitude input rate

def conv(y, xd):
    k = np.nonzero(xd)[0]; return np.convolve(y, xd[k[0]:k[-1] + 1])[:len(y)] * DT, k[0]

print("pair      t-window      max|L-R|   max|L|    rel")
for i, A in enumerate(sorted(RUNS)):
    for B in sorted(RUNS)[i + 1:]:
        L, sB = conv(Y[A][1], XD[B]); R, sA = conv(Y[B][1], XD[A])
        # each product carries one t0 shift from each factor's support start; align both to the same time axis
        L = np.roll(L, sB); R = np.roll(R, sA); L[:sB] = 0; R[:sA] = 0
        tt = g + 0  # time axis of the double convolution (offset 2*t0 in both, cancels in the comparison)
        for lo, hi in ((0, 2.5), (2.5, 10), (10, 40)):
            m = (tt >= lo) & (tt < hi)
            for T in (A, B):     # drop times whose convolution reaches into a gap (support of the other xdot <= 1.1)
                if T in GAP: m &= ~((tt > GAP[T][0]) & (tt < GAP[T][1] + T0 + max(A, B)))
            if not m.any(): continue
            d = np.abs(L[m] - R[m]).max(); s = np.abs(L[m]).max()
            print(f"{A:4}-{B:<4}  [{lo:4},{hi:4})   {d:.2e}   {s:.2e}   {d/s:.1e}")
