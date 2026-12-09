#!/usr/bin/env python3
"""Deconvolution-free test of a viscous 3/4-type rule (2026-12-08).  If B = b a0 A_c then, for any motion,
dCL(t) = CL_pitch - CL_twin = b a0 (A_c * thetaddot)(t),  with  A_c * thetaddot = d/dt CL_twin - m thetaddot
(m = 1.5673, potential-flow added mass on E800).  So dCL against X = b (dCL_twin/dt - m thetaddot) is a straight
line through the origin of slope a0 iff the rule holds.  Usage: pitch_rule_line.py [pitch case] (default: dt/2 bench)"""
import numpy as np, math, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import plunge_data as pd
M, B = 1.5673, 0.5
case = sys.argv[1] if len(sys.argv) > 1 else 'pitch/pitch_mid_da0.5_Tp1_dt2.5e-4'
tp, _, cp = pd.raw(case + '/postProcessing')
g, Ltw = pd.lift(pd.RUNS[1.0], 1.0)                          # twin on the 2.5e-4 grid
th = math.radians(0.5); x = np.clip((g - 0.1) / 1.0, 0, 1)
tdd = np.where((x > 0) & (x < 1), th * 60 * x * (1 - x) * (1 - 2 * x), 0)
dtw = np.gradient(Ltw, g)
X = B * (dtw - M * tdd)
Y = np.interp(g, tp, cp) - Ltw
print('%6s %11s %11s %8s   %s' % ('t', 'X=b(Ctw\'-m thdd)', 'dCL', 'a0(t)', '(m thdd / Ctw\')'))
for T in [0.12, 0.15, 0.2, 0.25, 0.3]:
    i = int(round(T / (g[1] - g[0])))
    print('%6.2f %11.4e %11.4e %8.3f   %.3f' % (T, X[i], Y[i], Y[i] / X[i], M * tdd[i] / dtw[i]))
m = (g >= 0.12) & (g <= tp.max())
a0, res = np.polyfit(X[m], Y[m], 1, full=True)[:2]
print('line fit over t in [0.12, %.2f]: slope %.4f, intercept %.2e;  proportional fit slope %.4f' %
      (tp.max(), a0[0], a0[1], (X[m] @ Y[m]) / (X[m] @ X[m])))
