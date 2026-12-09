#!/usr/bin/env python3
"""Pitch linearity check L1 (2026-12-08): mid-chord pitch ramp T_p = 1 at 1 deg vs 2 x the 0.5 deg bench, t <= 0.3.
Also the part that matters for B: the pitch-minus-twin gap, assuming the twin is linear (plunge linearity was
measured to 0.1-0.2 % by amplitude scaling).  Usage: pitch_linearity.py"""
import numpy as np, math, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import plunge_data as pd
t1, _, c1 = pd.raw('pitch/pitch_mid_da1_Tp1_L1/postProcessing')
t5, _, c5 = pd.raw('pitch/pitch_mid_da0.5_Tp1_bench/postProcessing')
g, Ltw = pd.lift(pd.RUNS[1.0], 1.0)
print('%6s %11s %11s %11s %9s %11s %11s %9s' % ('t', 'CL(1)/2', 'CL(0.5)', 'diff', 'rel', 'gap(1)/2', 'gap(0.5)', 'rel gap'))
for T in [0.12, 0.15, 0.2, 0.25, 0.3]:
    if t1.max() < T - 1e-9: break
    a, b = np.interp(T, t1, c1) / 2, np.interp(T, t5, c5); tw = np.interp(T, g, Ltw)
    print('%6.2f %11.4e %11.4e %11.3e %9.2e %11.4e %11.4e %9.2e' % (T, a, b, a - b, (a - b) / b, a - tw, b - tw, (a - b) / (b - tw)))
