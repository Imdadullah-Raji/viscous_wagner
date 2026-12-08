#!/usr/bin/env python3
"""Numbers for PITCH_EARLY_REPORT.md (2026-12-08): mid-chord pitch vs plunge twin, t <= 0.3 of the T_p = 1 ramp.

1. Delta C_L = C_L,pitch - C_L,twin against (a) inviscid Wagner, Delta C_L = (pi/2) int Phi(2(t-tau)) thetaddot dtau,
   (b) the pre-registered viscous 3/4-rule (prediction column CL_pred - CL_no_rate_term), (c) measurement at two dt.
   a0_eff = (1/2) Delta C_L,meas / Delta C_L,rule  (the model's Delta C_L is linear in a0, rule has a0 = 1/2).
2. Chordwise loading at t = 0.3: pitch minus the moving-mesh translation twin, per side (postProcessing/sides, made by
   foamPostProcess -dict system/sidesDict -time 0.3).  l(x) = Cp_upper - Cp_lower, so C_L(pressure) = int l dx.
   Compared with the inviscid noncirculatory thetaddot pair, Delta p = b^2 thetaddot xi sqrt(1-xi^2), xi = (x-1/2)/b.
"""
import numpy as np, math, os, sys
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H); R = os.path.join(H, '..')
import plunge_data as pd, wagner_exact as we
th = math.radians(0.5); DT = 2.5e-4; b = 0.5
t = np.arange(0, 1.5, DT); x = np.clip((t - 0.1) / 1.0, 0, 1)
td = th * 30 * x**2 * (1 - x)**2; tdd = np.where((x > 0) & (x < 1), th * 60 * x * (1 - x) * (1 - 2 * x), 0)
with np.errstate(divide='ignore'): Phi = we.phi(2 * t)
dinv = (math.pi / 2) * np.convolve(Phi, tdd)[:len(t)] * DT
P = np.loadtxt(os.path.join(H, 'pitch/prediction_mid_Tp1.0.dat'))
g, Ltw = pd.lift(pd.RUNS[1.0], 1.0)
m1 = pd.raw('pitch/pitch_mid_da0.5_Tp1_bench/postProcessing'); m2 = pd.raw('pitch/pitch_mid_da0.5_Tp1_dt2.5e-4/postProcessing')
print('%5s %9s %9s %10s %10s %10s %10s %8s %8s' % ('t', 'thd', 'thdd', 'inviscid', 'visc rule', 'meas 5e-4', 'meas 2.5e-4', 'meas/thd', 'a0_eff'))
for T in [0.12, 0.15, 0.2, 0.25, 0.3]:
    i = int(round(T / DT)); tw = np.interp(T, g, Ltw)
    rule = np.interp(T, P[:, 0], P[:, 1]) - np.interp(T, P[:, 0], P[:, 4])
    a, c = np.interp(T, m1[0], m1[2]) - tw, np.interp(T, m2[0], m2[2]) - tw
    print('%5.2f %9.3e %9.3e %10.3e %10.3e %10.3e %10.3e %8.3f %8.3f' % (T, td[i], tdd[i], dinv[i], rule, a, c, c / td[i], 0.5 * c / rule))

def side(c):
    u = np.loadtxt(f'{R}/pitch/{c}/postProcessing/sides/0.3/upper.xy'); l = np.loadtxt(f'{R}/pitch/{c}/postProcessing/sides/0.3/lower.xy')
    u = u[np.argsort(u[:, 0])]; l = l[np.argsort(l[:, 0])]; assert np.allclose(u[:, 0], l[:, 0], atol=1e-9)
    xx = u[:, 0]; e = np.r_[0, 0.5 * (xx[1:] + xx[:-1]), 1]
    return xx, np.diff(e), 2 * (u[:, 3] - l[:, 3])          # Cp = 2 p (kinematic, q = 1/2)
xx, w, lT = side('plungeMM_da0.5_Tp1_bench'); _, _, lP = side('pitch_mid_da0.5_Tp1_bench'); _, _, lP2 = side('pitch_mid_da0.5_Tp1_dt2.5e-4')
print('\npressure C_L at t = 0.3: twin %.4e  pitch %.4e  pitch(dt/2) %.4e' % ((lT * w).sum(), (lP * w).sum(), (lP2 * w).sum()))
d = lP - lT; xi = (xx - 0.5) / b; T3 = int(round(0.3 / DT))
lnc = 2 * b**2 * tdd[T3] * xi * np.sqrt(np.clip(1 - xi**2, 0, None))      # inviscid thetaddot pair, as C_p jump
print('%12s %11s %11s %11s' % ('x band', 'pitch-twin', 'dt/2', 'inv. pair'))
E = [0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1.0]
for a_, b_ in zip(E[:-1], E[1:]):
    m = (xx >= a_) & (xx < b_); print('%5.2f-%5.2f  %11.3e %11.3e %11.3e' % (a_, b_, (d * w)[m].sum(), ((lP2 - lT) * w)[m].sum(), (lnc * w)[m].sum()))
f, r = xx < 0.5, xx >= 0.5
print('front half %.3e  rear half %.3e  net %.3e   (inviscid pair: front %.3e rear %.3e)' % ((d*w)[f].sum(), (d*w)[r].sum(), (d*w).sum(), (lnc*w)[f].sum(), (lnc*w)[r].sum()))
