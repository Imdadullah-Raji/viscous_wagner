#!/usr/bin/env python3
"""Convergence of the pitch kernel B(u) (PITCH_DESIGN.md §9, 2026-12-09).

Three pairs, each pitch rate step minus its plunge twin (both to t >= 0.61, u <= 0.5):
  base : P3   pitch/pitch_mid_rs_da0.5_tau0.01            - R10   ratestep/rs_da0.5_tau0.01              (E800, dt 5e-5)
  dt   : T-P3 pitch/pitch_mid_rs_da0.5_tau0.01_dt2.5e-5   - T-R10 ratestep/rs_da0.5_tau0.01_dt2.5e-5     (E800, dt 2.5e-5)
  mesh : M-P3 pitch/pitch_mid_rs_da0.5_tau0.01_E1120      - ratestep_B/rs_da0.5_tau0.01_E1120_partial (E1120, dt 5e-5)
B = DeltaC_L / thetadot0 at u = t - t0 - tau/2;  A_c = (dL_twin/dt)/vdot0;  a0 = B/(b A_c).
Pass rule (fixed before the runs): |dB| <= 0.01 and |da0| <= 0.01 on u in [0.01, 0.5], zero crossing of B survives.
dt error of the 5e-5 result (backward, 2nd order) ~ (B5 - B2.5)*4/3.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/pitch_convergence.py
"""
import math, os, numpy as np
from plunge_data import raw, ROOT
T0, TAU, TR, DA, b = 0.1, 0.01, 0.5, 0.5, 0.5
def F(u):
    X = np.clip(u / TAU, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= TAU, u - 0.5 * TAU, TAU * X**4 * (X * X - 3 * X + 2.5)))
thd0 = math.radians(DA) / TR; vd0 = math.tan(math.radians(DA)) / TR
def twin(p):
    t, cd, cl = raw(p); th = np.arctan(vd0 * (F(t - T0) - F(t - T0 - TR)))
    return t, (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
def pitch(p):
    t, _, cl = raw(p); return t, cl
PAIRS = {'base': ('pitch/pitch_mid_rs_da0.5_tau0.01', 'ratestep/rs_da0.5_tau0.01'),
         'dt':   ('pitch/pitch_mid_rs_da0.5_tau0.01_dt2.5e-5', 'ratestep/rs_da0.5_tau0.01_dt2.5e-5'),
         'mesh': ('pitch/pitch_mid_rs_da0.5_tau0.01_E1120', 'ratestep_B/rs_da0.5_tau0.01_E1120_partial')}
g = np.arange(0, 0.61, 2.5e-5); u = g - T0 - TAU / 2
R = {}
for k, (pp, tp) in PAIRS.items():
    try:
        a, b_ = pitch(pp + '/postProcessing'), twin(tp + '/postProcessing')
    except Exception as e:
        print(f"{k}: not available ({e.__class__.__name__})"); continue
    if min(a[0][-1], b_[0][-1]) < 0.6099: print(f"{k}: incomplete (pitch to {a[0][-1]:.4f}, twin to {b_[0][-1]:.4f})"); continue
    Lp, Lw = np.interp(g, *a), np.interp(g, *b_)
    B = (Lp - Lw) / thd0; Ac = np.gradient(Lw, g) / vd0
    # pointwise slopes carry single-sample spikes at restart seams of the twin force files (e.g. t = 0.313);
    # a 21-sample (5e-4) running median removes them and leaves a monotone signal unchanged.
    Ac = np.median(np.lib.stride_tricks.sliding_window_view(np.pad(Ac, 10, mode='edge'), 21), axis=1)
    R[k] = dict(B=B, Ac=Ac, a0=B / (b * Ac), pre=np.abs((Lp - Lw)[g < T0]).max())
    zc = u[(u > 0.02) & (u < 0.5)][np.argmax(B[(u > 0.02) & (u < 0.5)] > 0)]
    R[k]['zc'] = zc
    print(f"{k:5s}: pre-motion max|dC_L| {R[k]['pre']:.2e}   B zero crossing u = {zc:.4f}")
U = (0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.45, 0.49)
idx = [np.argmin(abs(u - x)) for x in U]
print(f"\n{'u':>6}" + ''.join(f" {'B '+k:>10} {'a0 '+k:>9}" for k in R))
for x, i in zip(U, idx):
    print(f"{x:6.3f}" + ''.join(f" {R[k]['B'][i]:+10.4f} {R[k]['a0'][i]:+9.4f}" for k in R))
# B = dC_L/thetadot0 holds only until the rate steps down: the step-down pulse spans t 0.6-0.61, u 0.495-0.505,
# where A_c = slope/vdot0 passes through +-300 and a0 is undefined.  The pass window therefore ends at u = 0.49.
win = (u >= 0.01) & (u <= 0.49)
for k in ('dt', 'mesh'):
    if k in R and 'base' in R:
        dB, da = R['base']['B'] - R[k]['B'], R['base']['a0'] - R[k]['a0']
        print(f"\n{k}: base - {k}:")
        for x, i in zip(U, idx): print(f"  u {x:5.3f}  dB {dB[i]:+.5f}  da0 {da[i]:+.5f}  dA_c {(R['base']['Ac'][i]-R[k]['Ac'][i]):+.5f}")
        mB, ma = np.abs(dB[win]).max(), np.abs(da[win]).max()
        uB, ua = u[win][np.argmax(np.abs(dB[win]))], u[win][np.argmax(np.abs(da[win]))]
        print(f"  max |dB| on [0.01,0.49] = {mB:.5f} at u {uB:.4f};  max |da0| = {ma:.5f} at u {ua:.4f}")
        if k == 'dt': print(f"  Richardson dt error of the 5e-5 result: max |dB|*4/3 = {mB*4/3:.5f}")
        print(f"  zero crossing: base {R['base']['zc']:.4f}, {k} {R[k]['zc']:.4f}")
        print(f"  VERDICT ({k}): {'PASS' if mB <= 0.01 and ma <= 0.01 and R[k]['zc'] < 0.5 else 'FAIL'}")
