#!/usr/bin/env python3
"""Early-time amplitude linearity of the viscous kernel (2026-12-08), EARLY_RESOLVE_DESIGN.md §8.

Twin rate steps on the F2 mesh, identical except the amplitude: dA = 0.5 deg (rs_da0.5_tau2e-4_F2_cfdtest) and
dA = 1 deg (rs_da1_tau2e-4_F2_cfdtest); tau 2e-4, dt 1e-6, motion start t0 = 1e-4, 8 ranks on cfd-test.
Each reading is normalised by its own hold rate: A(u) = (dC_L/dt)/vdot0 at t = t0 + tau/2 + u (wind axes, as
early_resolve.py). Linear  <=>  d(u) = A_1(u)/A_05(u) - 1 = 0.  Also the level C_L(t)/vdot0 (added mass included).
Above u = 0.015 the R10L/R10 pair (E800) already gives |d| ~ 1e-4.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/early_linearity.py
"""
import math, os, sys
import numpy as np
from plunge_data import raw, ROOT

T0, TAU, TR, DT = 1e-4, 2e-4, 0.5, 1e-6
def F(u):
    X = np.clip(u / TAU, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= TAU, u - 0.5 * TAU, TAU * X**4 * (X * X - 3 * X + 2.5)))
def load(case, da):
    V = math.tan(math.radians(da)); vd0 = V / TR
    t, cd, cl = raw(case + '/postProcessing')
    th = np.arctan(vd0 * (F(t - T0) - F(t - T0 - TR)))
    L = (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
    return t, L / vd0                     # lift per unit hold rate
RUNS = {0.5: 'ratestep/rs_da0.5_tau2e-4_F2_cfdtest', 1.0: 'ratestep/rs_da1_tau2e-4_F2_cfdtest'}
D = {da: load(c, da) for da, c in RUNS.items() if os.path.isdir(os.path.join(ROOT, c, 'postProcessing'))}
if len(D) < 2: sys.exit("need both runs; have %s" % list(D))
tend = min(D[da][0][-1] for da in D)
h = max(DT, TAU / 20)
def A(da, u):
    t, Ln = D[da]; g = T0 + TAU / 2 + np.asarray(u, float)
    return np.where(g + h <= tend, (np.interp(g + h, t, Ln) - np.interp(g - h, t, Ln)) / (2 * h), np.nan)
print(f"last common time {tend:.6g} (u = {tend - T0 - TAU/2:.4g})")
print(f"{'u':>8} {'A 0.5deg':>10} {'A 1deg':>10} {'d = A1/A05 - 1':>15}   level C_L/vdot0: 0.5deg  1deg  rel diff")
for u in (2e-4, 3e-4, 5e-4, 7e-4, 1e-3, 1.5e-3, 2e-3, 3e-3, 5e-3, 7.5e-3, 0.01, 0.015, 0.0195):
    if T0 + TAU / 2 + u + h > tend: break
    a, b = float(A(0.5, u)), float(A(1.0, u))
    tt = T0 + TAU / 2 + u; la, lb = (np.interp(tt, *D[da]) for da in (0.5, 1.0))
    print(f"{u:8.1e} {a:10.4f} {b:10.4f} {b / a - 1:+15.2e}   {la:10.5f} {lb:10.5f} {lb / la - 1:+.2e}")
uu = np.geomspace(2e-4, min(0.0195, tend - T0 - TAU / 2 - h), 400); d = A(1.0, uu) / A(0.5, uu) - 1
for lo, hi in ((2e-4, 1e-3), (1e-3, 5e-3), (5e-3, 0.0195)):
    m = (uu >= lo) & (uu <= hi) & np.isfinite(d)
    if m.any(): print(f"  u in [{lo:.0e}, {hi:.0e}]: max|d| {np.abs(d[m]).max():.2e}  median|d| {np.median(np.abs(d[m])):.2e}")
