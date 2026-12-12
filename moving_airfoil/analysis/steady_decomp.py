#!/usr/bin/env python3
"""[12-12: extended to 2, 4, 8 deg from linrange/plunge_da*_Tp0.1 at t = 40]
Steady loading of the plate at 0.5 deg (plunge ramp Tp=0.5 at t=40, plate frame) in the thin-airfoil basis, 2026-12-12.
Where does the steady viscous lift deficit (slope 4.935 vs 2 pi) sit?  Inviscid: all in the LE term (2 pi per rad), TE = 0.
Brown & Stewartson / T&R steady (their 2.2, 2.5; a0v = 1): LE = 2 pi - pi kappa, TE (cot, Kutta violation) = -pi kappa.
Run: cd moving_airfoil && python3 analysis/steady_decomp.py
"""
import os, math, numpy as np
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = [(0.5, f'{R}/matrix/plunge_da0.5_Tp0.5/postProcessing/sides'), (2, f'{R}/linrange/plunge_da2_Tp0.1/postProcessing/sides'),
         (4, f'{R}/linrange/plunge_da4_Tp0.1/postProcessing/sides'), (8, f'{R}/linrange/plunge_da8_Tp0.1/postProcessing/sides')]
lam = 0.332; sc = 500**(1/16) * lam**(-9/8)
print("All values per radian of incidence. T&R (linear, B_e(0)=0.53): LE = 2pi - pi kappa, TE = -pi kappa; their B_e RISES with alpha_e"
      " (to ~1.05 at 0.45), so their TE term per radian should grow with angle; trailing-edge stall at alpha_e = 0.47.")
print(f"{'deg':>4} {'alpha_e':>7} {'slope':>7} | {'window':>9} {'LE':>7} {'TE':>7} {'sin':>7} {'resid':>6}")
for deg, D in CASES:
    al = math.radians(deg)
    def side(t, n): a = np.loadtxt(f'{D}/{t}/{n}.xy'); i = np.argsort(a[:, 0]); return a[i, 0], a[i, 3]
    x, pu = side(40, 'upper'); _, pl = side(40, 'lower'); _, pu0 = side(0, 'upper'); _, pl0 = side(0, 'lower')
    l = ((pu - pl) - (pu0 - pl0)) / al; W = np.diff(np.r_[0, 0.5 * (x[1:] + x[:-1]), 1])
    for j, (xa, xb) in enumerate(((0.05, 0.95), (0.1, 0.9), (0.15, 0.85), (0.2, 0.8))):
        m = (x > xa) & (x < xb); vt = np.arccos(2 * x[m] - 1)
        X = np.column_stack([np.tan(vt / 2), 1 / np.tan(vt / 2)] + [np.sin(n * vt) for n in range(1, 5)])
        c = np.linalg.lstsq(X, l[m], rcond=None)[0]; p = [math.pi * c[0], math.pi * c[1], math.pi / 2 * c[2]]
        head = f"{deg:4g} {sc*al:7.3f} {2*np.sum(l*W):7.3f}" if j == 0 else ' ' * 20
        print(f"{head} | {xa:.2f}-{xb:.2f} {p[0]:7.3f} {p[1]:+7.3f} {p[2]:+7.3f} {np.abs(X@c-l[m]).max()/np.abs(l[m]).max():6.3f}")
for k, n in ((0, 'inviscid'), (0.2146, 'T&R kappa_s'), (0.409, 'T&R kappa_TR')):
    print(f"{n:>20} | {'':9s} {2*math.pi - math.pi*k:7.3f} {-math.pi*k:+7.3f} {0:+7.3f}")
