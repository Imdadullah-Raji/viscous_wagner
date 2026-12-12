#!/usr/bin/env python3
"""Pitch-specific loading terms (P3 - R10, per unit theta_dot0) against inviscid thin-airfoil theory, 2026-12-12.
Inviscid (Kutta, mid-chord pivot, same w0' in both runs): pitch-specific inputs are theta_dot = q0 (step) and its pulse.
  LE term  -pi b (1 - phi(2u)),   TE term 0,   sin(vt) term  +pi b   (Theodorsen's non-circulatory U*theta_dot lift),
  total pi b phi(2u) = 2 pi (b/2) phi  (the 3/4 rule).   Measured terms from the basis fit of early_fields.py, 3 windows.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/early_fields_inviscid.py
"""
import numpy as np, math, os, sys
sys.argv = ['x']; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'early_fields.py')).read().split('# P3 alone at u = 0.02')[0].replace('print(', 'pass; (lambda *a, **k: None)('))
import wagner_exact as we
b = 0.5
print(f"{'u':>5} | {'LE meas':>16} {'LE inv':>7} | {'TE meas':>16} {'TE inv':>6} | {'sin meas':>16} {'sin inv':>7} | {'total meas':>10} {'total inv':>9}")
for u, r in res.items():
    vals = []
    for xa, xb in ((0.05, 0.95), (0.1, 0.9), (0.15, 0.85)):
        c, _ = basis_fit(r['lth'], xa, xb); vals.append((math.pi * c[0], math.pi * c[1], math.pi / 2 * c[2]))
    v = np.array(vals); ph = float(we.phi(2 * u))
    f = lambda j: f"{v[1, j]:+.3f} [{v[:, j].min():+.2f},{v[:, j].max():+.2f}]"
    print(f"{u:5.2f} | {f(0)} {-math.pi*b*(1-ph):+7.3f} | {f(1)} {0:+6.2f} | {f(2)} {math.pi*b:+7.3f} | {r['B']:+10.3f} {math.pi*b*ph:+9.3f}" + ('  (R10 interp.)' if r['interp'] else ''))
