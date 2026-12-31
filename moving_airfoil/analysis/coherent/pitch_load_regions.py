#!/usr/bin/env python3
"""pitch_load_regions.py (2026-12-31): where the pitch-rate load l_B sits along the chord, against a crude inviscid estimate.

Measured: l_B(x, u) from pitch_te_re{r}.npz (wall-pressure jump of PS0.01-x50 minus HS0.01, per unit thetadot0),
integrated over the regions 0-0.05 / 0.05-0.25 / 0.25-0.5 / 0.5-0.75 / 0.75-0.95 / 0.95-1.
Inviscid estimate: l_B,inv = 4 sqrt(x(1-x)) + (phi(2u) - 1)/4 * 4 sqrt((1-x)/x)  (pitch-rate quasi-steady load plus the
3/4-rule share of the Wagner deficit, with exact Wagner phi).  The region totals are exact; how the wake-induced part is
shared between regions is approximated by the flat-plate (quasi-steady plunge) shape.  Output: pitch_load_regions.out."""
import os, sys, numpy as np
from scipy.integrate import quad
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..'))
from wagner_exact import phi
REG = {'0-0.05': (0, 0.05), '0.05-0.25': (0.05, 0.25), '0.25-0.5': (0.25, 0.5), '0.5-0.75': (0.5, 0.75), '0.75-0.95': (0.75, 0.95), '0.95-1': (0.95, 1.0)}
E = {k: quad(lambda x: 4 * np.sqrt(x * (1 - x)), a, b)[0] for k, (a, b) in REG.items()}
Q = {k: quad(lambda x: 4 * np.sqrt((1 - x) / x), a, b)[0] for k, (a, b) in REG.items()}
print('regions: ' + ' / '.join(REG))
for u in (0.025, 0.05, 0.1, 0.2, 0.3):
    p = float(phi(np.array([2 * u]))[0]); est = [E[k] + 0.25 * (p - 1) * Q[k] for k in REG]
    print(f'inviscid u {u:.3f} (phi {p:.3f}): ' + ' '.join(f'{v:+.3f}' for v in est) + f' | sum {sum(est):+.3f}')
for r in (200, 300, 400):
    o = np.load(os.path.join(H, f'pitch_te_re{r}.npz')); u, x, dx = o['u'], o['xf'], o['dxf']
    for uv in (0.025, 0.05, 0.1, 0.2, 0.3):
        k = np.argmin(abs(u - uv)); m = [(x >= a) & (x < b) for a, b in REG.values()]
        v = [(o['ell_B'][k, mm] * dx[mm]).sum() for mm in m]
        print(f'Re {r} u {u[k]:.3f} (s {o["s"][k]:.2f}): measured ' + ' '.join(f'{q:+.3f}' for q in v) + f' | sum {sum(v):+.3f}  (B_load {o["B_load"][k]:+.3f})')
