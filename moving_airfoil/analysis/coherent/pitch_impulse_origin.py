#!/usr/bin/env python3
"""pitch_impulse_origin.py (2026-12-31): origin dependence of the regional attribution of dT (register O3, correction).

T_R(x0) = 2 d/dt int_R (x - x0) omega' dA / thetadot0 = T_R(1) + 2 (1 - x0) dGamma_R/dt / thetadot0, from
pitch_impulse_re{r}.npz (T_R about the TE) and pitch_impulse_sign_re{r}.npz (region circulations G_R+ + G_R-).
Inviscid reference with the same origin: the Wagner bound sheet of pitch_impulse_inv.py with weight (x_c - x0) and the
same normalisation c = 0.5.  Prints dT = measured - inviscid per region (LE x < 0.1, plate 0.1-0.9, TE 0.9-1) for
x0 = 1 (TE), 0.75, 0.5, 0.25, 0 (LE).  Output: pitch_impulse_origin.out."""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pitch_impulse_inv as PI
from decomp import d1
from cs_common import *
REG = PI.REG; us = np.linspace(0.005, 0.55, 110); p, xc = PI.p, PI.xc

def Fw(x0):
    return {q: np.array([np.trapezoid(((xc - x0) * (1 + np.cos(p)) / (1 + e + np.cos(p)))[(xc >= a) & (xc <= b)],
                                      p[(xc >= a) & (xc <= b)]) for e in PI.eta_t]) for q, (a, b) in REG.items()}

X0 = (1.0, 0.75, 0.5, 0.25, 0.0); INV = {}
for x0 in X0:
    PI.F = Fw(x0); Iu = [PI.I(2 * u) for u in us]
    INV[x0] = {q: 0.5 * np.gradient(np.array([d[q] for d in Iu]), us) for q in REG}
for r in (200, 300, 400):
    o = np.load(f'{HERE}/pitch_impulse_re{r}.npz'); g = np.load(f'{HERE}/pitch_impulse_sign_re{r}.npz')
    u, s = o['u'], o['s']; dt = u[1] - u[0]
    print(f'\nRe {r}: dT by region (measured - inviscid) for impulse origin x0;  columns LE<0.1 / plate / TE | sum over x<=1')
    for sv in (0.25, 1, 2, 3):
        k = np.argmin(abs(s - sv))
        if u[k] < 0.02 or u[k] > 0.47: continue
        row = []
        for x0 in X0:
            v = [o['T_' + q][k] + 2 * (1 - x0) * d1(g['G_' + q + '+'] + g['G_' + q + '-'], dt)[k] - np.interp(u[k], us, INV[x0][q]) for q in REG]
            row.append(f'x0={x0:4.2f}: ' + ' '.join(f'{x:+.2f}' for x in v) + f' |{sum(v):+.2f}')
        print(f'  s {s[k]:4.2f}  ' + '   '.join(row))
