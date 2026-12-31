#!/usr/bin/env python3
"""pitch_impulse_sign.py (2026-12-31): sign split of the bound-region term T of B (pitch_impulse.py) by the sign of the
pitch-rate disturbance vorticity (omega'_PS - omega'_HS) per cell, in the regions LE x < 0.1 and plate 0.1-0.9 (|y| <= 1).
T_R^pm = 2 d/dt sum_{cells in R, sign(c) = pm} m_c / thetadot0  (m_c = Stokes moment of the difference field; cells change
sign only where c ~ 0, so the sums stay continuous).  pm = +: counter-clockwise (lift-reducing when it grows ahead of the TE)."""
import os, sys, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fluidfoam import readvector
from foammesh import Mesh2D
from cs_common import *
from decomp import stokes_ops, d1
from pitch_vort import theta, PS, THD0
REG = {'LE x<0.1': (-0.5, 0.1), 'plate 0.1-0.9': (0.1, 0.9), 'TE 0.9-1': (0.9, 1.0)}
def run(r):
    z = np.load(f'{HERE}/cache_re{r}.npz'); t = z['t']; dt = t[1] - t[0]; u = age(t); s = u / UMIN[r]
    M = Mesh2D(PS[r]); Gu, Gv, Mu, Mv = stokes_ops(M); X, Y, a = M.C[:, 0], M.C[:, 1], M.area
    rd = lambda d: np.array(readvector(PS[r], d, 'U', verbose=False))[:2].T
    def Up(d, th):
        U = rd(d); c, s_ = math.cos(th), math.sin(th); return np.column_stack([U[:, 0]*c - U[:, 1]*s_, U[:, 0]*s_ + U[:, 1]*c])
    Ubp = Up('0.1', 0.0); Ubh = z['U'][0].astype(float)
    masks = {q: (abs(Y) <= 1) & (X >= x0) & ((X < x1) if x1 < 1 else (X <= x1)) for q, (x0, x1) in REG.items()}
    acc = {f'{q}{sg}': np.zeros(len(t)) for q in REG for sg in '+-'}; G = {f'{q}{sg}': np.zeros(len(t)) for q in REG for sg in '+-'}
    for k, tt in enumerate(t):
        D = Up(f'{tt:g}', float(theta(tt))) - Ubp - (z['U'][k].astype(float) - Ubh)
        c = Gu @ D[:, 0] + Gv @ D[:, 1]; m = Mu @ D[:, 0] + Mv @ D[:, 1] - D[:, 1] * a
        for q, mk in masks.items():
            for sg, sel in (('+', c > 0), ('-', c <= 0)):
                acc[q + sg][k] = m[mk & sel].sum(); G[q + sg][k] = c[mk & sel].sum()
    o = dict(t=t, u=u, s=s, **{'T_' + k: 2 * d1(v, dt) / THD0 for k, v in acc.items()}, **{'G_' + k: v / THD0 for k, v in G.items()})
    np.savez(f'{HERE}/pitch_impulse_sign_re{r}.npz', **o)
    print(f'\nRe {r}:  T by region and sign (+ = counter-clockwise);  circulation per unit thetadot0 in brackets')
    for sv in (0.25, 0.5, 1, 1.5, 2, 3):
        k = np.argmin(abs(s - sv))
        if u[k] < 0.02 or u[k] > 0.47: continue
        print(f'  s {s[k]:4.2f}: ' + ' | '.join(f'{q}: +{o["T_"+q+"+"][k]:+.3f} -{o["T_"+q+"-"][k]:+.3f} [{o["G_"+q+"+"][k]:+.3f} {o["G_"+q+"-"][k]:+.3f}]' for q in REG))
if __name__ == '__main__':
    for r in map(int, sys.argv[1:] or ['200', '300', '400']): run(r)
