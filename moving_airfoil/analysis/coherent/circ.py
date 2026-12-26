#!/usr/bin/env python3
"""circ.py (2026-12-26): circulation budget of the disturbance vorticity, HS0.01, Re 200/300/400.
Gamma'_region(t) = sum over cells of omega' * area (raw units, dA = 0.5 deg run), regions by cell-centre x:
front x < 0.5 (incl. upstream), rear 0.5 <= x <= 1, wake x > 1, total.  Also the lift C_L(t) - C_L(t0) of the same run
(wind axes as early_A_re*.py).  Output circ.npz and printed table."""
import os, sys, glob, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import *
from foammesh import Mesh2D
out = {}
for r in (200, 300, 400):
    z = np.load(f'{HERE}/cache_re{r}.npz'); M = Mesh2D(CASE[r]); a = M.area; C = M.C; t = z['t']
    om = z['om'].astype(float) * vscale(r)                      # raw omega'
    reg = {'front': C[:, 0] < 0.5, 'rear': (C[:, 0] >= 0.5) & (C[:, 0] <= 1), 'wake': C[:, 0] > 1, 'total': np.ones(len(a), bool),
           'LE (x<0.1)': C[:, 0] < 0.1}
    G = {k: om[:, m] @ a[m] for k, m in reg.items()}
    fs = sorted(glob.glob(f'{CASE[r]}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
    A = np.vstack([np.loadtxt(f, comments='#')[:, :4] for f in fs]); A = A[np.argsort(A[:, 0], kind='stable')]
    _, i = np.unique(A[::-1, 0], return_index=True); A = A[::-1][i]
    th = np.arctan(w_of_t(A[:, 0])); L = (A[:, 3] * np.cos(th) - A[:, 2] * np.sin(th)) * np.cos(th)**2
    CL = np.interp(t, A[:, 0], L) - np.interp(T0, A[:, 0], L)
    out[r] = dict(t=t, s=age(t) / UMIN[r], w=w_of_t(t), CL=CL, **G)
    print(f'Re {r}:')
    for sv in (0.1, 0.5, 1, 2, 3.9):
        k = np.argmin(abs(out[r]['s'] - sv)); w = out[r]['w'][k]
        print(f'  s={sv:<4}: Gamma/w  front {G["front"][k]/w:+.4f}  [LE x<0.1 {G["LE (x<0.1)"][k]/w:+.4f}]  rear {G["rear"][k]/w:+.4f}  '
              f'wake {G["wake"][k]/w:+.4f}  total {G["total"][k]/w:+.5f}   | -2*Gamma(x<=1)/w {-2*(G["front"][k]+G["rear"][k])/w:+.3f}  C_L/w {CL[k]/w:+.3f}')
np.savez(f'{HERE}/circ.npz', **{f'{k}_{r}': v for r, d in out.items() for k, v in d.items()})
