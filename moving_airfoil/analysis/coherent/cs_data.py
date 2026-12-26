#!/usr/bin/env python3
"""cs_data.py (2026-12-26): cache per Re of the HS0.01 dense window t = 0.1..0.6 (201 times).
Stored (float32): U (total, plate frame), up = u'/(wdot0 u_min) with u' = U - U_base - (0, w(t)) (lab-frame disturbance),
om = omega'/(wdot0 u_min), Q = Q[u']/(wdot0 u_min)^2.  Gradients: foammesh least squares, plate faces value 0.
Run: python cs_data.py 200 300     (flowkit env)"""
import sys, os, numpy as np, warnings; warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fluidfoam import readvector
from foammesh import Mesh2D
from cs_common import *

def build(r):
    c = CASE[r]; M = Mesh2D(c); M.lsq_operator()
    ts = sorted([d for d in os.listdir(c) if d.replace('.', '').isdigit() and 0.1 - 1e-9 <= float(d) <= 0.6 + 1e-9], key=float)
    t = np.array([float(x) for x in ts]); nt, nc = len(t), M.nc
    rd = lambda d: np.array(readvector(c, d, 'U', verbose=False))[:2].T
    Ub = rd('0.1'); sc = vscale(r)
    U = np.empty((nt, nc, 2), np.float32); up = np.empty_like(U); om = np.empty((nt, nc), np.float32); Q = np.empty_like(om)
    for k, d in enumerate(ts):
        Ut = rd(d); D = Ut - Ub
        g = M.grad(D, wall_value=0.0)                    # (nc,2comp,2deriv): g[:,i,j] = d D_i / d x_j
        ux, uy, vx, vy = g[:, 0, 0], g[:, 0, 1], g[:, 1, 0], g[:, 1, 1]
        U[k] = Ut; up[k] = (D - [0.0, float(w_of_t(t[k]))]) / sc
        om[k] = (vx - uy) / sc; Q[k] = -0.5 * (ux**2 + vy**2 + 2 * uy * vx) / sc**2
        if k % 50 == 0: print(f'  Re {r}: {d}', flush=True)
    # plate-face values of u' (no-slip: U = 0 there in the plate frame -> u' = -(0,w) on the plate)
    np.savez(f'{HERE}/cache_re{r}.npz', t=t, C=M.C, Ub=Ub, U=U, up=up, om=om, Q=Q,
             wall_own=M.wall_own, wall_xy=(M.C[M.wall_own] + M.wall_d))
    print(f'Re {r}: {nt} times, {nc} cells -> cache_re{r}.npz')

if __name__ == '__main__':
    for r in map(int, sys.argv[1:] or ['200', '300']): build(r)
