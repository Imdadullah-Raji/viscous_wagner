#!/usr/bin/env python3
"""pitch_impulse.py (2026-12-31): impulse split of the pitch-rate kernel B by region, Re 200/300/400.
Question (user): which vorticity causes B's deficit against inviscid theory / the 3/4-chord rule?

Plate-normal force of the pitching plate from the vortical impulse, linearised in theta (rho = U = c = 1):
  inertial positions of the rotating cells  x_in = x + theta y,  y_in = y - theta (x - 1/2)   (x, y = plate coordinates),
  N = n.F = d/dt int x_in omega - theta d/dt int y_in omega  =  d/dt int x omega'  +  thetadot int y omega   (+ O(theta^2)),
  so  C_n,pitch = 2 d/dt int (x-1) omega'_PS dA  +  2 thetadot int y omega_PS dA      (omega absolute; ' = minus own base).
The second term is the ROTATION of the existing (base) vorticity with the plate: vorticity attached to the plate at height y
moves in x by theta*y.  The plunge twin (plate frame translating in y) has only the first term: C_n,plunge = 2 d/dt int (x-1) omega'_HS.
Pitch-rate kernel (plate-normal; equals the wind-axis B to the drag-tilt order, which cancels between the twins):
  B = (C_n,PS - C_n,HS)/thetadot0 = 2 d/dt int (x-1) (omega'_PS - omega'_HS) dA / thetadot0     ["transport/generation" term T]
                                  + 2 (thetadot/thetadot0) int y omega_PS dA                       ["rotation" term Rot]
Robust part: the region AHEAD of the trailing edge, -0.5 <= x <= 1, |y| <= 1 (its T and Rot change by < 0.002 for |y| <= 0.5..3.9,
x_in = -0.5..-1.9; the TE-origin weight (x-1) kills the flux through x = 1).  Behind the TE the plate-coordinate terms are NOT usable:
the old base wake does not rotate with the plate, appears counter-rotated, and T_wake + Rot_wake swing by O(1) with the box
(x_out = 1.5..7.9 tested at Re 200).  So the wake side is taken as the remainder  Shed = B_load - (T + Rot)_{x<=1}
(B_load from the wall pressure, pitch_te.py): everything carried by vorticity behind the trailing edge.
Inviscid reference (3/4-chord rule on Wagner, wagner_split.py): T_inv = 0.25 * 2B_inv(plunge), Shed_inv = 0.25 * 2W_inv, Rot_inv = 0.
Moments: exact discrete Stokes form of decomp.py (stokes_ops) on D in plate axes; int y omega from cell circulation x y_c.
Regions (plate coordinates): LE x < 0.1 (incl. upstream), plate 0.1-0.9, TE 0.9-1, wake 1-2; each also split into the
near-wall layer |y| < 0.02 and the outer part.
Output pitch_impulse_re{r}.npz, printed table (pitch_impulse.out)."""
import os, sys, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fluidfoam import readvector
from foammesh import Mesh2D
from cs_common import *
from decomp import stokes_ops, d1, BOX
from pitch_vort import theta, thetadot, PS, THD0
from wagner_split import split as wsplit
REG = {'LE x<0.1': (-0.5, 0.1), 'plate 0.1-0.9': (0.1, 0.9), 'TE 0.9-1': (0.9, 1.0)}
YL = 0.02

def run(r):
    z = np.load(f'{HERE}/cache_re{r}.npz'); t = z['t']; dt = t[1] - t[0]; u = age(t)
    M = Mesh2D(PS[r]); Gu, Gv, Mu, Mv = stokes_ops(M); X, Y, a = M.C[:, 0], M.C[:, 1], M.area
    assert np.allclose(M.C, z['C'])
    box = (X >= BOX['x_in']) & (X <= BOX['x_out']) & (abs(Y) <= BOX['Y'])
    masks = {}
    for k, (x0, x1) in REG.items():
        m = box & (X >= x0) & ((X < x1) if x1 < 1 else (X <= x1))
        masks[k] = m; masks[k + ' wall'] = m & (abs(Y) < YL); masks[k + ' outer'] = m & (abs(Y) >= YL)
    rd = lambda d: np.array(readvector(PS[r], d, 'U', verbose=False))[:2].T
    def Up(d, th):
        U = rd(d); c, s_ = math.cos(th), math.sin(th)
        return np.column_stack([U[:, 0] * c - U[:, 1] * s_, U[:, 0] * s_ + U[:, 1] * c])
    Ub_p = Up('0.1', 0.0); Ub_h = z['U'][0].astype(np.float64)
    nt = len(t); Mp = np.zeros((nt, M.nc)); Mh = np.zeros((nt, M.nc)); Yw = np.zeros((nt, M.nc))
    for k, tt in enumerate(t):
        Ut = Up(f'{tt:g}', float(theta(tt))); D = Ut - Ub_p
        Mp[k] = Mu @ D[:, 0] + Mv @ D[:, 1] - D[:, 1] * a                 # (x-1) omega'_PS per cell (Stokes)
        Dh = z['U'][k].astype(np.float64) - Ub_h
        Mh[k] = Mu @ Dh[:, 0] + Mv @ Dh[:, 1] - Dh[:, 1] * a               # (x-1) omega'_HS per cell
        Yw[k] = (Gu @ Ut[:, 0] + Gv @ Ut[:, 1]) * Y                      # y * circulation of the TOTAL pitch field
    thd = thetadot(t) / THD0
    o = dict(t=t, u=u, s=u / UMIN[r])
    for k, m in masks.items():
        o[f'T_{k}'] = 2 * d1((Mp[:, m] - Mh[:, m]).sum(1), dt) / THD0
        o[f'Rot_{k}'] = 2 * thd * Yw[:, m].sum(1)
    side = box & (X <= 1)
    o['T'] = 2 * d1((Mp[:, side] - Mh[:, side]).sum(1), dt) / THD0; o['Rot'] = 2 * thd * Yw[:, side].sum(1)
    o['Rot_base'] = 2 * Yw[0, side].sum()
    pt = np.load(f'{HERE}/pitch_te_re{r}.npz'); assert np.allclose(pt['t'], t); o['B_load'] = pt['B_load']
    o['Shed'] = o['B_load'] - o['T'] - o['Rot']
    Kinv, Binv, Winv = wsplit(np.maximum(u, 1e-6)); o['T_inv'], o['Shed_inv'], o['B_inv'] = 0.25 * Binv, 0.25 * Winv, 0.25 * Kinv
    np.savez(f'{HERE}/pitch_impulse_re{r}.npz', **o)
    print(f'\nRe {r}: rotation of the attached base vorticity, 2 int_(x<=1) y omega_base = {o["Rot_base"]:+.4f}'
          f'   (Blasius -4 int_0^1 delta* = {-4*1.7208*(2/3)/math.sqrt(r):+.4f})')
    print('   s    |  B     = T      + Rot    + Shed   | inviscid: B = T + Shed     | deficit B-B_inv = dT + Rot + dShed | T by region: LE<0.1 0.1-0.9 TE')
    for sv in (0.25, 0.5, 1, 1.5, 2, 3, 3.5):
        k = np.argmin(abs(o['s'] - sv))
        if u[k] > 0.47 or u[k] < 0.02: continue
        dT, dS = o['T'][k] - o['T_inv'][k], o['Shed'][k] - o['Shed_inv'][k]
        print(f'  {o["s"][k]:4.2f}  | {o["B_load"][k]:+.3f} = {o["T"][k]:+.3f} {o["Rot"][k]:+.3f} {o["Shed"][k]:+.3f} | '
              f'{o["B_inv"][k]:+.3f} = {o["T_inv"][k]:+.3f} {o["Shed_inv"][k]:+.3f} | {o["B_load"][k]-o["B_inv"][k]:+.3f} = {dT:+.3f} {o["Rot"][k]:+.3f} {dS:+.3f} | '
              + ' '.join(f'{o["T_" + q][k]:+.3f}' for q in REG))

if __name__ == '__main__':
    for r in map(int, sys.argv[1:] or ['200', '300', '400']): run(r)
