#!/usr/bin/env python3
"""pitch_te.py (2026-12-31): trailing-edge singularity strength C_TE of the mid-chord pitch kernel B, Re 200/300/400.

Data: dense reconstructed fields (every 0.0025, t = 0.1..0.6) of the pitch rate step PS0.01-x50 (moving mesh, plate rotates
rigidly about x = 0.5) and of its plunge twin HS0.01 (plate frame), same mesh per Re, same tau = 0.01, same t0, Tr.
Wall pressure: owner-cell value of each plate face (side from the owner-cell centre, y > 0 = upper; the patch names
plate_upper/plate_lower are the other way round in these meshes) (p is zeroGradient on the plate, so this is the face
value; it equals postProcessing/surfaces 'p' as a multiset, checked below).  Side is fixed by the patch, not by a pressure rule.
Jump (normal-force coefficient density, plate axes; rho = U = c = 1):  J(x,t) = 2 (p_lower - p_upper).
  plunge step load     l_h(x,u)  = dJ_HS/dt / wdot0                    (as decomp.py; validates against te.out)
  pitch-rate load      l_B(x,u)  = (J_PS - J_HS) / thetadot0          (no time derivative: B is the lift per unit
                                                                          thetadot step, exactly as B was extracted from forces)
  pitch step load      l_th(x,u) = dJ_PS/dt / thetadot0  = l_h + d l_B/du
  C_TE = mean of l sqrt(1-x) over 3e-5 <= 1-x <= 3e-4 (also the two wider bands of fig_te.py).
3/4-chord rule reference: l_B = (b/2) l_h with b/2 = 0.25, so C_TE,B(rule) = 0.25 C_TE,h.  Inviscid: C_TE = 0 for every part.
Output: pitch_te_re{r}.npz, pitch_te.out (printed)."""
import os, sys, math, glob, numpy as np
from scipy.signal import savgol_filter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foammesh import Mesh2D, read_list
from cs_common import *
DA = math.radians(0.5); THD0 = DA / TR                     # thetadot0 of the pitch rate step
CASES = {r: (f'{MA}/re{r}/HS0.01', f'{MA}/re{r}/results_B/PS0.01-x50') for r in (200, 300, 400)}
BANDS = ((3e-5, 3e-4), (1e-4, 1e-3), (3e-4, 3e-3)); WIN = 9
def d1(f, dt): return savgol_filter(f, WIN, 3, deriv=1, delta=dt, axis=0)

def plate(case):
    M = Mesh2D(case); fu = np.arange(*(lambda s, n: (s, s + n))(*M.bnd['plate_upper']))
    fl = np.arange(*(lambda s, n: (s, s + n))(*M.bnd['plate_lower']))
    if (M.C[M.own[fu], 1] < 0).all() and (M.C[M.own[fl], 1] > 0).all(): fu, fl = fl, fu   # patch names are swapped in these meshes
    assert (M.C[M.own[fu], 1] > 0).all() and (M.C[M.own[fl], 1] < 0).all()     # side by owner-cell geometry (theta = 0 mesh)
    xu = M.face_centres(fu)[:, 0]; xl = M.face_centres(fl)[:, 0]; ou, ol = np.argsort(xu), np.argsort(xl)
    assert np.allclose(xu[ou], xl[ol], atol=1e-9)
    return xu[ou], M.own[fu][ou], M.own[fl][ol]

def times(case):
    return np.array(sorted(float(d) for d in os.listdir(case) if d.replace('.', '').isdigit() and 0.1 - 1e-9 <= float(d) <= 0.6 + 1e-9))

def jump(case, cu, cl, t):
    J = np.empty((len(t), len(cu)))
    for k, tt in enumerate(t):
        p = read_list(f'{case}/{tt:g}/p', '<f8'); J[k] = 2 * (p[cl] - p[cu])
    return J

def check_surfaces(case, cu, cl, tt):
    p = read_list(f'{case}/{tt:g}/p', '<f8'); s = np.loadtxt(f'{case}/postProcessing/surfaces/{tt:g}/airfoil.xy')[:, 4]
    return np.abs(np.sort(np.concatenate([p[cu], p[cl]])) - np.sort(s)).max()

def cte(ell, xf, band):
    e = 1 - xf; m = (e >= band[0]) & (e <= band[1]); return (ell[:, m] * np.sqrt(e[m])).mean(1)

def zeros(u, C, ok):
    i = np.nonzero(ok[:-1] & ok[1:] & (np.sign(C[:-1]) != np.sign(C[1:])))[0]
    return [u[j] - C[j] * (u[j + 1] - u[j]) / (C[j + 1] - C[j]) for j in i]

if __name__ == '__main__':
    for r, (hs, ps) in CASES.items():
        xh, cuh, clh = plate(hs); xp, cup, clp = plate(ps); assert np.allclose(xh, xp, atol=1e-9)
        t = times(hs); assert np.allclose(t, times(ps)) and len(t) == 201
        print(f'Re {r}: {len(xh)} face pairs; owner-cell p vs surfaces p at t = 0.3: HS {check_surfaces(hs, cuh, clh, 0.3):.1e}, '
              f'PS {check_surfaces(ps, cup, clp, 0.3):.1e}')
        e = np.zeros(len(xh) + 1)
        for k in range(len(xh)): e[k + 1] = 2 * xh[k] - e[k]
        dx = np.diff(e); assert abs(e[-1] - 1) < 1e-5
        Jh, Jp = jump(hs, cuh, clh, t), jump(ps, cup, clp, t); dt = t[1] - t[0]; u = age(t)
        o = dict(t=t, u=u, s=u / UMIN[r], umin=UMIN[r], xf=xh, dxf=dx,
                 ell_h=d1(Jh, dt) / WD0, ell_B=(Jp - Jh) / THD0, ell_th=d1(Jp, dt) / THD0)
        o['Kh_load'] = o['ell_h'] @ dx; o['B_load'] = o['ell_B'] @ dx; o['Kth_load'] = o['ell_th'] @ dx
        for b in BANDS:
            for k in ('h', 'B', 'th'): o[f'C_{k}_{b[0]:g}'] = cte(o[f'ell_{k}'], xh, b)
        np.savez(f'{HERE}/pitch_te_re{r}.npz', **o)
        ok = (u >= 0.02) & (u <= 0.47); okB = (u >= 0.005) & (u <= 0.495)
        for b in BANDS:
            Ch, CB, Ct = (o[f'C_{k}_{b[0]:g}'] for k in ('h', 'B', 'th'))
            print(f'  band {b}: plunge C_TE,h zero at s = {[round(z / UMIN[r], 3) for z in zeros(u, Ch, ok)]};  '
                  f'pitch-rate C_TE,B zero at s = {[round(z / UMIN[r], 3) for z in zeros(u, CB, okB)]};  '
                  f'pitch-step C_TE,th zero at s = {[round(z / UMIN[r], 3) for z in zeros(u, Ct, ok)]}')
        b = BANDS[0]; Ch, CB, Ct = (o[f'C_{k}_{b[0]:g}'] for k in ('h', 'B', 'th'))
        print('    s    |  C_TE,h  0.25*C_TE,h |  C_TE,B  |  C_TE,th |  B(load)')
        for sv in (0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 3.5):
            k = np.argmin(abs(o['s'] - sv))
            if u[k] > 0.495: continue
            print(f'   {o["s"][k]:5.2f} | {Ch[k]:+.4f}  {0.25 * Ch[k]:+.4f}    | {CB[k]:+.4f}  | {Ct[k]:+.4f}  | {o["B_load"][k]:+.4f}')
