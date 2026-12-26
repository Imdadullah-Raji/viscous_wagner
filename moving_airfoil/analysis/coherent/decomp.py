#!/usr/bin/env python3
"""decomp.py (2026-12-26): vorticity / load decomposition of the plunge kernel from HS0.01 (rate step), Re 200/300/400.

The run is a ramp in w (constant wdot0), so every step-problem quantity is (1/wdot0) d/dt of the ramp quantity, and the
step-problem lift is the kernel:  K_n(u) = (1/wdot0) dC_n/dt  (C_n = plate-normal force coefficient, forceCoeffs Cl).
Wind-axis kernel (the paper's K_h) = K_n + tilt, tilt = d/dt[(Cl cos th - Cd sin th)cos^2 th - Cl]/wdot0 ~ -C_D,base.

1. LOAD (origin-free, exact):  K_n = int_0^1 l(x,u) dx,  l = (2/wdot0) d/dt (p_lower - p_upper)  from postProcessing/surfaces
   (cell-value wall pressure; integrated Cl matches forceCoeffs to 0.3 %).  By Lighthill's relation this is also the first
   moment of the wall vorticity flux, i.e. the "wall generation" term of the original plan, resolved along the chord.
2. IMPULSE with trailing-edge origin:  C_n = 2 d/dt int (x - 1) omega' dA  (rho = U = c = 1), so
   K_n = 2B + 2W + R,   B = (1/wdot0) d2/dt2 int_{bound} (x-1) omega' dA,  W = same over the near wake,
   bound = cells with -0.5 <= x <= 1, |y| <= 1;  near wake = 1 < x <= 2, |y| <= 1;  R = K_n - 2B - 2W = everything outside
   the box (perturbed old wake beyond x = 2 and truncation).  The TE origin makes the bound/wake split continuous at
   shedding (vorticity crossing x = 1 carries zero weight); inviscid, 2W = 2 U Gamma_w exactly (wagner_split.py).
   Vorticity integrals use a discrete Stokes form from linearly interpolated face velocities of D = U - U_base (zero on the
   plate): per cell Gamma_c = sum_f (D_y S_x - D_x S_y),  m_c = sum_f (x_f - 1)(D_y S_x - D_x S_y) - D_y,c A_c, which
   telescope exactly over any set of cells (total Gamma = 0 to 1e-15).
   Sub-splits of B: upper (y > 0) / lower (y < 0) side;  LE strip x < 0.1 (incl. upstream) / 0.1-0.9 / TE strip 0.9-1.
3. Column vorticity of the step problem  gamma_s(x,u) = int Omega dy  (Omega = (1/wdot0) d omega'/dt) in x-bins, upper
   and lower halves separately (each cell's circulation spread over its x-extent): the viscous counterpart of the thin-airfoil bound + wake sheet.  The old-wake shift
   lobes are y-dipoles inside each half and drop out of these column sums.  Because the base flow is symmetric, Omega is
   mirror-symmetric in y: upper and lower halves agree within 5 %, so only their sum is used below.
4. SIGN SPLIT of the bound term from gamma_s on x <= 1:  negative / positive groups with strength G-, G+ and centroids X-, X+,
   2B = A1 + A2 + A3 + A4,  A1 = 2 dG-/du (X- - 1)  (negative vorticity building up ahead of the TE),
   A2 = 2 G- dX-/du  (negative group's centroid moving aft: transport, or new negative vorticity appearing further aft),
   A3 = 2 dG+/du (X+ - 1)  (positive vorticity near the TE growing / being released),  A4 = 2 G+ dX+/du.
   Wake: mean streamwise speed of the shed vorticity  U_w = W / Gamma_w (inviscid: U).
Time derivatives: Savitzky-Golay (window 9 = 0.02, cubic) on the 0.0025 snapshots; reported for u <= 0.47.
Output decomp_re{r}.npz and a printed table."""
import os, sys, glob, numpy as np, scipy.sparse as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import *
from foammesh import Mesh2D
from scipy.signal import savgol_filter
from wagner_split import split as wsplit

WIN, BOX = 9, dict(x_in=-0.5, x_out=2.0, Y=1.0)
XB = np.round(np.arange(-0.2, 2.0 + 1e-9, 0.005), 6)            # column-vorticity bin edges
LOADREG = {'LE 0-0.1': (0, 0.1), '0.1-0.5': (0.1, 0.5), '0.5-0.9': (0.5, 0.9), 'TE 0.9-1': (0.9, 1.0)}

def d1(f, dt, ax=0): return savgol_filter(f, WIN, 3, deriv=1, delta=dt, axis=ax)
def d2(f, dt, ax=0): return savgol_filter(f, WIN, 3, deriv=2, delta=dt, axis=ax)

def stokes_ops(Mh):
    P, nif, own, nei = Mh.P, Mh.nif, Mh.own, Mh.nei
    f = np.arange(nif); assert np.all(Mh.off[f + 1] - Mh.off[f] == 4)
    q = P[Mh.lab[Mh.off[f][:, None] + np.arange(4)]]
    S = (0.5 * np.cross(q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]))[:, :2] / np.ptp(P[:, 2]); Xf = q.mean(1)[:, :2]
    o = own[:nif]; d = Mh.C[nei] - Mh.C[o]; wo = ((Mh.C[nei] - Xf) * d).sum(1) / (d * d).sum(1); wn = 1 - wo
    rows, cols = np.r_[o, nei, o, nei], np.r_[o, o, nei, nei]
    def mat(c): return sp.csr_matrix((np.r_[wo * c, -wo * c, wn * c, -wn * c], (rows, cols)), shape=(Mh.nc, Mh.nc))
    lev = Xf[:, 0] - 1
    return mat(-S[:, 1]), mat(S[:, 0]), mat(-S[:, 1] * lev), mat(S[:, 0] * lev)

def cell_xrange(Mh):
    """x-extent of every cell from its front-face polygon (cells are prisms in z)."""
    s0, n = Mh.bnd['frontAndBack']; fb = np.arange(s0, s0 + n)
    zc = np.array([Mh.P[Mh.face_pts(f), 2].mean() for f in fb]); front = fb[zc < np.median(zc)]
    xa = np.full(Mh.nc, np.nan); xz = np.full(Mh.nc, np.nan)
    for f in front:
        x = Mh.P[Mh.face_pts(f), 0]; xa[Mh.own[f]] = x.min(); xz[Mh.own[f]] = x.max()
    return xa, xz

def spread_matrix(xa, xz, m, nc):
    """Sparse (nbins x ncells): each selected cell's value spread uniformly over its x-extent (no bin aliasing)."""
    h = XB[1] - XB[0]; rows, cols, vals = [], [], []
    for c in np.nonzero(m)[0]:
        k0 = max(int(np.floor((xa[c] - XB[0]) / h)), 0); k1 = min(int(np.ceil((xz[c] - XB[0]) / h)), len(XB) - 1)
        for k in range(k0, k1):
            ov = min(xz[c], XB[k + 1]) - max(xa[c], XB[k])
            if ov > 0: rows.append(k); cols.append(c); vals.append(ov / (xz[c] - xa[c]))
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(XB) - 1, nc))

def forces(r, t):
    fs = sorted(glob.glob(f'{CASE[r]}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
    A = np.vstack([np.loadtxt(f, comments='#')[:, :4] for f in fs]); A = A[np.argsort(A[:, 0], kind='stable')]
    _, i = np.unique(A[::-1, 0], return_index=True); A = A[::-1][i]
    th = np.arctan(w_of_t(A[:, 0])); Lw = (A[:, 3] * np.cos(th) - A[:, 2] * np.sin(th)) * np.cos(th)**2
    return np.interp(t, A[:, 0], A[:, 3]), np.interp(t, A[:, 0], Lw), float(np.interp(T0, A[:, 0], A[:, 2]))

def load(r, t):
    sd = f'{CASE[r]}/postProcessing/surfaces'; P = []; X0 = None
    for tt in t:
        a = np.loadtxt(f'{sd}/{tt:g}/airfoil.xy')
        if X0 is None: X0 = a[:, 0]
        assert np.array_equal(a[:, 0], X0); P.append(a[:, 4])
    P = np.array(P); o = np.argsort(X0, kind='stable'); xs = X0[o]; assert np.allclose(xs[0::2], xs[1::2])
    ia, ib = o[0::2], o[1::2]; xf = xs[0::2]
    dd = P[-1] - P[0]; up = np.where(dd[ia] < dd[ib], ia, ib); lo = np.where(dd[ia] < dd[ib], ib, ia)   # upper loses pressure
    e = np.zeros(len(xf) + 1)
    for k in range(len(xf)): e[k + 1] = 2 * xf[k] - e[k]
    assert abs(e[-1] - 1) < 1e-5
    return xf, np.diff(e), 2 * (P[:, lo] - P[:, up])             # local normal-force coefficient density (ramp)

def run(r):
    z = np.load(f'{HERE}/cache_re{r}.npz', mmap_mode='r'); t = z['t']; u = age(t); dt = t[1] - t[0]
    Mh = Mesh2D(CASE[r]); X, Y, a = Mh.C[:, 0], Mh.C[:, 1], Mh.area
    Gu, Gv, Mu, Mv = stokes_ops(Mh)
    D = z['U'].astype(np.float64) - z['Ub'][None]
    Gam = (Gu @ D[..., 0].T + Gv @ D[..., 1].T).T
    Mom = (Mu @ D[..., 0].T + Mv @ D[..., 1].T).T - D[..., 1] * a[None]
    assert abs(Gam[-1].sum()) < 1e-9
    box = (X >= BOX['x_in']) & (X <= BOX['x_out']) & (abs(Y) <= BOX['Y']); bnd = box & (X <= 1); wk = box & (X > 1)
    o = {'t': t, 'u': u, 's': u / UMIN[r], 'umin': UMIN[r]}
    # forces
    Cn, Cw, CD0 = forces(r, t); o['Kn'] = d1(Cn, dt) / WD0; o['Kh'] = d1(Cw, dt) / WD0; o['tilt'] = o['Kh'] - o['Kn']; o['CD0'] = CD0
    # impulse split
    parts = {'B': bnd, 'W': wk, 'B_up': bnd & (Y > 0), 'B_lo': bnd & (Y < 0),
             'B_LE': bnd & (X < 0.1), 'B_mid': bnd & (X >= 0.1) & (X < 0.9), 'B_TE': bnd & (X >= 0.9),
             'W_up': wk & (Y > 0), 'W_lo': wk & (Y < 0)}
    for k, m in parts.items():
        Mk = Mom[:, m].sum(1); o[f'M_{k}'] = Mk; o[f'K_{k}'] = 2 * d2(Mk, dt) / WD0       # contribution to K_n
    o['K_R'] = o['Kn'] - o['K_B'] - o['K_W']
    for k, m in (('b', bnd), ('w', wk), ('LE', bnd & (X < 0.1)), ('b_up', bnd & (Y > 0)), ('b_lo', bnd & (Y < 0))):
        Gk = Gam[:, m].sum(1); o[f'G_{k}'] = Gk; o[f'Gs_{k}'] = d1(Gk, dt) / WD0; o[f'dGs_{k}'] = d2(Gk, dt) / WD0
    Xw = Mom[:, wk].sum(1); o['Xw_s'] = np.where(abs(o['Gs_w']) > 1e-9, (d1(Xw, dt) / WD0) / o['Gs_w'], np.nan) + 1   # centroid of step wake
    # column vorticity (step problem), upper / lower halves inside |y| <= Y
    xa, xz = cell_xrange(Mh); okb = (xz > XB[0]) & (xa < XB[-1]) & (abs(Y) <= BOX['Y'])
    for k, m in (('up', okb & (Y > 0)), ('lo', okb & (Y < 0))):
        Sm = spread_matrix(xa, xz, m, Mh.nc)
        g = (Sm @ Gam.T).T / np.diff(XB)[None]                 # ramp column vorticity per unit x
        o[f'gam_{k}'] = d1(g, dt) / WD0; o[f'dgam_{k}'] = d2(g, dt) / WD0
    o['xb'] = 0.5 * (XB[1:] + XB[:-1])
    g = o['gam_up'] + o['gam_lo']; bb = o['xb'] <= 1; gb = g[:, bb]; xx = o['xb'][bb]; dxb = 0.005
    Gm = np.where(gb < 0, gb, 0).sum(1) * dxb; Gp = np.where(gb > 0, gb, 0).sum(1) * dxb
    Xm = (np.where(gb < 0, gb, 0) * xx).sum(1) * dxb / Gm; Xp = (np.where(gb > 0, gb, 0) * xx).sum(1) * dxb / np.where(Gp > 1e-12, Gp, np.nan)
    Du = lambda f: np.gradient(f, u)
    o.update(Gm=Gm, Gp=Gp, Xm=Xm, Xp=Xp, A1=2 * Du(Gm) * (Xm - 1), A2=2 * Gm * Du(Xm), A3=2 * Du(Gp) * (Xp - 1), A4=2 * Gp * Du(Xp),
             K_Bbins=2 * Du((gb * (xx - 1)).sum(1) * dxb), Uw=0.5 * o['K_W'] / o['Gs_w'])
    # load
    xf, dx, Ln = load(r, t); o['xf'], o['dxf'] = xf, dx; o['ell'] = d1(Ln, dt) / WD0      # (nt, nfaces) step load density
    o['K_load'] = o['ell'] @ dx
    for k, (x0, x1) in LOADREG.items(): o[f'L_{k}'] = o['ell'][:, (xf >= x0) & (xf < x1)] @ dx[(xf >= x0) & (xf < x1)]
    # inviscid reference on the same u
    uu = np.clip(u, 1e-6, None); o['Kinv'], o['Binv2'], o['Winv2'] = wsplit(uu)
    np.savez(f'{HERE}/decomp_re{r}.npz', **o)
    return o

if __name__ == '__main__':
    for r in (200, 300, 400):
        o = run(r); u = o['u']
        print(f'\nRe {r}  (u_min {UMIN[r]}, base C_D {o["CD0"]:.4f}, tilt term mean {np.nanmean(o["tilt"][20:-10]):+.4f})')
        print('    s     u  | K_h   K_n  K_load | 2B    2W   R    | 2B_up 2B_lo | A1    A2     A3     A4   | G-    X-    G+    X+   | inviscid K 2B 2W | Gw_s  U_w  | LE 0.1-.5 .5-.9 TE (load)')
        for sv in (0.25, 0.5, 0.75, 1, 1.5, 2, 3, 3.8):
            k = np.argmin(abs(o['s'] - sv))
            if u[k] > 0.47: continue
            g = lambda n: o[n][k]
            print(f'  {sv:4} {u[k]:.4f} | {g("Kh"):.3f} {g("Kn"):.3f} {g("K_load"):.3f} | {g("K_B"):.3f} {g("K_W"):.3f} {g("K_R"):+.3f} | '
                  f'{g("K_B_up"):.3f} {g("K_B_lo"):.3f} | {g("A1"):+.3f} {g("A2"):+.3f} {g("A3"):+.3f} {g("A4"):+.3f} | {g("Gm"):.3f} {g("Xm"):.3f} {g("Gp"):.3f} {g("Xp"):.3f} | '
                  f'{g("Kinv"):.3f} {g("Binv2"):.3f} {g("Winv2"):.3f} | {g("Gs_w"):.3f} {g("Uw"):.3f} | '
                  + ' '.join(f'{o["L_"+n][k]:+.3f}' for n in LOADREG))
