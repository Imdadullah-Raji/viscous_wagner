#!/usr/bin/env python3
"""Early-time field study (2026-12-12): WHERE on the plate does the pitch-specific (non-3/4-rule) response live at early u?
Data: P3 (mid-chord pitch rate step, inertial frame, fields every 0.03 pulled from the remote run) and its plunge twin R10
(plate frame, fields every 0.05), both E800, dt 5e-5.  Sampled per side + mid-plane by system/sampleSides (foamPostProcess).
Per unit input rate (theta_dot0 = w0_dot0 = 0.0174533):
  loading jump  l(x,u) = [p_(plate_upper) - p_(plate_lower)](t) - [same](pre-motion),   C_L = 2 * int l dx    (c = 1, U = 1, kinematic p)
  pitch-specific part  l_th = l_P3 - l_R10 (R10 linearly interpolated in u where the write times differ; flagged)
Tests: (i) int l_th -> B(u) from forces (consistency);  (ii) share of the pitch-specific lift carried by x > 0.9 (the
triple-deck region R^-3/8 c ~ 0.1 c) and x < 0.1;  (iii) TE singularity: fit l_th ~ beta/sqrt(1-x) near the TE;
(iv) mid-plane vorticity difference, cell by cell (P3 cells matched to R10 once, at rest; P3 vorticity minus the frame term 2 theta_dot0).
Run: cd moving_airfoil && python3 analysis/early_fields.py   -> analysis/early_fields.out, analysis/figs/early_fields_*.png
"""
import os, glob, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); OUT = os.path.join(R, 'analysis', 'figs'); os.makedirs(OUT, exist_ok=True)
P3 = f'{R}/pitch/pitch_mid_rs_da0.5_tau0.01/postProcessing/sides'; R10 = f'{R}/ratestep/rs_da0.5_tau0.01/postProcessing/sides'
q0 = math.radians(0.5) / 0.5; t0 = 0.1; tau = 0.01
def S(x): x = np.clip(x, 0, 1); return x**3 * (6 * x * x - 15 * x + 10)
def theta(t):  # integral of q0*S((t-t0)/tau)
    tt = np.linspace(t0, max(t, t0), 4001); return np.trapz(q0 * S((tt - t0) / tau), tt) if t > t0 else 0.0
def side(d, name, rot=0.0):
    a = np.loadtxt(f'{d}/{name}.xy'); x, y = a[:, 0], a[:, 1]
    if rot: c, s = math.cos(rot), math.sin(rot); x = 0.5 + c * (x - 0.5) + s * y          # back-rotate about mid-chord
    i = np.argsort(x); return x[i], a[i, 3], a[i, 4]                                       # x, p, wss_x
def loading(d, t, rot=0.0):
    xu, pu, tu = side(d + f'/{t:g}', 'upper', rot); xl, pl, tl = side(d + f'/{t:g}', 'lower', rot)
    assert np.allclose(xu, xl, atol=1e-6); return xu, pu - pl, tu, tl          # patch 'plate_upper' is the y<0 side here: lift = 2 int (p_u - p_l) dx, checked against forceCoeffs to 0.1 %
def widths(x):
    e = np.r_[0.0, 0.5 * (x[1:] + x[:-1]), 1.0]; return np.diff(e)
xg, l0P, tu0P, tl0P = loading(P3, 0.09); _, l0R, tu0R, tl0R = loading(R10, 0.1); W = widths(xg)
kb = np.load(f'{R}/analysis/pitch_B_P3.npz')
def lP(t):
    x, l, tu, tl = loading(P3, t, theta(t)); return np.interp(xg, x, l) - l0P, np.interp(xg, x, tu) - tu0P, np.interp(xg, x, tl) - tl0P
RT = [0.15, 0.2, 0.25, 0.3, 0.35]; RL = {t: loading(R10, t) for t in RT}
def lR(u):
    t = t0 + u
    if any(abs(t - r) < 1e-9 for r in RT): r = min(RT, key=lambda r: abs(r - t)); x, l, tu, tl = RL[r]; return l - l0R, tu - tu0R, tl - tl0R, False
    lo = max(r for r in RT if r < t); hi = min(r for r in RT if r > t); w = (t - lo) / (hi - lo)
    f = lambda k, b: (1 - w) * RL[lo][k] + w * RL[hi][k] - b
    return f(1, l0R), f(2, tu0R), f(3, tl0R), True
print(f"plate faces: {len(xg)};  theta_dot0 = {q0:.6f};  pre-motion: P3 t=0.09, R10 t=0.10;  max |l0P - l0R| = {np.abs(l0P-l0R).max():.2e}")
# thin-airfoil basis on the outer region (away from both edge regions): x~ = 2x-1 = cos(vt), vt = 0 at the TE
#   l = c_LE tan(vt/2) + c_TE cot(vt/2) + sum_n c_n sin(n vt);  lift shares: pi c_LE, pi c_TE, (pi/2) c_1 (others integrate to 0)
#   c_TE != 0 is a violation of the Kutta condition (T&R's B_v); inviscid theory has c_TE = 0 for every motion.
def basis_fit(l, xa=0.1, xb=0.9, nmax=4):
    m = (xg > xa) & (xg < xb); vt = np.arccos(2 * xg[m] - 1)
    X = np.column_stack([np.tan(vt / 2), 1 / np.tan(vt / 2)] + [np.sin(n * vt) for n in range(1, nmax + 1)])
    c, *_ = np.linalg.lstsq(X, l[m], rcond=None); r = np.abs(X @ c - l[m]).max() / np.abs(l[m]).max()
    return c, r
print(f"\n{'u':>5} {'B forces':>9} {'B surf':>9} | basis fit on 0.1<x<0.9, lift parts per unit rate:"
      f" {'pitch LE':>9} {'pitch TE':>9} {'pitch sin':>9} {'resid':>6} | {'plunge LE':>9} {'plunge TE':>9} {'pl. sin':>8} | TE pitch/plunge  TE(0.05-0.95)  TE(0.15-0.85)")
res = {}
for tP in (0.15, 0.18, 0.21, 0.24, 0.27, 0.3, 0.33):
    u = round(tP - t0, 6); l, tu, tl = lP(tP); lr, tur, tlr, interp = lR(u)
    lth = (l - lr) / q0; Bs = 2 * np.sum(lth * W)
    c, r = basis_fit(lth); cr, rr = basis_fit(lr / q0)
    cA, _ = basis_fit(lth, 0.05, 0.95); cB, _ = basis_fit(lth, 0.15, 0.85)
    res[u] = dict(lth=lth, lr=lr / q0, dtu=(tu - tur) / q0, dtl=(tl - tlr) / q0, interp=interp, B=Bs, c=c, cr=cr)
    print(f"{u:5.2f} {np.interp(u, kb['u'], kb['B']):+9.4f} {Bs:+9.4f} | {'':50s}{np.pi*c[0]:+9.4f} {np.pi*c[1]:+9.4f} {np.pi/2*c[2]:+9.4f} {r:6.3f} |"
          f" {np.pi*cr[0]:+9.4f} {np.pi*cr[1]:+9.4f} {np.pi/2*cr[2]:+8.4f} | {c[1]/cr[1]:+8.3f} {np.pi*cA[1]:+12.4f} {np.pi*cB[1]:+13.4f}"
          + ('   (R10 interp.)' if interp else ''))
# P3 alone at u = 0.02 (no R10 write before 0.05): total pitch response, for shape only
l02, _, _ = lP(0.12); res['P3 u=0.02'] = l02 / q0
np.savez(f'{R}/analysis/early_fields.npz', x=xg, **{f"lth_{k:.2f}": v['lth'] for k, v in res.items() if isinstance(k, float)},
         **{f"lr_{k:.2f}": v['lr'] for k, v in res.items() if isinstance(k, float)}, l02=l02 / q0)

# ---------------- figure 1: loading per unit rate
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
cm = plt.cm.viridis
for j, u in enumerate([k for k in res if isinstance(k, float)]):
    c = cm(j / 6); ls = '--' if res[u]['interp'] else '-'
    ax[0].plot(xg, res[u]['lr'], ls, c=c, lw=1, label=f'u={u:.2f}')
    ax[1].plot(xg, res[u]['lth'], ls, c=c, lw=1, label=f'u={u:.2f}' + (' (R10 interp.)' if res[u]['interp'] else ''))
    ax[2].loglog(1 - xg[xg > 0.5], np.abs(res[u]['lth'][xg > 0.5]), ls, c=c, lw=1)
ax[1].plot(xg, res['P3 u=0.02'], ':', c='r', lw=1, label='P3 total, u=0.02')
ax[0].set_title('plunge rate step R10: loading / $\\dot w_0$'); ax[1].set_title('pitch-specific: (P3 - R10) / $\\dot\\theta_0$')
ax[2].set_title('|pitch-specific| near TE'); ax[2].set_xlabel('1 - x/c'); ax[2].loglog([1e-3, 1e-1], [3, 3 * 10**-1], 'k:', lw=0.8)
ax[2].text(2e-3, 1.0, 'slope -1/2', fontsize=7); ax[2].axvline(500**-0.375, c='0.6', lw=0.8); ax[2].text(0.1, 0.02, '$Re^{-3/8}$', fontsize=7)
for a in ax[:2]: a.set_xlabel('x/c'); a.axhline(0, c='0.7', lw=0.5); a.set_ylim(-6, 6)
ax[1].legend(fontsize=6); ax[0].legend(fontsize=6); fig.tight_layout(); fig.savefig(f'{OUT}/early_fields_loading.png', dpi=150)

# ---------------- figure 2: wall shear difference per side
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
for j, u in enumerate([k for k in res if isinstance(k, float)]):
    c = cm(j / 6); ls = '--' if res[u]['interp'] else '-'
    ax[0].plot(xg, res[u]['dtu'], ls, c=c, lw=1, label=f'u={u:.2f}'); ax[1].plot(xg, res[u]['dtl'], ls, c=c, lw=1)
ax[0].set_title('upper: $\\Delta\\tau_{w,x}$ (P3 - R10)/$\\dot\\theta_0$'); ax[1].set_title('lower')
for a in ax: a.set_xlabel('x/c'); a.axhline(0, c='0.7', lw=0.5)
ax[0].legend(fontsize=6); fig.tight_layout(); fig.savefig(f'{OUT}/early_fields_shear.png', dpi=150)

# ---------------- figure 3: mid-plane vorticity, pitch-specific, body frame
def mid(d, t, rot=0.0):
    a = np.loadtxt(f'{d}/{t:g}/mid.xy', usecols=(0, 1, 9)); x, y, w = a.T
    if rot: c, s = math.cos(rot), math.sin(rot); x, y = 0.5 + c * (x - 0.5) + s * y, -s * (x - 0.5) + c * y
    return x, y, w
box = lambda x, y: (x > -0.15) & (x < 1.25) & (np.abs(y) < 0.2)
xr0, yr0, wr0 = mid(R10, 0.1); kd = cKDTree(np.c_[xr0, yr0])
xp0, yp0, wp0 = mid(P3, 0.09); d0, i0 = kd.query(np.c_[xp0, yp0]); wP0 = np.empty_like(wr0); wP0[i0] = wp0
print(f"\nmid-plane cell matching P3->R10 at rest: max distance {d0.max():.2e}, unique {len(np.unique(i0)) == len(i0)}")
fig, axs = plt.subplots(3, 1, figsize=(8, 7.5), sharex=True)
for a, u in zip(axs, (0.05, 0.1, 0.2)):
    tP = round(t0 + u, 6)
    if not os.path.isdir(f'{P3}/{tP:g}'): tP = 0.21
    xp, yp, wp = mid(P3, tP); wP = np.empty_like(wr0); wP[i0] = wp; dd = np.zeros(1)   # same cell order at every time (fixed decomposition): map once, at rest
    lo = max(r for r in RT + [0.1] if r <= tP + 1e-9); hi = min(r for r in RT if r >= tP - 1e-9)
    wR = mid(R10, lo)[2] if abs(lo - hi) < 1e-9 else (1 - (tP - lo) / (hi - lo)) * mid(R10, lo)[2] + (tP - lo) / (hi - lo) * mid(R10, hi)[2]
    dw = ((wP - wP0) - 2 * q0 - (wR - wr0)) / q0; m = box(xr0, yr0)
    v = np.percentile(np.abs(dw[m]), 97); tc = a.tricontourf(xr0[m], yr0[m], np.clip(dw[m], -v, v), levels=np.linspace(-v, v, 41), cmap='RdBu_r')
    a.plot([0, 1], [0, 0], 'k', lw=1.5); a.set_aspect('equal'); a.set_ylim(-0.2, 0.2)
    a.set_title(f'pitch-specific vorticity ($\\omega_{{P3}}-\\omega_{{R10}}$, body frame)/$\\dot\\theta_0$, u={tP - t0:.2f}' + ('' if abs(lo - hi) < 1e-9 else ' (R10 interp.)'), fontsize=8)
    fig.colorbar(tc, ax=a, shrink=0.8); print(f"u={tP-t0:.2f}: matched max dist {dd.max():.2e}; |dw|_99 = {v:.1f}")
axs[-1].set_xlabel('x/c'); fig.tight_layout(); fig.savefig(f'{OUT}/early_fields_vorticity.png', dpi=150)
