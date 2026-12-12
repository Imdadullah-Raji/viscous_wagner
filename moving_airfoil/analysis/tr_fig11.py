#!/usr/bin/env python3
"""Taha & Rezaei (2019) figure 11, extracted from the PDF's vector paths (page 20 -> svg -> analysis/tr_fig11/fig11_paths.npy),
split into the same thin-airfoil shapes as our own loading (2026-12-12).
Their case: plate pitching about the quarter chord, 3 deg, k = 1, at the instant alpha = 0, alpha_dot max; (a) R = 1e5 URANS,
(b) R = 1e4 laminar.  Curves: inviscid (red), their viscous theory (blue), their CFD (green circles).  x/b in [-0.9, 0.9].
Calibration from the grey grid lines (x/b = -0.8..0.8 step 0.2; y = -0.3..0.2 step 0.1).
Basis (x~ = x/b = cos vt, vt = 0 at the TE):  tan(vt/2) [LE, Kutta-satisfying], cot(vt/2) [TE, Kutta violation], sin(n vt).
Lift parts pi c_LE, pi c_TE, (pi/2) c_1 -- reported as fractions of the fitted total, since the curves' units are theirs.
Run: cd moving_airfoil && python3 analysis/tr_fig11.py
"""
import os, numpy as np, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); P = np.load(f'{H}/tr_fig11/fig11_paths.npy', allow_pickle=True).item()
RED, BLUE, GRN = 'rgb(100%,0%,0%)', 'rgb(0%,0%,100%)', 'rgb(0.392151%,100%,0%)'
panels = {'a: R=1e5 (URANS)': (110.33, 237.04), 'b: R=1e4 (laminar)': (301.25, 427.96)}
def X(px, x0, x1): return -0.8 + 1.6 * (px - x0) / (x1 - x0)
def Y(py): return -0.3 + 0.5 * (178.6 - py) / (178.6 - 85.0)
data = {}
for name, (x0, x1) in panels.items():
    inside = lambda L: (L[:, 0].min() > x0 - 10) and (L[:, 0].max() < x1 + 10)
    red = [L for L in P[RED] if len(L) > 10 and inside(L)][0]; blue = [L for L in P[BLUE] if len(L) > 10 and inside(L)][0]
    g = np.array([L.mean(0) for L in P[GRN] if inside(L)])
    g = g[~((g[:, 1] > 125) & (g[:, 0] < x0 + 20))] if name.startswith('a') else g          # drop the legend marker
    data[name] = {k: np.column_stack([X(v[:, 0], x0, x1), Y(v[:, 1])]) for k, v in (('inviscid', red), ('viscous theory', blue), ('CFD', g))}
    for k in data[name]: data[name][k] = data[name][k][np.argsort(data[name][k][:, 0])]
def fit(xt, y, lo=-0.9, hi=0.9, nmax=4):
    m = (xt >= lo) & (xt <= hi); vt = np.arccos(np.clip(xt[m], -1, 1))
    A = np.column_stack([np.tan(vt / 2), 1 / np.tan(vt / 2)] + [np.sin(n * vt) for n in range(1, nmax + 1)])
    c = np.linalg.lstsq(A, y[m], rcond=None)[0]; parts = np.array([math.pi * c[0], math.pi * c[1], math.pi / 2 * c[2]])
    return parts, np.sqrt(np.mean((A @ c - y[m])**2)) / np.sqrt(np.mean(y[m]**2))
print(f"{'panel':20s} {'curve':15s} {'n':>4} | shares of fitted lift:  {'LE':>6} {'TE (Kutta viol.)':>16} {'sin':>6} | rel. rms | TE share, window |x/b|<=0.8 / 0.7")
for name, D in data.items():
    for k, v in D.items():
        (p, r) = fit(v[:, 0], v[:, 1]); tot = p.sum()
        p8, _ = fit(v[:, 0], v[:, 1], -0.8, 0.8); p7, _ = fit(v[:, 0], v[:, 1], -0.7, 0.7)
        print(f"{name:20s} {k:15s} {len(v):4d} | {'':22s} {p[0]/tot:+6.2f} {p[1]/tot:+16.2f} {p[2]/tot:+6.2f} | {r:8.4f} | {p8[1]/p8.sum():+.2f} / {p7[1]/p7.sum():+.2f}")
fig, ax = plt.subplots(1, 2, figsize=(9, 3))
for a, (name, D) in zip(ax, data.items()):
    a.plot(*D['inviscid'].T, 'r:', label='inviscid'); a.plot(*D['viscous theory'].T, 'b-', label='T&R viscous theory'); a.plot(*D['CFD'].T, 'go', ms=3, mfc='none', label='T&R CFD')
    a.set_title(name, fontsize=8); a.set_xlabel('x/b'); a.set_ylim(-0.3, 0.25)
ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(f'{H}/figs/tr_fig11_extracted.png', dpi=130)
np.savez(f'{H}/tr_fig11/fig11_data.npz', **{f"{n[0]}_{k.replace(' ', '_')}": v for n, D in data.items() for k, v in D.items()})
