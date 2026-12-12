#!/usr/bin/env python3
"""Figures for reports/early_time/early_time_note.tex (2026-12-12).
Run: cd moving_airfoil && PYTHONPATH=analysis python3 reports/early_time/make_figs_early.py
"""
import os, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(os.path.dirname(H)); OUT = os.path.join(H, 'figs')
plt.rcParams.update({'font.size': 9})
# ---- F1: the three shapes
x = np.linspace(1e-4, 1 - 1e-4, 2000)
fig, ax = plt.subplots(figsize=(6.2, 2.8))
ax.plot(x, np.sqrt((1 - x) / x), c='C0', label='leading-edge shape  $\\sqrt{(1-x)/x}$  (Kutta satisfied)')
ax.plot(x, np.sqrt(x / (1 - x)), c='C3', label='trailing-edge shape  $\\sqrt{x/(1-x)}$  (Kutta violated)')
ax.plot(x, 2 * np.sqrt(x * (1 - x)), c='C2', label='"bump" shape  $2\\sqrt{x(1-x)}$  (zero at both edges)')
ax.set_ylim(0, 4); ax.set_xlim(0, 1); ax.set_xlabel('position along the chord, $x/c$ (leading edge at 0)'); ax.set_ylabel('pressure jump (arbitrary)')
ax.legend(fontsize=7, loc='upper center'); fig.tight_layout(); fig.savefig(f'{OUT}/f1_shapes.pdf')
# ---- F3: steady loading, Kutta-only fit vs fit forced to contain the T&R trailing-edge term
D = f'{R}/matrix/plunge_da0.5_Tp0.5/postProcessing/sides'
def side(t, n): a = np.loadtxt(f'{D}/{t}/{n}.xy'); i = np.argsort(a[:, 0]); return a[i, 0], a[i, 3]
xs, pu = side(40, 'upper'); _, pl = side(40, 'lower'); _, pu0 = side(0, 'upper'); _, pl0 = side(0, 'lower')
l = ((pu - pl) - (pu0 - pl0)) / math.radians(0.5)
m = (xs > 0.1) & (xs < 0.9); vt = np.arccos(2 * xs - 1)
B = lambda v: np.column_stack([np.tan(v / 2)] + [np.sin(n * v) for n in range(1, 5)])
ck = np.linalg.lstsq(B(vt[m]), l[m], rcond=None)[0]; fk = B(vt) @ ck
kap = 0.2146; y = l + kap / np.tan(vt / 2); cf = np.linalg.lstsq(B(vt[m]), y[m], rcond=None)[0]; ff = B(vt) @ cf - kap / np.tan(vt / 2)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.0))
ax[0].plot(xs, l, 'k', lw=1.6, label='CFD, steady, Re 500')
ax[0].plot(xs, fk, '--', c='C0', label='best fit WITHOUT a trailing-edge term')
ax[0].plot(xs, ff, ':', c='C3', lw=1.5, label='best fit WITH the Taha-Rezaei term')
ax[0].set_ylim(0, 12); ax[0].set_xlabel('$x/c$'); ax[0].set_ylabel('pressure jump per radian'); ax[0].legend(fontsize=7)
for a in ax: a.axvspan(0, 0.1, color='0.9'); a.axvspan(0.9, 1, color='0.9')
ax[1].plot(xs[m], (fk - l)[m], '--', c='C0', label='without trailing-edge term')
ax[1].plot(xs[m], (ff - l)[m], ':', c='C3', lw=1.5, label='with Taha-Rezaei term')
ax[1].axhline(0, c='0.6', lw=0.5); ax[1].set_xlim(0, 1); ax[1].set_xlabel('$x/c$'); ax[1].set_ylabel('fit minus CFD'); ax[1].legend(fontsize=7)
fig.tight_layout(); fig.savefig(f'{OUT}/f3_steady.pdf')
print(f"steady: rms misfit without TE term {np.sqrt(np.mean((fk-l)[m]**2)):.4f}, with T&R term {np.sqrt(np.mean((ff-l)[m]**2)):.4f}")
# ---- F4: the three terms in time, plunge and pitch-specific (from analysis/early_decomp.py)
import sys; g = {'__file__': f'{R}/analysis/early_decomp.py'}
src = open(f'{R}/analysis/early_decomp.py').read().split('# ---------------- figure')[0].replace("print('\\n'.join(out))", '')
exec(src, g)
meas, TH, u = g['meas'], g['TH'], g['u']
fig, ax = plt.subplots(2, 3, figsize=(10, 5.2), sharex=True)
names = ['leading-edge term', 'trailing-edge term (Kutta violation)', '"bump" term']
for r, kind in enumerate(('plunge', 'pitch')):
    M = meas[kind]; U_ = np.array([q[0] for q in M])
    for j in range(3):
        a = ax[r, j]; mid = np.array([q[1][j] for q in M]); lo = np.array([q[2][j] for q in M]); hi = np.array([q[3][j] for q in M])
        a.fill_between(U_, lo, hi, color='0.85'); a.plot(U_, mid, 'o-', c='k', ms=3, lw=1.2, label='CFD')
        a.plot(u, TH[(kind, 'inviscid')][j], '-', c='C0', lw=1, label='inviscid theory')
        a.plot(u, TH[(kind, 'T&R kappa_s=0.215')][j], '--', c='C3', lw=1, label='Taha & Rezaei')
        a.axhline(0, c='0.6', lw=0.5); a.set_title(('plunge: ' if r == 0 else 'pitch only: ') + names[j], fontsize=8)
    ax[r, 1].set_ylim(-1.0, 0.2)
ax[0, 0].legend(fontsize=7); [a.set_xlabel('time since the motion started, $u$') for a in ax[1]]
ax[0, 0].set_ylabel('lift carried by the term'); ax[1, 0].set_ylabel('lift carried by the term')
fig.tight_layout(); fig.savefig(f'{OUT}/f4_terms.pdf')
