#!/usr/bin/env python3
"""Figure for deconv5_re400.py (copy of re1000/analysis/fig_deconv_5run.py, 2026-12-18): kernel, lambda selection (leave-one-run-out), blind prediction of HR0.5."""
import numpy as np, math, os, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../analysis'))
from wagner_exact import wagner_c
z = np.load(os.path.join(HERE, 'deconv_5run/fit.npz')); z2 = np.load(os.path.join(HERE, '../../re1000/analysis/deconv_5run/fit.npz'))
hs = np.load(os.path.join(HERE, 'early_A_re400.npz'))['Re400']
r5 = np.loadtxt(os.path.join(HERE, '../../analysis/deconv/A.dat'))
B, O, GR, INK, INK2 = '#257de0', '#f47230', '#8a8a8a', '#1f1f1f', '#6b6b6b'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#bdbdbd', 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': '#ececec', 'grid.linewidth': 0.6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
u = z['nodes']; m = u > 0; uw = np.geomspace(1e-3, 40, 400)
fig, ax = plt.subplots(2, 2, figsize=(10, 7.2), constrained_layout=True)
a = ax[0, 0]
a.fill_between(u[m], np.minimum(z['lo'], z['hi'])[m], np.maximum(z['lo'], z['hi'])[m], color=B, alpha=0.15, lw=0,
               label='Re 400, λ ×1e-2 … ×1e5')
a.plot(u[m], z['Ac'][m], color=B, lw=2, label='Re 400 (5 ramps)')
k_ = (hs[:, 0] > 4e-3) & (hs[:, 0] < 0.45)
a.plot(hs[k_, 0], hs[k_, 1], color=INK, lw=1.2, ls=':', label='Re 400 rate step HS0.01 (direct reading)')
a.plot(z2['nodes'][1:], z2['Ac'][1:], color=O, lw=2, label='Re 1000 (5 ramps)')
z1 = np.load(os.path.join(HERE, '../../re100/analysis/deconv_5run/fit.npz')); a.plot(z1['nodes'][1:], z1['Ac'][1:], color='#2a9d6f', lw=1.5, label='Re 100 (5 ramps)')
a.plot(uw, wagner_c(uw), color=GR, lw=1.5, ls='--', label='2π × exact Wagner')
a.set_xscale('log'); a.set_xlim(2e-3, 40); a.set_ylim(0, 10)
a.set_xlabel('u  (chords travelled)'); a.set_ylabel('A_c(u)  [per rad]'); a.set_title('(a) circulatory indicial lift A_c', loc='left')
a.axvspan(2e-3, 0.05, color='#f4f4f4', zorder=0); a.text(2.3e-3, 0.25, 'u < 0.05: split m / A_c\nnot resolved', fontsize=7.5, color=INK2, va='bottom')
a.legend(loc='upper right', fontsize=7.5)
a = ax[0, 1]; L = z['loo']; lam = float(z['lam'])
a.plot(L[:, 0], L[:, 1], color=B, lw=2, marker='o', ms=4, label='mean leave-one-out error (4 runs)')
a.axhline(1.1 * L[:, 1].min(), color=GR, lw=1, ls=':', label='minimum + 10 %')
a.plot([lam], [L[np.argmin(abs(L[:, 0] - lam)), 1]], 'o', ms=10, mfc='none', mec=O, mew=2, label=f'chosen λ = {lam:.1e}')
a.set_xscale('log'); a.set_yscale('log'); a.set_xlabel('λ'); a.set_ylabel('rel rms misfit of the left-out ramp')
a.set_title('(b) choosing λ without HR0.5', loc='left'); a.legend(loc='upper left', fontsize=8)
t = z['trow']; y = z['y_0.5']; p = z['blind_05']; pk = np.abs(y).max()
a = ax[1, 0]; k = t < 3
a.plot(t[k], y[k], color=O, lw=2, label='HR0.5 CFD'); a.plot(t[k], p[k], color=INK, lw=1, ls='--', label='predicted (4-ramp kernel)')
a.set_xlim(0, 3); a.set_xlabel('t  (c/U)'); a.set_ylabel('C_L (wind axes)')
a.set_title('(c) blind prediction of HR0.5', loc='left'); a.legend(loc='lower right', fontsize=8)
a = ax[1, 1]; k = t > 0.1
a.plot(t[k], (p[k] - y[k]) / pk, color=O, lw=1.2, label='HR0.5, 4-ramp kernel')
a.set_xscale('log'); a.set_xlim(0.1, 40); a.axhline(0, color='#bdbdbd', lw=0.8)
a.set_xlabel('t  (c/U)'); a.set_ylabel('(predicted − CFD) / peak'); a.set_title('(d) blind prediction error', loc='left')
a.legend(loc='lower right', fontsize=8)
fig.suptitle(f'Re 400 plunge kernel from five ramps (λ = {lam:.1e} by leave-one-run-out; HR0.5 held out)', fontsize=10, color=INK)
fig.savefig(os.path.join(HERE, 'deconv_5run/deconv_5run.png'), dpi=150)
