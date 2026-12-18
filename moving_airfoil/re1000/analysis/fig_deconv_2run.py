#!/usr/bin/env python3
"""Figure for deconv_re1000.py (2-run first look): kernel vs Re 500 and exact Wagner, and the blind predictions."""
import numpy as np, math, os, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../analysis'))
from wagner_exact import wagner_c
z = np.load(os.path.join(HERE, 'deconv_2run/fit.npz')); r5 = np.loadtxt(os.path.join(HERE, '../../analysis/deconv/A.dat'))
B, O, GR, INK, INK2 = '#257de0', '#f47230', '#8a8a8a', '#1f1f1f', '#6b6b6b'
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#bdbdbd', 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': '#ececec', 'grid.linewidth': 0.6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False})
u = z['nodes']; m = u > 0
fig, ax = plt.subplots(2, 2, figsize=(10, 7.2), constrained_layout=True)
a = ax[0, 0]
a.fill_between(u[m], np.minimum(z['lo'], z['hi'])[m], np.maximum(z['lo'], z['hi'])[m], color=B, alpha=0.15, lw=0,
               label='Re 1000, λ ×1e-2 … ×1e5')
a.plot(u[m], z['Ac'][m], color=B, lw=2, label='Re 1000 (HR0.05 + HR1)')
a.plot(r5[1:, 0], r5[1:, 1], color=O, lw=2, label='Re 500 (5 ramps)')
uw = np.geomspace(1e-3, 40, 400); a.plot(uw, wagner_c(uw), color=GR, lw=1.5, ls='--', label='2π × exact Wagner')
a.set_xscale('log'); a.set_xlim(2e-3, 40); a.set_ylim(0, 6.5)
a.set_xlabel('u  (chords travelled)'); a.set_ylabel('A_c(u)  [per rad]'); a.set_title('(a) circulatory indicial lift A_c', loc='left')
a.axvspan(2e-3, 0.05, color='#f4f4f4', zorder=0); a.text(2.3e-3, 6.15, 'u < 0.05: split m / A_c\nnot resolved', fontsize=7.5, color=INK2, va='top')
a.legend(loc='lower right', fontsize=8)
a = ax[0, 1]
a.plot(u[m], z['Ac'][m] / z['Ac'][-1], color=B, lw=2, label='Re 1000')
a.plot(r5[1:, 0], r5[1:, 1] / r5[-1, 1], color=O, lw=2, label='Re 500')
a.plot(uw, wagner_c(uw) / (2 * math.pi), color=GR, lw=1.5, ls='--', label='exact Wagner')
a.set_xscale('log'); a.set_xlim(0.05, 40); a.set_ylim(0.3, 1.02)
a.set_xlabel('u'); a.set_ylabel('A_c(u) / A_c(39.9)'); a.set_title('(b) shape: normalised by the final value', loc='left')
a.legend(loc='upper left', fontsize=8)
t = z['trow']
for T, col, ls in ((0.1, B, '-'), (0.5, O, '-')):
    k = z[f'mask_{T}'] & (t < 3)
    ax[1, 0].plot(t[k], z[f'y_{T}'][k], color=col, lw=2, label=f'HR{T:g} CFD')
    ax[1, 0].plot(t[k], z[f'fit_{T}'][k], color=INK, lw=1, ls='--', label=f'HR{T:g} predicted' if T == 0.1 else None)
    k = z[f'mask_{T}'] & (t > 0.1)
    pk = np.abs(z[f'y_{T}'][z[f'mask_{T}']]).max()
    ax[1, 1].plot(t[k], (z[f'fit_{T}'][k] - z[f'y_{T}'][k]) / pk, color=col, lw=1.2, label=f'HR{T:g}')
a = ax[1, 0]; a.set_xlim(0, 3); a.set_xlabel('t  (c/U)'); a.set_ylabel('C_L (wind axes)')
a.set_title('(c) blind prediction of the two unused ramps', loc='left'); a.legend(loc='upper right', fontsize=8)
a.text(0.98, 0.55, 'dashed: convolution of the\nRe 1000 kernel with each input', transform=a.transAxes, ha='right', fontsize=7.5, color=INK2)
a = ax[1, 1]; a.set_xscale('log'); a.set_xlim(0.1, 20); a.axhline(0, color='#bdbdbd', lw=0.8)
a.set_xlabel('t  (c/U)'); a.set_ylabel('(predicted − CFD) / peak'); a.set_title('(d) blind prediction error', loc='left')
a.legend(loc='lower right', fontsize=8)
fig.suptitle('Re 1000 plunge kernel from two ramps (first look; λ = 1e-9 carried over from Re 500)', fontsize=10, color=INK)
fig.savefig(os.path.join(HERE, 'deconv_2run/deconv_2run.png'), dpi=150)
