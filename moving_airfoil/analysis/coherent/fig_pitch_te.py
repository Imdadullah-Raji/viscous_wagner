#!/usr/bin/env python3
"""fig_pitch_te.py (2026-12-31): D6_pitchTE from pitch_te_re{r}.npz.
(a) trailing-edge singularity strength of the pitch-rate load, C_TE,B, against s = u/u_min; dashed: the 3/4-chord rule 0.25 C_TE,h.
(b) B (pressure-integrated) split as B = 0.25 K_h + deficit, where 0.25 K_h is the 3/4-chord rule applied to the viscous plunge
    kernel (both from the same wall-pressure data) and the deficit is everything else."""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import HERE
plt.rcParams.update({'font.size': 8.5, 'axes.titlesize': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
COL = {200: '#e56a5d', 300: '#cc4778', 400: '#ab2494'}; GRID = '#e6e6e6'
D = {r: np.load(f'{HERE}/pitch_te_re{r}.npz') for r in (200, 300, 400)}
fig, axs = plt.subplots(1, 2, figsize=(12, 4.4)); fig.subplots_adjust(left=0.07, right=0.97, top=0.9, bottom=0.12, wspace=0.25)
ax = axs[0]; ax.axhline(0, color='#bbbbbb', lw=0.6); ax.axvline(1, color='#999999', lw=0.6, ls=':')
for r, o in D.items():
    m = (o['u'] >= 0.02) & (o['u'] <= 0.47)
    ax.plot(o['s'][m], o['C_B_3e-05'][m], color=COL[r], lw=1.6, label=f'$C_{{TE,B}}$, Re {r}')
    ax.plot(o['s'][m], 0.25 * o['C_h_3e-05'][m], color=COL[r], lw=1.0, ls='--')
ax.plot([], [], color='#666666', lw=1.0, ls='--', label=r'$\frac{1}{4}C_{TE,h}$ ($\frac{3}{4}$-chord rule)')
ax.set_ylim(-0.03, 0.12); ax.set_xlabel('$s=u/u_{\\min}$'); ax.set_ylabel('trailing-edge singularity strength')
ax.legend(frameon=False, fontsize=7.5); ax.grid(color=GRID, lw=0.5)
ax.set_title('(a) pitch-rate load at the trailing edge follows the $\\frac{3}{4}$-chord rule', loc='left')
ax = axs[1]; ax.axhline(0, color='#bbbbbb', lw=0.6); ax.axvline(1, color='#999999', lw=0.6, ls=':')
for r, o in D.items():
    m = (o['u'] >= 0.02) & (o['u'] <= 0.47); q = 0.25 * o['Kh_load']
    ax.plot(o['s'][m], o['B_load'][m], color=COL[r], lw=1.8, label=f'$B$, Re {r}')
    ax.plot(o['s'][m], q[m], color=COL[r], lw=1.0, ls='--')
    ax.plot(o['s'][m], (o['B_load'] - q)[m], color=COL[r], lw=1.0, ls=':')
ax.plot([], [], color='#666666', lw=1.0, ls='--', label=r'$\frac{1}{4} K_h$ (rule part: has the dip)')
ax.plot([], [], color='#666666', lw=1.0, ls=':', label=r'$B-\frac{1}{4} K_h$ (deficit: monotone)')
ax.set_xlabel('$s=u/u_{\\min}$'); ax.set_ylabel('per unit step (pressure-integrated)')
ax.legend(frameon=False, fontsize=7.5, ncol=2, loc='lower right'); ax.grid(color=GRID, lw=0.5)
ax.set_title('(b) $B$ = rule part with the dip + a faster-rising deficit', loc='left')
for e in ('pdf', 'png'): fig.savefig(f"{os.environ.get('FIG_OUT', HERE + '/figs')}/D6_pitchTE.{e}", dpi=300 if e == 'png' else None)
print('saved D6_pitchTE')
