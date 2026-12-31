#!/usr/bin/env python3
"""fig_pitch_impulse.py (2026-12-31): D7_pitch_impulse - which vorticity carries the deficit of the pitch-rate kernel B
against inviscid theory (pitch_impulse.py, pitch_impulse_inv.py, pitch_impulse_sign.py), Re 200/300/400.
Row 1: B - B_inv = dT + Rot + dShed  (bound region x <= 1 / rotation of the attached boundary-layer vorticity / vorticity behind the TE).
Row 2: dT by region: LE x < 0.1, plate 0.1-0.9, TE 0.9-1 (measured minus inviscid Wagner bound-sheet value, same u).
Row 3: the LE-region and plate-region circulation of the counter-clockwise (+) pitch-rate disturbance vorticity, per unit thetadot0."""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import *
INK, MUTED, GRID = '#222222', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 8.5, 'axes.titlesize': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'cm',
                     'axes.edgecolor': '#444444', 'axes.linewidth': 0.6, 'xtick.color': '#444444', 'ytick.color': '#444444'})
FIG = os.environ.get('FIG_OUT', f'{HERE}/figs'); NOHEAD = bool(os.environ.get('NOHEAD')); RES = (200, 300, 400)
BLUE, ORANGE, GREY, RED = '#1f5fa8', '#d9730d', '#8a8a8a', '#b2182b'
INV = np.load(f'{HERE}/pitch_impulse_inv.npz'); REG = ('LE x<0.1', 'plate 0.1-0.9', 'TE 0.9-1')
LAB = {}
def label_end(ax, x, y, txt, c):
    ax.plot(x[-1], y[-1], 'o', ms=2.5, color=c)
    if ax in axs[:, -1]: LAB.setdefault(ax, []).append([x[-1], y[-1], txt])
def place_labels(gap=0.07):
    for ax, items in LAB.items():
        y0, y1 = ax.get_ylim(); g = gap * (y1 - y0); items.sort(key=lambda q: q[1]); ys = [q[1] for q in items]
        for i in range(1, len(ys)): ys[i] = max(ys[i], ys[i - 1] + g)
        for i in range(len(ys) - 2, -1, -1): ys[i] = min(ys[i], ys[i + 1] - g)
        for (x, y, t), yy in zip(items, ys): ax.text(4.0 + 0.04, yy, t, va='center', fontsize=7.5, color=INK)
    LAB.clear()
fig, axs = plt.subplots(3, 3, figsize=(13, 11), sharex='col', sharey='row')
H = 11; topf = 1 - (0.45 if NOHEAD else 1.75) / H
fig.subplots_adjust(left=0.06, right=0.86, top=topf, bottom=0.06, wspace=0.08, hspace=0.18)
if not NOHEAD:
    fig.suptitle('Pitch-rate kernel $B$: which vorticity carries the deficit against inviscid theory (impulse about the trailing edge)',
                 x=0.06, y=1 - 0.22 / H, ha='left', va='top', fontsize=10.5, color=INK)
    for i, l in enumerate(['Mid-chord pitch rate step PS0.01-x50 minus its plunge twin HS0.01, per unit $\\dot\\theta_0$, plate-normal.  $s=u/u_{\\min}$; the plunge-kernel minimum is at $s=1$ (dotted).',
                           'Row 1: $B-B_{\\rm inv}=\\Delta T+R_{\\rm ot}+\\Delta S$.   $T$: rate of change of the impulse $2(x-1)\\omega\'$ of the disturbance vorticity ahead of the TE ($x\\leq 1$, $|y|\\leq 1$).',
                           '$R_{\\rm ot}$: impulse of the attached boundary-layer vorticity turned with the plate, $2\\dot\\theta\\, y\\,\\omega$ summed over $x\\leq 1$ (equals $-4\\times$ the displacement-thickness integral).   $S$: the rest, i.e. vorticity behind the TE.',
                           'Row 2: $\\Delta T$ by chord region, measured minus the inviscid Wagner bound sheet in the same region.   Row 3: circulation of the counter-clockwise (+) disturbance vorticity per region.']):
        fig.text(0.06, 1 - (0.62 + 0.25 * i) / H, l, fontsize=8, color=MUTED, va='top')
for j, r in enumerate(RES):
    o = np.load(f'{HERE}/pitch_impulse_re{r}.npz'); g = np.load(f'{HERE}/pitch_impulse_sign_re{r}.npz')
    u, s = o['u'], o['s']; m = (u >= 0.02) & (u <= 0.47) & (s <= 4.0); x = s[m]
    dT, dS = o['T'] - o['T_inv'], o['Shed'] - o['Shed_inv']; Rot = o['Rot']
    ax = axs[0, j]; ax.set_title(f'Re {r}   ($u_{{\\min}}={UMIN[r]}$)', loc='left')
    for y, c, t in ((o['B_load'] - o['B_inv'], INK, '$B-B_{\\rm inv}$'), (dT, BLUE, '$\\Delta T$ bound side'), (Rot * np.ones_like(u), ORANGE, '$R_{\\rm ot}$ (BL turned)'), (dS, GREY, '$\\Delta S$ behind TE')):
        ax.plot(x, y[m], color=c, lw=1.6 if c == INK else 1.3); label_end(ax, x, y[m], t, c)
    ax = axs[1, j]; tot = 0
    for q, c, t in zip(REG, (RED, BLUE, GREY), ('LE $x<0.1$', 'plate $0.1$–$0.9$', 'TE $0.9$–$1$')):
        d = o['T_' + q] - np.interp(u, INV['u'], INV['Tinv_' + q]); tot = tot + d
        ax.plot(x, d[m], color=c, lw=1.3); label_end(ax, x, d[m], t, c)
    ax.plot(x, dT[m], color=INK, lw=0.9, ls='--'); label_end(ax, x, dT[m], '$\\Delta T$ total', INK)
    ax = axs[2, j]
    for q, c, t in zip(REG, (RED, BLUE, GREY), ('LE $x<0.1$', 'plate $0.1$–$0.9$', 'TE $0.9$–$1$')):
        y = g['G_' + q + '+']; ax.plot(x, y[m], color=c, lw=1.3); label_end(ax, x, y[m], t, c)
    ax.set_xlabel('$s=u/u_{\\min}$')
    for ax in axs[:, j]:
        ax.axvline(1, color=GREY, lw=0.6, ls=':', zorder=0); ax.axhline(0, color='#bbbbbb', lw=0.6, zorder=0)
        ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True); ax.set_xlim(0, 4.0 if r == 200 else 5.3 if r == 300 else 5.9)
axs[0, 0].set_ylabel('deficit of $B$ (per unit $\\dot\\theta_0$)'); axs[1, 0].set_ylabel('$\\Delta T$ by region'); axs[2, 0].set_ylabel('$\\Gamma^+$ by region (per unit $\\dot\\theta_0$)')
for ax in axs.flat: ax.set_xlim(0, 4.0)
place_labels()
for e in ('pdf', 'png'): fig.savefig(f'{FIG}/D7_pitch_impulse.{e}', dpi=300 if e == 'png' else None)
print('saved D7_pitch_impulse')
