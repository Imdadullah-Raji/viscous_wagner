#!/usr/bin/env python3
"""fig_decomp.py (2026-12-26): figures of the plunge-kernel decomposition (decomp_re{r}.npz from decomp.py), Re 200/300/400.
D1_impulse: K_n = 2B + 2W + R against s, with the inviscid (Wagner) split dashed.
D2_bound:   2B = A1 + A2 + A3 + A4 (negative / positive bound vorticity: strength change, centroid motion).
D3_load:    step load by chord region against s, and the cumulative chordwise load int_0^x l dx at several s.
D4_xs:      column vorticity of the step problem gamma_s(x, s) (bound + wake), with the centroids X-, X+.
Curves start at u = 0.02 (input smoothing tau = 0.01 and the 0.02 differentiation window) and end at u = 0.47."""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import *
INK, MUTED, GRID = '#222222', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 8.5, 'axes.titlesize': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'cm',
                     'axes.edgecolor': '#444444', 'axes.linewidth': 0.6, 'xtick.color': '#444444', 'ytick.color': '#444444'})
FIG = os.environ.get('FIG_OUT', f'{HERE}/figs'); NOHEAD = bool(os.environ.get('NOHEAD')); RES = (200, 300, 400)   # NOHEAD=1: report versions
BLUE, ORANGE, GREY = '#1f5fa8', '#d9730d', '#8a8a8a'
NEG, NEG2, POS, POS2 = '#1f5fa8', '#7fa8d6', '#b2182b', '#e8968e'
TEAL = ['#8fd3c9', '#45a89a', '#1f7a6e', '#0b4a42']
D = {r: np.load(f'{HERE}/decomp_re{r}.npz') for r in RES}
def win(o): return (o['u'] >= 0.02) & (o['u'] <= 0.47)

def frame(ax, r, o, ylab=None, xmax=None):
    ax.axvline(1, color=GREY, lw=0.6, ls=':', zorder=0); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_xlabel('$s=u/u_{\\min}$'); ax.set_title(f'Re {r}   ($u_{{\\min}}={UMIN[r]}$)', loc='left')
    if ylab: ax.set_ylabel(ylab)
    ax.set_xlim(0, xmax or o['s'][win(o)][-1] * 1.0 + 0.02)

LAB = {}
def label_end(ax, x, y, txt, c, dy=0.0):
    ax.plot(x[-1], y[-1], 'o', ms=2.5, color=c); LAB.setdefault(ax, []).append([x[-1], y[-1], txt])

def place_labels(gap=0.065):
    """Write the end labels of every axes, nudged apart vertically (gap in axes-height fractions)."""
    for ax, items in LAB.items():
        y0, y1 = ax.get_ylim(); g = gap * (y1 - y0); items.sort(key=lambda q: q[1]); ys = [q[1] for q in items]
        for i in range(1, len(ys)): ys[i] = max(ys[i], ys[i - 1] + g)
        for i in range(len(ys) - 2, -1, -1): ys[i] = min(ys[i], ys[i + 1] - g)
        for (x, y, t), yy in zip(items, ys):
            ax.text(x + 0.012 * (ax.get_xlim()[1] - ax.get_xlim()[0]), yy, t, va='center', fontsize=7.5, color=INK)
    LAB.clear()

def head(fig, title, lines):
    if NOHEAD: return
    H = fig.get_figheight(); fig.suptitle(title, x=0.06, y=1 - 0.22 / H, ha='left', va='top', fontsize=10.5, color=INK)
    for i, l in enumerate(lines): fig.text(0.06, 1 - (0.62 + 0.25 * i) / H, l, fontsize=8, color=MUTED, va='top')
def top(fig, nlines): return 1 - ((0.45 if NOHEAD else 0.62 + 0.25 * nlines + 0.32)) / fig.get_figheight()

def save(fig, name):
    place_labels()
    for e in ('pdf', 'png'): fig.savefig(f'{FIG}/{name}.{e}', dpi=300 if e == 'png' else None)
    plt.close(fig); print('saved', name)

# ---------------------------------------------------------------- D1 impulse split
fig, axs = plt.subplots(1, 3, figsize=(13, 5.0), sharey=True); fig.subplots_adjust(left=0.06, right=0.95, top=top(fig, 3), bottom=0.11, wspace=0.2)
for ax, r in zip(axs, RES):
    o = D[r]; m = win(o); s = o['s'][m]
    for key, inv, c, lab in (('Kn', 'Kinv', INK, '$K_n$'), ('K_B', 'Binv2', BLUE, '$2B$ bound'), ('K_W', 'Winv2', ORANGE, '$2W$ wake')):
        ax.plot(s, o[key][m], color=c, lw=1.6); ax.plot(s, o[inv][m], color=c, lw=1.0, ls='--', alpha=0.9)
        label_end(ax, s, o[key][m], lab, c)
    ax.plot(s, o['K_R'][m], color=GREY, lw=0.9); label_end(ax, s, o['K_R'][m], '$R$ outside box', GREY)
    for inv, c in (('Kinv', INK), ('Binv2', BLUE), ('Winv2', ORANGE)): ax.plot(s[-1], o[inv][m][-1], 'o', ms=2, color=c, alpha=0.6)
    frame(ax, r, o, 'contribution to $K_n$ (per unit step in $w$)' if r == 200 else None, xmax=s[-1] * 1.22)
    ax.set_ylim(-0.3, 3.9)
axs[0].plot([], [], color=INK, lw=1.6, label='viscous'); axs[0].plot([], [], color=INK, lw=1.0, ls='--', label='inviscid (Wagner, same $u$)')
fig.legend(frameon=False, fontsize=7.5, loc='upper right', ncol=2, bbox_to_anchor=(0.95, 1 - (0.02 if NOHEAD else 0.18) / fig.get_figheight()))
head(fig, 'Plunge kernel from the vortex impulse about the trailing edge:  $K_n = 2B + 2W + R$',
     ["$C_n=2\\,\\frac{d}{dt}\\int (x-1)\\,\\omega'\\,dA$, so per unit step in $w$:  $2B$ = rate of change of the bound vorticity's moment ($-0.5\\leq x\\leq 1$), "
      "$2W$ = same for the near wake ($1<x\\leq 2$); $|y|\\leq 1$.",
      "$R=K_n-2B-2W$: perturbed old wake beyond $x=2$ and box truncation.  $K_n$: plate-normal force; the paper's $K_h=K_n-C_{D,\\mathrm{base}}$ "
      "(drag tilt, $C_D$ = 0.239, 0.190, 0.161).",
      "Inviscid: $2W = 2U\\Gamma_w$ (wake moves at $U$), $2B = 2\\pi\\phi - 2U\\Gamma_w$, from Wagner's integral equation.  Dotted line: $s=1$."])
save(fig, 'D1_impulse')

# ---------------------------------------------------------------- D2 bound split
fig, axs = plt.subplots(1, 3, figsize=(13, 5.0), sharey=True); fig.subplots_adjust(left=0.06, right=0.94, top=top(fig, 3), bottom=0.11, wspace=0.2)
for ax, r in zip(axs, RES):
    o = D[r]; m = win(o); s = o['s'][m]
    ax.axhline(0, color='#bbbbbb', lw=0.6)
    ax.plot(s, o['K_B'][m], color=INK, lw=0.9); label_end(ax, s, o['K_B'][m], '$2B$', INK)
    for key, c, ls, lab in (('A1', NEG, '-', '$A_1$  neg. builds up'), ('A2', NEG2, '--', '$A_2$  neg. moves aft'),
                            ('A3', POS, '-', '$A_3$  pos. released'), ('A4', POS2, '--', '$A_4$  pos. moves')):
        ax.plot(s, o[key][m], color=c, lw=1.5, ls=ls); label_end(ax, s, o[key][m], lab, c)
    frame(ax, r, o, 'contribution to $2B$' if r == 200 else None, xmax=s[-1] * 1.42); ax.set_ylim(-0.7, 2.6)
head(fig, 'Bound term split by the sign of the bound column vorticity $\\gamma_s(x)=\\int\\Omega\\,dy$ on $x\\leq 1$',
     ["Negative group (strength $\\Gamma_-\\approx-1.05$ to $-1.3$, centroid $X_-\\approx 0.10$-$0.12$, at the leading edge); "
      "positive group ($\\Gamma_+$: 0.78 $\\to$ 0.27, centroid $X_+\\approx 0.84$-$0.87$, at the trailing edge).",
      "$A_1=2\\dot\\Gamma_-(X_--1)$,  $A_2=2\\Gamma_-\\dot X_-$ (centroid moving aft: transport, or new negative vorticity appearing further aft),  "
      "$A_3=2\\dot\\Gamma_+(X_+-1)$,  $A_4=2\\Gamma_+\\dot X_+$.",
      "$\\Omega=\\dot\\omega'/\\dot w_0$: vorticity of the step problem.  Upper and lower halves contribute equally (symmetric base flow)."])
save(fig, 'D2_bound')

# ---------------------------------------------------------------- D3 load
fig, axs = plt.subplots(2, 3, figsize=(13, 8.6)); fig.subplots_adjust(left=0.06, right=0.93, top=top(fig, 2), bottom=0.07, wspace=0.2, hspace=0.36)
REG = (('L_LE 0-0.1', '$0\\leq x<0.1$'), ('L_0.1-0.5', '$0.1$-$0.5$'), ('L_0.5-0.9', '$0.5$-$0.9$'), ('L_TE 0.9-1', '$0.9$-$1$'))
SV = (0.25, 0.5, 1, 2, 3)
for j, r in enumerate(RES):
    o = D[r]; m = win(o); s = o['s'][m]; ax = axs[0, j]
    ax.axhline(0, color='#bbbbbb', lw=0.6)
    ax.plot(s, o['K_load'][m], color=INK, lw=0.9); label_end(ax, s, o['K_load'][m], 'all', INK)
    for (key, lab), c in zip(REG, TEAL):
        ax.plot(s, o[key][m], color=c, lw=1.6); label_end(ax, s, o[key][m], lab, c)
    frame(ax, r, o, 'step load in region (per unit step)' if j == 0 else None, xmax=s[-1] * 1.32); ax.set_ylim(-0.4, 3.4)
    ax = axs[1, j]; xf, dx = o['xf'], o['dxf']; ax.axhline(0, color='#bbbbbb', lw=0.6)
    greys = plt.cm.Greys(np.linspace(0.35, 1.0, len(SV)))
    for sv, c in zip(SV, greys):
        k = np.argmin(abs(o['s'] - sv))
        if o['u'][k] > 0.47 or o['u'][k] < 0.02: continue
        cum = np.cumsum(o['ell'][k] * dx); ax.plot(xf, cum, color=c, lw=1.4); label_end(ax, xf, cum, f'$s={sv:g}$', c)
    ax.set_xlim(0, 1.13); ax.set_ylim(0, 3.4); ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_xlabel('$x/c$'); ax.set_title(f'Re {r}: cumulative load $\\int_0^x \\ell\\,dx\'$', loc='left')
    if j == 0: ax.set_ylabel('cumulative step load')
head(fig, 'Where on the chord the step load sits: $K_n=\\int_0^1\\ell(x,u)\\,dx$,  $\\ell = \\frac{2}{\\dot w_0}\\,\\frac{\\partial}{\\partial t}(p_{\\mathrm{lower}}-p_{\\mathrm{upper}})$',
     ["Wall pressure from postProcessing/surfaces (integrated: matches forceCoeffs to 0.3 %).  Origin-free; equals the first moment of the wall vorticity flux (Lighthill).",
      "Top: load carried by four chord regions against $s$.  Bottom: cumulative load along the chord; its end value is $K_n$.  A falling stretch = negative local load."])
save(fig, 'D3_load')

# ---------------------------------------------------------------- D4 x-s maps of gamma_s
fig, axs = plt.subplots(1, 3, figsize=(13, 5.2), sharey=True); fig.subplots_adjust(left=0.06, right=0.9, top=top(fig, 2), bottom=0.11, wspace=0.08)
norm = SymLogNorm(linthresh=0.5, vmin=-30, vmax=30, base=10)
for ax, r in zip(axs, RES):
    o = D[r]; m = win(o); xb = o['xb']; g = (o['gam_up'] + o['gam_lo'])[m]; s = o['s'][m]; mx = (xb >= -0.05) & (xb <= 1.6)
    pc = ax.pcolormesh(xb[mx], s, g[:, mx], cmap='RdBu_r', norm=norm, shading='nearest', rasterized=True)
    ax.contour(xb[mx], s, g[:, mx], [0], colors=[INK], linewidths=0.5)
    ax.plot(o['Xm'][m], s, color='white', lw=2.4); ax.plot(o['Xm'][m], s, color=NEG, lw=1.2, ls='--')
    ax.plot(o['Xp'][m], s, color='white', lw=2.4); ax.plot(o['Xp'][m], s, color=POS, lw=1.2, ls='--')
    for x0 in (0, 1): ax.axvline(x0, color=INK, lw=0.6)
    ax.set_xlabel('$x/c$'); ax.set_title(f'Re {r}   ($u_{{\\min}}={UMIN[r]}$)', loc='left'); ax.set_xlim(-0.05, 1.6)
    ax.axhline(1, color=INK, lw=0.5, ls=':')
axs[0].set_ylabel('$s=u/u_{\\min}$')
cax = fig.add_axes([0.915, 0.14, 0.01, top(fig, 2) - 0.2]); cb = fig.colorbar(pc, cax=cax); cb.set_label('$\\gamma_s=\\int\\Omega\\,dy$  (per unit $x$, per unit step)')
head(fig, 'Column vorticity of the step problem $\\gamma_s(x,s)$: the viscous bound sheet ($0\\leq x\\leq 1$) and wake sheet ($x>1$)',
     ["$\\Omega=\\dot\\omega'/\\dot w_0$ summed over $|y|\\leq 1$ in bins of 0.005c (old-wake shift lobes cancel in each column).  Symmetric-log colour, linear within $\\pm 0.5$.",
      "Black: $\\gamma_s=0$.  Dashed: centroids of the negative (blue) and positive (red) bound groups, $X_-$ and $X_+$.  Plate edges at $x=0$ and $1$."])
save(fig, 'D4_xs')
