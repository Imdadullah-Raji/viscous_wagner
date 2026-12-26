#!/usr/bin/env python3
"""fig_te.py (2026-12-26): trailing-edge pressure jump of the plunge step problem (HS0.01, Re 200/300/400), from decomp_re{r}.npz.
Step load l(x,u) = (2/wdot0) d/dt (p_lower - p_upper) (wall pressure, postProcessing/surfaces).  Near the TE it behaves like
l ~ C_TE(u)/sqrt(1-x) down to the last face (1-x ~ 1e-5): C_TE is the strength of the edge flow around the trailing edge
(C_TE > 0: flow round the edge from the lower to the upper side, circulation lags the Kutta value; C_TE = 0: Kutta
condition; C_TE < 0: overshoot).  C_TE(u) = mean of l*sqrt(1-x) over faces with 3e-5 <= 1-x <= 3e-4 (also printed for
1e-4-1e-3 and 3e-4-3e-3).  D5_TE: (a) C_TE against s = u/u_min; (b) l*sqrt(1-x) against 1-x at several s, Re 300."""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import *
INK, MUTED, GRID = '#222222', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 8.5, 'axes.titlesize': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
COL = {200: '#e56a5d', 300: '#cc4778', 400: '#ab2494'}; BANDS = ((3e-5, 3e-4), (1e-4, 1e-3), (3e-4, 3e-3))
def cte(o, band):
    e = 1 - o['xf']; m = (e >= band[0]) & (e <= band[1]); return (o['ell'][:, m] * np.sqrt(e[m])).mean(1)
def zeros(u, C, ok):
    i = np.nonzero(ok[:-1] & ok[1:] & (np.sign(C[:-1]) != np.sign(C[1:])))[0]
    return [u[j] - C[j] * (u[j + 1] - u[j]) / (C[j + 1] - C[j]) for j in i]
D = {r: np.load(f'{HERE}/decomp_re{r}.npz') for r in (200, 300, 400)}
for r, o in D.items():
    ok = (o['u'] >= 0.02) & (o['u'] <= 0.47)
    for b in BANDS:
        C = cte(o, b); z = zeros(o['u'], C, ok); k = np.argmin(np.where(ok, C, np.inf))
        print(f'Re {r} band {b}: C_TE zero at s = {[round(x / o["umin"], 3) for x in z]}, minimum {C[k]:.3f} at s = {o["s"][k]:.2f}')
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6)); fig.subplots_adjust(left=0.07, right=0.97, top=0.8, bottom=0.12, wspace=0.25)
ax = axs[0]; ax.axhline(0, color='#bbbbbb', lw=0.6); ax.axvline(1, color='#999999', lw=0.6, ls=':')
for r, o in D.items():
    m = (o['u'] >= 0.02) & (o['u'] <= 0.47); C = cte(o, BANDS[0])
    ax.plot(o['s'][m], C[m], color=COL[r], lw=1.6, label=f'Re {r}')
ax.set_xlabel('$s=u/u_{\\min}$'); ax.set_ylabel('$C_{TE}=\\lim\\,\\ell\\,\\sqrt{1-x}$  (per unit step)'); ax.set_ylim(-0.12, 0.45)
ax.legend(frameon=False); ax.grid(color=GRID, lw=0.5); ax.set_title('(a) trailing-edge singularity strength', loc='left')
ax = axs[1]; o = D[300]; e = 1 - o['xf']; ax.axhline(0, color='#bbbbbb', lw=0.6)
sv = (0.25, 0.5, 0.75, 1, 1.5, 2, 3); cs = plt.cm.Greys(np.linspace(0.3, 1, len(sv)))
for v, c in zip(sv, cs):
    k = np.argmin(abs(o['s'] - v)); mm = e < 0.1
    ax.plot(e[mm], o['ell'][k, mm] * np.sqrt(e[mm]), color=c, lw=1.4, label=f'$s={v:g}$')
ax.legend(frameon=False, fontsize=7.5, loc='lower right', ncol=2)
ax.axvspan(*BANDS[0], color='#f0e6d8', zorder=0)
ax.set_xscale('log'); ax.set_xlim(0.1, 8e-6); ax.set_xlabel('distance from the trailing edge $1-x$'); ax.set_ylabel('$\\ell\\,\\sqrt{1-x}$')
ax.grid(color=GRID, lw=0.5); ax.set_title('(b) Re 300: approach to the trailing edge (shaded: band used for $C_{TE}$)', loc='left')
NOHEAD = bool(os.environ.get('NOHEAD'))
if NOHEAD: fig.subplots_adjust(top=0.92)
if not NOHEAD: fig.suptitle('Trailing-edge pressure jump of the plunge step problem: the Kutta condition is reached at $s\\approx 1$', x=0.07, ha='left', fontsize=10.5)
if not NOHEAD: fig.text(0.07, 0.885, "$\\ell=\\frac{2}{\\dot w_0}\\partial_t(p_{\\mathrm{lower}}-p_{\\mathrm{upper}})$ behaves like $C_{TE}/\\sqrt{1-x}$ down to the last wall face. "
         "$C_{TE}>0$: flow round the trailing edge from below (circulation lags Kutta); $C_{TE}=0$: Kutta; $C_{TE}<0$: overshoot.", fontsize=8, color=MUTED)
for e_ in ('pdf', 'png'): fig.savefig(f"{os.environ.get('FIG_OUT', HERE + '/figs')}/D5_TE.{e_}", dpi=300 if e_ == 'png' else None)
print('saved D5_TE')
