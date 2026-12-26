#!/usr/bin/env python3
"""fig_plain.py (2026-12-26): plain disturbance fields of HS0.01 on the s clock (no Q filter, no streamlines, linear colour).
P_omega_re{r}: omega' = omega - omega_base; P_u_re{r}, P_v_re{r}: lab-frame disturbance velocity u' = U - U_base - (0, w).
Raw simulation units (U_inf, c), dA = 0.5 deg run.  Each panel has its own symmetric linear colour range (printed), because
the disturbance grows ~ w(t) (40x from s = 0.1 to 3.9).
X_xs_re{r}: x-s diagrams of omega'/w(t) and u'/w(t) along lines above the plate continuing into the wake.
Run: python fig_plain.py   (flowkit env; needs cache_re*.npz)"""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import *
import fig_cs as FC
from fig_cs import INK, MUTED, LET, XG, YG, plate, style, header, kernel_strip, save, data
CMAP = 'RdBu_r'
X, Y = np.meshgrid(XG, YG); FAR = (np.hypot(X, Y) > 0.03) & (np.hypot(X - 1, Y) > 0.03)

def get(r, what, s):
    sc = vscale(r)
    if what == 'omega': return FC.field(r, 'om', s) * sc
    return FC.field(r, 'up', s, 0 if what == 'u' else 1) * sc

LAB = {'omega': ("$\\omega'=\\omega-\\omega_{\\rm base}$", "$\\omega' c/U_\\infty$"),
       'u': ("$u'_x$ (lab-frame disturbance)", "$u'_x/U_\\infty$"),
       'v': ("$u'_y$ (lab-frame disturbance; $=-w$ on the plate)", "$u'_y/U_\\infty$")}

def sheet(r, what):
    fig, axs = plt.subplots(3, 3, figsize=(11.5, 8.0)); fig.subplots_adjust(left=0.06, right=0.97, top=0.72, bottom=0.06, wspace=0.05, hspace=0.1)
    header(fig, r, f'plain disturbance field {LAB[what][0]}',
           "Raw units ($U_\\infty$, $c$), $\\Delta A=0.5^\\circ$ run, $u'=U-U_{\\rm base}-(0,w)$.  Linear colour, blue < 0 < red, "
           "EACH PANEL ITS OWN RANGE (printed; 99th pct of $|\\cdot|$); contours: $\\pm$50 % of it.")
    kernel_strip(fig, [0.06, 0.765, 0.84, 0.125], [r], SVALS)
    for i, s in enumerate(SVALS):
        ax = axs.flat[i]; f = get(r, what, s); lim = float(np.nanpercentile(np.abs(f[FAR]), 99))
        ax.pcolormesh(XG, YG, f, cmap=CMAP, vmin=-lim, vmax=lim, shading='auto', rasterized=True)
        ax.contour(XG, YG, f, [-0.5 * lim, 0.5 * lim], colors=['#333333'], linewidths=0.3, linestyles=['--', '-'])
        plate(ax); style(ax, r, s, LET[i], i >= 6, i % 3 == 0)
        ax.text(0.985, 0.035, f'range $\\pm${lim:.2e}', transform=ax.transAxes, ha='right', va='bottom', fontsize=7.5, color=INK,
                bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none', alpha=0.85))
    save(fig, f'P_{what}_re{r}')

def xs(r):
    d = data(r); t = d['t']; s = (t - T0 - TAU / 2) / UMIN[r]; z = d['z']; sc = vscale(r)
    xl = np.linspace(-0.25, 1.75, 801); lines = (0.01, 0.05)
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 7.0), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.07, right=0.9, top=0.85, bottom=0.08, wspace=0.06, hspace=0.12)
    fig.suptitle(f'Plunge rate step HS0.01, Re = {r}: x–s diagrams (space–time) of the disturbance along lines above the plate and wake',
                 x=0.07, ha='left', fontsize=10.5, color=INK)
    fig.text(0.07, 0.93, f"Divided by the current plunge velocity $w(t)$, so shape changes show rather than growth; $s=u/u_{{\\min}}$, $u_{{\\min}}={UMIN[r]}$; "
             f"dotted: plate edges; dashed: $s_\\tau={s_tau(r):.3f}$.", fontsize=8, color=MUTED)
    fig.text(0.07, 0.905, f"A feature moving downstream at speed $c_x$ traces a line of slope $dx/ds=c_x u_{{\\min}}/U_\\infty$; thin grey guides from the edges: $c_x=U_\\infty$.",
             fontsize=8, color=MUTED)
    keep = s > 0.05
    for j, yl in enumerate(lines):
        nu = d['z']['wall_xy'].shape[0] // 2
        A, ok = FC.PlateTri(d['z']['C'], d['z']['wall_xy'], nu, d['z']['wall_own']).interp_matrix(xl, np.full_like(xl, yl)) if j == 0 or True else None
        for i, (name, comp, lab) in enumerate((('om', None, "$\\omega'/w$  ($c^{-1}$)"), ('up', 0, "$u'_x/w$"))):
            ax = axs[i, j]; M = np.empty((keep.sum(), len(xl)))
            for kk, k in enumerate(np.nonzero(keep)[0]):
                f = (z[name][k] if comp is None else z[name][k][:, comp]).astype(float) * sc
                wall = f[d['wo']] if comp is None else np.zeros(len(d['wo']))
                M[kk] = np.where(ok, A @ np.r_[f, wall], np.nan) / float(w_of_t(t[k]))
            lim = float(np.nanpercentile(np.abs(M), 98))
            im = ax.pcolormesh(xl, s[keep], M, cmap=CMAP, vmin=-lim, vmax=lim, shading='auto', rasterized=True)
            for xe in (0, 1): ax.axvline(xe, color='#555555', lw=0.7, ls=':')
            ax.axhline(s_tau(r), color='#555555', lw=0.7, ls='--')
            for x0 in (0.0, 1.0): ax.plot([x0, x0 + s[keep][-1] * UMIN[r]], [0, s[keep][-1]], color='#888888', lw=0.6)
            ax.set_xlim(-0.25, 1.75); ax.set_ylim(0, s[keep][-1]); ax.tick_params(labelsize=7, colors=MUTED)
            if i == 1: ax.set_xlabel('$x/c$')
            if j == 0: ax.set_ylabel('$s=u/u_{\\min}$')
            ax.set_title(f'{lab} along $y={yl}\\,c$', fontsize=8.5, color=INK, loc='left')
            cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.01); cb.ax.tick_params(labelsize=6.5, colors=MUTED)
    save(fig, f'X_xs_re{r}')

if __name__ == '__main__':
    for r in (200, 300):
        for w in ('omega', 'u', 'v'): sheet(r, w)
        xs(r)
