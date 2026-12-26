#!/usr/bin/env python3
"""fig_zoom.py (2026-12-26): zoomed disturbance vorticity of HS0.01 with ONE colour range for all 9 panels, Re 200/300/400,
and the circulation budget (circ.npz from circ.py).
Z_omega_w_re{r}: omega'/w(t) (per unit current plunge velocity), fixed linear range +-120 c^-1 for all panels and Re.
Z_omega_raw_re{r}: raw omega' (dA = 0.5 deg run), fixed linear range = 99.5th pct of the last panel.
G_circ: Gamma'/w of front half, x<0.1, rear half, wake, total against s; inviscid noncirculatory plate values as guides."""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import *
from plate_field import PlateTri
INK, MUTED = '#222222', '#666666'
plt.rcParams.update({'font.size': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
FIG = f'{HERE}/figs'; ZV = (-0.1, 1.4, -0.15, 0.15); H = 0.001
XG = np.arange(ZV[0], ZV[1] + H / 2, H); YG = np.arange(ZV[2], ZV[3] + H / 2, H); X, Y = np.meshgrid(XG, YG)
LIM_W, LEV = 120.0, (5, 20)
COL = {200: '#e56a5d', 300: '#cc4778', 400: '#ab2494'}

def fields(r):
    z = np.load(f'{HERE}/cache_re{r}.npz'); pt = PlateTri(z['C'], z['wall_xy'], z['wall_xy'].shape[0] // 2, z['wall_own'])
    A, ok = pt.interp_matrix(X, Y); wo = z['wall_own']; t = z['t']; out = []
    for s in SVALS:
        ts = t_of_s(s, r); assert t[0] <= ts <= t[-1] + 1e-12
        k1 = int(np.clip(np.searchsorted(t, ts), 1, len(t) - 1)); k0 = k1 - 1; a = (ts - t[k0]) / (t[k1] - t[k0])
        f = ((1 - a) * z['om'][k0] + a * z['om'][k1]).astype(float) * vscale(r)
        out.append((s, float(w_of_t(ts)), np.where(ok, A @ np.r_[f, f[wo]], np.nan).reshape(X.shape)))
    return out

def sheet(r, F, norm):
    fig, axs = plt.subplots(9, 1, figsize=(8.6, 14.2)); fig.subplots_adjust(left=0.08, right=0.84, top=0.925, bottom=0.04, hspace=0.12)
    if norm:
        lim = LIM_W; title = "$\\omega'/w(t)$: disturbance vorticity per unit current plunge velocity"
        sub = (f"ONE linear colour range for all panels: $\\pm${LIM_W:g} $c^{{-1}}$ (same at Re 200, 300, 400); contours at $\\pm${LEV[0]}, $\\pm${LEV[1]} "
               "(dashed negative).  The raw field grows like $w$; dividing by $w$ shows how the shape changes.")
        lab = "$\\omega'/w$  ($c^{-1}$)"
    else:
        lim = float(np.nanpercentile(np.abs(F[-1][2][(np.hypot(X, Y) > 0.01) & (np.hypot(X - 1, Y) > 0.01)]), 99.5))
        title = "raw $\\omega'$ ($\\Delta A=0.5^\\circ$ run)"
        sub = (f"ONE linear colour range for all panels: $\\pm${lim:.3g} $U_\\infty/c$ (99.5th percentile of the last panel); the early panels are faint "
               "because the disturbance grows like $w(t)$.")
        lab = "$\\omega' c/U_\\infty$"
    fig.suptitle(f'Plunge rate step HS0.01, Re = {r}: {title}', x=0.08, ha='left', y=0.99, fontsize=10.5, color=INK)
    fig.text(0.08, 0.972, f"Clock $s=u/u_{{\\min}}$, $u=t-t_0-\\tau/2$, $u_{{\\min}}={UMIN[r]}$; input $\\dot w_0$ constant from $s_\\tau={s_tau(r):.3f}$; "
             f"$w(t)$ = plate plunge velocity.", fontsize=8, color=MUTED, va='top')
    fig.text(0.08, 0.958, sub, fontsize=8, color=MUTED, va='top', wrap=True)
    for i, (s, w, f) in enumerate(F):
        ax = axs[i]; g = f / w if norm else f
        im = ax.pcolormesh(XG, YG, g, cmap='RdBu_r', vmin=-lim, vmax=lim, shading='auto', rasterized=True)
        if norm:
            ax.contour(XG, YG, g, [-LEV[1], -LEV[0], LEV[0], LEV[1]], colors=['#333333'], linewidths=0.35, linestyles=['--', '--', '-', '-'])
        ax.plot([0, 1], [0, 0], color='k', lw=1.4, solid_capstyle='butt')
        ax.set_xlim(ZV[0], ZV[1]); ax.set_ylim(ZV[2], ZV[3]); ax.set_aspect('equal'); ax.set_yticks([-0.1, 0, 0.1])
        ax.tick_params(labelsize=7, colors=MUTED, length=2)
        if i < 8: ax.set_xticklabels([])
        else: ax.set_xlabel('$x/c$')
        ax.set_ylabel('$y/c$', fontsize=7.5)
        ax.text(1.01, 0.5, f'$s={s:g}$\n$u={s*UMIN[r]:.4f}$\n$w={w:.2e}$', transform=ax.transAxes, fontsize=7.5, va='center', color=INK)
    cax = fig.add_axes([0.92, 0.3, 0.012, 0.4]); cb = fig.colorbar(im, cax=cax, extend='both'); cb.set_label(lab); cb.ax.tick_params(labelsize=7, colors=MUTED)
    name = f'Z_omega_{"w" if norm else "raw"}_re{r}'
    fig.savefig(f'{FIG}/{name}.pdf'); fig.savefig(f'{FIG}/{name}.png', dpi=250); plt.close(fig); print('saved', name)

def circ_fig():
    c = np.load(f'{HERE}/circ.npz')
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.6)); fig.subplots_adjust(left=0.06, right=0.98, top=0.78, bottom=0.12, wspace=0.42)
    fig.suptitle('Disturbance circulation budget, plunge rate step HS0.01: where the vorticity is, per unit plunge velocity $w(t)$',
                 x=0.06, ha='left', fontsize=10.5, color=INK)
    fig.text(0.06, 0.885, "$\\Gamma'=\\int\\omega'\\,dA$ over cells whose centre lies in: front half $x<0.5$ (incl. upstream), $x<0.1$, rear half $0.5\\leq x\\leq1$, wake $x>1$.",
             fontsize=8, color=MUTED)
    fig.text(0.06, 0.855, "Grey lines: inviscid flat plate moving normal to itself (non-circulatory bound sheet): front half $-w$, $x<0.1$: $-0.6w$, rear half $+w$, nothing shed.",
             fontsize=8, color=MUTED)
    ax = axs[0]
    from matplotlib.lines import Line2D
    STY = (('front', '-', 'front half $x<0.5$'), ('LE (x<0.1)', ':', 'leading edge $x<0.1$'), ('rear', '--', 'rear half'),
           ('wake', '-.', 'wake $x>1$'), ('total', (0, (1, 1)), 'total (Kelvin: 0)'))
    for key, ls, _ in STY:
        for r in (200, 300, 400):
            s_ = c[f's_{r}']; m = s_ > 0.03
            ax.plot(s_[m], (c[f'{key}_{r}'] / c[f'w_{r}'])[m], color=COL[r], ls=ls, lw=1.2)
    for v in (-1, -0.6, 1): ax.axhline(v, color='#999999', lw=0.7, zorder=0)
    l1 = ax.legend([Line2D([], [], color='#444444', ls=ls) for _, ls, _ in STY], [lab for *_, lab in STY], frameon=False, fontsize=7,
                   loc='upper left', bbox_to_anchor=(1.0, 1.0))
    ax.add_artist(l1)
    ax.legend([Line2D([], [], color=COL[r]) for r in (200, 300, 400)], [f'Re {r}' for r in (200, 300, 400)], frameon=False, fontsize=7,
              loc='lower left', bbox_to_anchor=(1.0, 0.0))
    ax.set_xlim(0, 5.3); ax.set_ylim(-1.35, 1.1); ax.set_xlabel('$s=u/u_{\\min}$'); ax.set_ylabel("$\\Gamma'/(w\\,c)$")
    ax.set_title('(a) circulation by region', loc='left', fontsize=8.5)
    ax = axs[1]
    for r in (200, 300, 400):
        s = c[f's_{r}']; m = s > 0.03
        ax.plot(s[m], (-(c[f'front_{r}'] + c[f'rear_{r}']) / c[f'w_{r}'])[m], color=COL[r], lw=1.3, label=f'Re {r}')
        ax.plot(s[m], (c[f'wake_{r}'] / c[f'w_{r}'])[m], color=COL[r], lw=1.0, ls='-.')
    ax.set_xlim(0, 5.3); ax.set_xlabel('$s=u/u_{\\min}$'); ax.set_ylabel("$-\\Gamma'_{x\\leq1}/(w\\,c)$,  $\\Gamma'_{x>1}/(w\\,c)$")
    ax.set_title("(b) net plate circulation $-\\Gamma'_{x\\leq1}$ (solid) = wake circulation $\\Gamma'_{x>1}$ (dash-dot)", loc='left', fontsize=8.5)
    ax.legend(frameon=False, fontsize=7.5, loc='upper left')
    for a in axs: a.tick_params(labelsize=7, colors=MUTED); a.grid(alpha=0.25, lw=0.5)
    fig.savefig(f'{FIG}/G_circ.pdf'); fig.savefig(f'{FIG}/G_circ.png', dpi=300); plt.close(fig); print('saved G_circ')

if __name__ == '__main__':
    for r in (200, 300, 400):
        F = fields(r); sheet(r, F, True); sheet(r, F, False)
    circ_fig()
