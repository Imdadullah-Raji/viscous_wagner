#!/usr/bin/env python3
"""fig_cs.py (2026-12-26): coherent-structure sheets for the plunge rate step HS0.01, Re 200 and 300.
Sheet A: Q' > Q_thr regions coloured by omega' (faint omega' outside), streamlines of the lab-frame disturbance u'.
Sheet B/C: backward/forward Delta FTLE (total velocity) with base-flow FTLE ridges.  Reference: base FTLE.
Comparison: Re 200 vs 300 at s = 0.25, 1, 2, 4.   Clock s = u/u_min, u = t - t0 - tau/2.
Run after cs_data.py and ftle_cs.py:  python fig_cs.py     (flowkit env)"""
import os, sys, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm, TwoSlopeNorm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_common import *
from plate_field import PlateTri
FIG = f'{HERE}/figs'; os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({'font.size': 8.5, 'axes.titlesize': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
INK, MUTED = '#222222', '#666666'
H = 0.002; XG = np.arange(VIEW[0], VIEW[1] + H / 2, H); YG = np.arange(VIEW[2], VIEW[3] + H / 2, H)
QTHR = 0.01          # Q' threshold, units (wdot0 u_min)^2
OMLIM, OMLIN = 100.0, 1.0
LET = 'abcdefghi'
_D = {}

def data(r):
    if r not in _D:
        z = np.load(f'{HERE}/cache_re{r}.npz'); nu = z['wall_xy'].shape[0] // 2
        pt = PlateTri(z['C'], z['wall_xy'], nu, z['wall_own']); X, Y = np.meshgrid(XG, YG); A, ok = pt.interp_matrix(X, Y)
        a = np.load(f'{MA}/re{r}/analysis/early_A_re{r}.npz')[f'Re{r}']; okk = (a[:, 0] > 0.008) & (a[:, 0] < 0.45)
        _D[r] = dict(z=z, A=A, ok=ok, shape=X.shape, wo=z['wall_own'], t=z['t'], kern=a, Amin=a[okk, 1].min())
    return _D[r]

def field(r, name, s, comp=None):
    d = data(r); t = d['t']; ts = t_of_s(s, r); assert t[0] <= ts <= t[-1] + 1e-12, f'Re {r}: s = {s} outside the data window'
    k1 = int(np.clip(np.searchsorted(t, ts), 1, len(t) - 1)); k0 = k1 - 1; a = (ts - t[k0]) / (t[k1] - t[k0])
    f = d['z'][name]; f = (1 - a) * (f[k0] if comp is None else f[k0][:, comp]) + a * (f[k1] if comp is None else f[k1][:, comp])
    f = f.astype(float)
    if name == 'up':                                  # plate value: u' = (0, -w)/scale
        wv = 0.0 if comp == 0 else -float(w_of_t(ts)) / vscale(r); wall = np.full(len(d['wo']), wv)
    else: wall = f[d['wo']]
    g = d['A'] @ np.r_[f, wall]
    return np.where(d['ok'], g, np.nan).reshape(d['shape'])

def plate(ax): ax.plot([0, 1], [0, 0], color='k', lw=1.6, solid_capstyle='butt', zorder=5)

def style(ax, r, s, letter, show_x, show_y, paren=True):
    ax.set_xlim(VIEW[0], VIEW[1]); ax.set_ylim(VIEW[2], VIEW[3]); ax.set_aspect('equal')
    ax.tick_params(labelsize=7, colors=MUTED, length=2); ax.set_xticks([0, 0.5, 1, 1.5]); ax.set_yticks([-0.4, 0, 0.4])
    for sp_ in ax.spines.values(): sp_.set_color('#999999'); sp_.set_linewidth(0.6)
    if not show_x: ax.set_xticklabels([])
    else: ax.set_xlabel('$x/c$', color=INK)
    if not show_y: ax.set_yticklabels([])
    else: ax.set_ylabel('$y/c$', color=INK)
    u = s * UMIN[r]
    ax.text(0.015, 0.965, (f'({letter})' if paren else letter) + f'  $s={s:g}$,  $u={u:.4f}$', transform=ax.transAxes, va='top', ha='left', fontsize=8,
            color=INK, bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none', alpha=0.85), zorder=10)

def header(fig, r, what, extra=''):
    fig.suptitle(f'Plunge rate step HS0.01, Re = {r}: {what}', x=0.06, ha='left', y=0.995, fontsize=10.5, color=INK)
    fig.text(0.06, 0.958,
             f'Clock $s=u/u_{{\\min}}$, $u=t-t_0-\\tau/2$, $u_{{\\min}}={UMIN[r]}$.  Input $\\dot w_0$ (rate step, $\\tau=0.01$, $\\Delta A=0.5^\\circ$) starts at '
             f'$u=-\\tau/2$ and is constant from $u=\\tau/2=0.005$ ($s_\\tau={s_tau(r):.3f}$).',
             fontsize=8, color=MUTED, ha='left', va='top')
    if extra: fig.text(0.06, 0.936, extra, fontsize=8, color=MUTED, ha='left', va='top')

def kernel_strip(fig, rect, rs, svals):
    ax = fig.add_axes(rect)
    for r in rs:
        d = data(r); u, A = d['kern'][:, 0], d['kern'][:, 1]; s = u / UMIN[r]; m = (s > 0) & (u < 0.49)          # input switches off at u = 0.495
        col = {200: '#e56a5d', 300: '#cc4778'}[r]
        ax.plot(s[m], A[m] / d['Amin'], color=col, lw=1.3, label=f'Re {r}')
        for i, sv in enumerate(svals):
            ax.plot(sv, np.interp(sv * UMIN[r], u, A) / d['Amin'], 'o', ms=3.5, color=col, mec='white', mew=0.6, zorder=4)
        ax.axvline(s_tau(r), color=col, lw=0.8, ls=':')
    for i, sv in enumerate(svals):
        yv = max(np.interp(sv * UMIN[r], data(r)['kern'][:, 0], data(r)['kern'][:, 1]) / data(r)['Amin'] for r in rs)
        ax.text(sv, min(yv, 1.86) + 0.06, LET[i], ha='center', va='bottom', fontsize=7.5, color=INK)
    ax.set_xlim(0, 5.2); ax.set_ylim(0.9, 2.05); ax.set_xlabel('$s$', color=INK, labelpad=1)
    ax.set_ylabel('$A_c/A_{c,\\min}$', color=INK); ax.tick_params(labelsize=7, colors=MUTED, length=2)
    for sp_ in ax.spines.values(): sp_.set_color('#999999'); sp_.set_linewidth(0.6)
    ax.grid(alpha=0.25, lw=0.5)
    ax.legend(fontsize=7, frameon=False, loc='upper right')
    ax.text(0.995, 0.06, 'dotted line: $s_\\tau$ (input constant from here); letters: panels', transform=ax.transAxes, ha='right', fontsize=7, color=MUTED)
    return ax

def panel_A(ax, r, s):
    om = field(r, 'om', s); Q = field(r, 'Q', s); u = field(r, 'up', s, 0); v = field(r, 'up', s, 1)
    nrm = SymLogNorm(OMLIN, vmin=-OMLIM, vmax=OMLIM, base=10)
    ax.pcolormesh(XG, YG, om, cmap='RdBu_r', norm=nrm, alpha=0.28, shading='auto', rasterized=True)
    im = ax.pcolormesh(XG, YG, np.where(Q > QTHR, om, np.nan), cmap='RdBu_r', norm=nrm, shading='auto', rasterized=True)
    ax.contour(XG, YG, np.nan_to_num(Q, nan=-1), [QTHR], colors=[INK], linewidths=0.4)
    ax.streamplot(XG, YG, u, v, density=1.3, linewidth=0.45, color='#555555', arrowsize=0.55, broken_streamlines=True)
    plate(ax); return im

def sheet_A(r):
    fig, axs = plt.subplots(3, 3, figsize=(11.5, 8.0)); fig.subplots_adjust(left=0.06, right=0.9, top=0.72, bottom=0.06, wspace=0.05, hspace=0.1)
    header(fig, r, "disturbance field: $Q'>Q_{\\rm thr}$ coloured by $\\omega'$, streamlines of $u'$",
           f"$u'=U-U_{{\\rm base}}-(0,w)$ (lab frame), scaled by $\\dot w_0 u_{{\\min}}$; $Q_{{\\rm thr}}={QTHR}\\,(\\dot w_0u_{{\\min}})^2$; faint colour: $\\omega'$ where $Q'\\leq Q_{{\\rm thr}}$.")
    kernel_strip(fig, [0.06, 0.765, 0.84, 0.125], [r], SVALS)
    for i, s in enumerate(SVALS):
        ax = axs.flat[i]; im = panel_A(ax, r, s); style(ax, r, s, LET[i], i >= 6, i % 3 == 0)
    cax = fig.add_axes([0.915, 0.15, 0.012, 0.45]); cb = fig.colorbar(im, cax=cax)
    cb.set_label("$\\omega'/(\\dot w_0 u_{\\min})$  (symlog)", color=INK); cb.ax.tick_params(labelsize=7, colors=MUTED)
    save(fig, f'A_Qomega_re{r}')

def ftle_data(r):
    return np.load(f'{HERE}/ftle_re{r}.npz')

def dlim(r, kind='bwd'):
    f = ftle_data(r); d = (f[kind] - f[f'base_{kind}'][None]) / vscale(r)
    return float(np.nanpercentile(np.abs(d), 99.5))
DLIN = 0.1          # symlog linear range of Delta FTLE/(wdot0 u_min)

def panel_F(ax, r, s, kind, lim):
    f = ftle_data(r); i = list(f['s']).index(s); x, y = f['x'], f['y']
    base = f[f'base_{kind}']; d = (f[kind][i] - base) / vscale(r)
    im = ax.pcolormesh(x, y, d, cmap='RdBu_r', norm=SymLogNorm(DLIN, vmin=-lim, vmax=lim, base=10), shading='auto', rasterized=True)
    ax.contour(x, y, base, [np.nanpercentile(base, 90)], colors=['#777777'], linewidths=0.35)
    plate(ax); return im, np.isfinite(d).any()

def sheet_F(r, kind):
    f = ftle_data(r); T = float(f['Tb'] if kind == 'bwd' else f['Tf']); lim = dlim(r, kind)
    svals = [s for k, s in enumerate(f['s']) if np.isfinite(f[kind][k]).any()]
    fig, axs = plt.subplots(3, 3, figsize=(11.5, 8.0)); fig.subplots_adjust(left=0.06, right=0.9, top=0.72, bottom=0.06, wspace=0.05, hspace=0.1)
    name = 'backward (attracting)' if kind == 'bwd' else 'forward (repelling)'
    header(fig, r, f'{name} FTLE change, total velocity',
           f'$\\Delta$FTLE = FTLE$(t)-$FTLE$_{{\\rm base}}$, scaled by $\\dot w_0u_{{\\min}}$; $T={T/UMIN[r]:+g}\\,u_{{\\min}}$ ({T:+.4f}); grey: base-flow FTLE, 90th percentile.')
    kernel_strip(fig, [0.06, 0.765, 0.84, 0.125], [r], [float(s) for s in svals])
    im = None
    for k, ax in enumerate(axs.flat):
        if k < len(svals):
            im, _ = panel_F(ax, r, float(svals[k]), kind, lim); style(ax, r, float(svals[k]), LET[k], k >= 6, k % 3 == 0)
        else:
            ax.axis('off'); ax.text(0.5, 0.5, f'not covered:\n$t+T>0.6$ (end of dense window)', ha='center', va='center', color=MUTED, fontsize=8, transform=ax.transAxes)
    cax = fig.add_axes([0.915, 0.15, 0.012, 0.45]); cb = fig.colorbar(im, cax=cax, extend='both')
    cb.set_label('$\\Delta$FTLE$/(\\dot w_0 u_{\\min})$  (symlog)', color=INK); cb.ax.tick_params(labelsize=7, colors=MUTED)
    save(fig, f'{"B" if kind == "bwd" else "C"}_dFTLE_{kind}_re{r}')

def ref_base():
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 5.4)); fig.subplots_adjust(left=0.06, right=0.9, top=0.86, bottom=0.08, wspace=0.05, hspace=0.12)
    fig.suptitle('Steady base flow (0°) FTLE, total velocity: reference for the $\\Delta$FTLE sheets', x=0.06, ha='left', fontsize=10.5, color=INK)
    for j, r in enumerate((200, 300)):
        f = ftle_data(r)
        for i, kind in enumerate(('bwd', 'fwd')):
            ax = axs[i, j]; b = f[f'base_{kind}']; T = float(f['Tb'] if kind == 'bwd' else f['Tf'])
            im = ax.pcolormesh(f['x'], f['y'], b, cmap='magma', vmin=0, vmax=np.nanpercentile(b, 99.5), shading='auto', rasterized=True)
            plate(ax); ax.set_xlim(VIEW[0], VIEW[1]); ax.set_ylim(VIEW[2], VIEW[3]); ax.set_aspect('equal')
            ax.tick_params(labelsize=7, colors=MUTED, length=2)
            if i == 0: ax.set_xticklabels([])
            else: ax.set_xlabel('$x/c$')
            if j == 1: ax.set_yticklabels([])
            else: ax.set_ylabel('$y/c$')
            ax.text(0.015, 0.965, f'Re {r}, {"backward" if kind == "bwd" else "forward"}, $T={T/UMIN[r]:+g}\\,u_{{\\min}}$',
                    transform=ax.transAxes, va='top', fontsize=8, bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none', alpha=0.85))
            fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01).ax.tick_params(labelsize=7, colors=MUTED)
    save(fig, 'R_base_FTLE')

def compare():
    sv = (0.25, 1, 2, 3.9)
    for tag, fn in (('A', None), ('B', 'bwd')):
        fig, axs = plt.subplots(2, 4, figsize=(13.5, 4.6)); fig.subplots_adjust(left=0.05, right=0.91, top=0.8, bottom=0.1, wspace=0.05, hspace=0.1)
        what = "$Q'>Q_{\\rm thr}$ coloured by $\\omega'$, streamlines of $u'$" if fn is None else 'backward $\\Delta$FTLE ($T=-2u_{\\min}$)'
        fig.suptitle(f'Re 200 vs Re 300 at equal $s=u/u_{{\\min}}$: {what}', x=0.05, ha='left', fontsize=10.5, color=INK)
        fig.text(0.05, 0.9, f'$u_{{\\min}}$ = 0.1241 (Re 200), 0.0967 (Re 300); input constant from $s_\\tau$ = {s_tau(200):.3f} / {s_tau(300):.3f}; '
                 'all quantities scaled by $\\dot w_0u_{\\min}$; colour scales symlog, as on the full sheets.', fontsize=8, color=MUTED)
        for i, r in enumerate((200, 300)):
            lim = dlim(r) if fn else None
            for j, s in enumerate(sv):
                ax = axs[i, j]
                im = panel_A(ax, r, s) if fn is None else panel_F(ax, r, s, fn, lim)[0]
                style(ax, r, s, f'Re {r}:', i == 1, j == 0, paren=False)
            cax = fig.add_axes([0.92, 0.55 - 0.44 * i, 0.008, 0.3]); cb = fig.colorbar(im, cax=cax)
            cb.ax.tick_params(labelsize=6.5, colors=MUTED)
            cb.set_label("$\\omega'$" if fn is None else '$\\Delta$FTLE', fontsize=7.5)
        save(fig, f'X_compare_{tag}')


# ---------------- full (total) velocity, plate frame ----------------
from foammesh import Mesh2D
from ridges import ridge_segments
from scipy.spatial import cKDTree
_M = {}
QTHR_T, OMLIM_T, OMLIN_T = 1.0, 100.0, 0.1
def total(r, s):
    """Total plate-frame U, omega, Q on the plotting grid at s (U interpolated in time, then the LSQ gradient)."""
    if r not in _M: _M[r] = Mesh2D(CASE[r]); _M[r].lsq_operator()
    d = data(r); t = d['t']; ts = t_of_s(s, r); assert t[0] <= ts <= t[-1] + 1e-12
    k1 = int(np.clip(np.searchsorted(t, ts), 1, len(t) - 1)); k0 = k1 - 1; a = (ts - t[k0]) / (t[k1] - t[k0])
    U = ((1 - a) * d['z']['U'][k0] + a * d['z']['U'][k1]).astype(float); g = _M[r].grad(U, 0.0)
    ux, uy, vx, vy = g[:, 0, 0], g[:, 0, 1], g[:, 1, 0], g[:, 1, 1]
    om = vx - uy; Q = -0.5 * (ux**2 + vy**2 + 2 * uy * vx); wo = d['wo']; z0 = np.zeros(len(wo))
    gi = lambda f, wall: np.where(d['ok'], d['A'] @ np.r_[f, wall], np.nan).reshape(d['shape'])
    return gi(U[:, 0], z0), gi(U[:, 1], z0), gi(om, om[wo]), gi(Q, Q[wo])

def panel_D(ax, r, s):
    u, v, om, Q = total(r, s); nrm = SymLogNorm(OMLIN_T, vmin=-OMLIM_T, vmax=OMLIM_T, base=10)
    ax.pcolormesh(XG, YG, om, cmap='RdBu_r', norm=nrm, alpha=0.28, shading='auto', rasterized=True)
    im = ax.pcolormesh(XG, YG, np.where(Q > QTHR_T, om, np.nan), cmap='RdBu_r', norm=nrm, shading='auto', rasterized=True)
    ax.contour(XG, YG, np.nan_to_num(Q, nan=-1), [QTHR_T], colors=[INK], linewidths=0.4)
    ax.streamplot(XG, YG, u, v, density=2.2, linewidth=0.4, color='#444444', arrowsize=0.5, broken_streamlines=True)
    plate(ax); return im

def sheet_D(r):
    fig, axs = plt.subplots(3, 3, figsize=(11.5, 8.0)); fig.subplots_adjust(left=0.06, right=0.9, top=0.72, bottom=0.06, wspace=0.05, hspace=0.1)
    header(fig, r, "full velocity (plate frame): $Q>Q_{\\rm thr}$ coloured by $\\omega$, streamlines of $U$",
           f"Total field $U=U_{{\\rm base}}+u'+(0,w)$ in the plate (body-fixed) frame, freestream $(1,w(t))$; units $U_\\infty$, $c$; "
           f"$Q_{{\\rm thr}}={QTHR_T:g}\\,(U_\\infty/c)^2$; faint colour: $\\omega$ where $Q\\leq Q_{{\\rm thr}}$.")
    kernel_strip(fig, [0.06, 0.765, 0.84, 0.125], [r], SVALS)
    for i, s in enumerate(SVALS):
        ax = axs.flat[i]; im = panel_D(ax, r, s); style(ax, r, s, LET[i], i >= 6, i % 3 == 0)
    cax = fig.add_axes([0.915, 0.15, 0.012, 0.45]); cb = fig.colorbar(im, cax=cax)
    cb.set_label('$\\omega\\,c/U_\\infty$  (symlog)', color=INK); cb.ax.tick_params(labelsize=7, colors=MUTED)
    save(fig, f'D_total_re{r}')

# ---------------- FTLE ridges ----------------
RCOL = {'bwd': '#1f5fa8', 'fwd': '#d9730d'}
RPAR = dict(pct=75, sigma=1.5, curv=0.5, min_len=0.02)
_R = {}
def ridges(r, kind, i=None):
    key = (r, kind, i)
    if key not in _R:
        f = ftle_data(r); F = f[f'base_{kind}'] if i is None else f[kind][i]
        _R[key] = ridge_segments(f['x'], f['y'], F, **RPAR) if np.isfinite(F).any() else []
    return _R[key]

def shift(segs, base):
    if not segs or not base: return np.nan, np.nan
    P = np.vstack(segs); B = np.vstack(base)
    B = np.vstack([np.linspace(p, q, 6) for a in base for p, q in zip(a[:-1], a[1:])])   # densify base polylines
    d, _ = cKDTree(B).query(P); return float(np.median(d)), float(np.percentile(d, 95))

def panel_E(ax, r, s, show_shift=True):
    f = ftle_data(r); i = list(f['s']).index(s); txt = []
    for kind in ('bwd', 'fwd'):
        for p in ridges(r, kind): ax.plot(p[:, 0], p[:, 1], color='#9a9a9a', lw=0.7, ls=(0, (2, 1.5)), zorder=2)
    for kind in ('bwd', 'fwd'):
        segs = ridges(r, kind, i)
        for p in segs: ax.plot(p[:, 0], p[:, 1], color=RCOL[kind], lw=1.0, zorder=3)
        if segs:
            m, q = shift(segs, ridges(r, kind)); txt.append(f'{"att." if kind == "bwd" else "rep."} shift: median {m:.4f}, 95% {q:.4f}')
        else: txt.append(f'{"att." if kind == "bwd" else "rep."}: not covered ($t+T>0.6$)')
    plate(ax)
    if show_shift:
        ax.text(0.015, 0.03, '\n'.join(txt), transform=ax.transAxes, fontsize=6.5, color=MUTED, va='bottom',
                bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none', alpha=0.85), zorder=10)

def ridge_legend(fig, y=0.03):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=RCOL['bwd'], lw=1.2), Line2D([], [], color=RCOL['fwd'], lw=1.2), Line2D([], [], color='#9a9a9a', lw=0.9, ls=(0, (2, 1.5)))]
    fig.legend(h, ['attracting ridges (backward FTLE, $T=-2u_{\\min}$)', 'repelling ridges (forward FTLE, $T=+u_{\\min}$)', 'same ridges of the steady base flow'],
               loc='lower center', ncol=3, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0))

def sheet_E(r):
    fig, axs = plt.subplots(3, 3, figsize=(11.5, 8.2)); fig.subplots_adjust(left=0.06, right=0.97, top=0.72, bottom=0.1, wspace=0.05, hspace=0.1)
    header(fig, r, 'FTLE ridges (Lagrangian coherent structures) of the full velocity',
           f'Second-derivative ridges of FTLE (Gaussian $\\sigma$ = {RPAR["sigma"]} seed spacing, FTLE above its {RPAR["pct"]}th percentile, '
           f'$\\lambda_{{\\min}}(\\nabla^2$FTLE$)<-{RPAR["curv"]}\\times$median); shift = distance to the nearest base ridge, in $c$.')
    kernel_strip(fig, [0.06, 0.765, 0.84, 0.125], [r], SVALS)
    for i, s in enumerate(SVALS):
        ax = axs.flat[i]; panel_E(ax, r, float(s)); style(ax, r, float(s), LET[i], i >= 6, i % 3 == 0)
    ridge_legend(fig); save(fig, f'E_ridges_re{r}')

def compare_E():
    sv = (0.25, 1, 2, 3.9)
    fig, axs = plt.subplots(2, 4, figsize=(13.5, 4.9)); fig.subplots_adjust(left=0.05, right=0.98, top=0.82, bottom=0.17, wspace=0.05, hspace=0.1)
    fig.suptitle('Re 200 vs Re 300 at equal $s=u/u_{\\min}$: FTLE ridges of the full velocity', x=0.05, ha='left', fontsize=10.5, color=INK)
    fig.text(0.05, 0.91, f'$u_{{\\min}}$ = 0.1241 (Re 200), 0.0967 (Re 300); input constant from $s_\\tau$ = {s_tau(200):.3f} / {s_tau(300):.3f}; '
             'FTLE times $T$ scale with $u_{\\min}$.', fontsize=8, color=MUTED)
    for i, r in enumerate((200, 300)):
        for j, s in enumerate(sv):
            ax = axs[i, j]; panel_E(ax, r, s, show_shift=False); style(ax, r, s, f'Re {r}:', i == 1, j == 0, paren=False)
    ridge_legend(fig); save(fig, 'X_compare_E')

def save(fig, name):
    fig.savefig(f'{FIG}/{name}.pdf'); fig.savefig(f'{FIG}/{name}.png', dpi=300); plt.close(fig); print('saved', name)

if __name__ == '__main__':
    what = sys.argv[1:] or ['A', 'B', 'C', 'D', 'E', 'R', 'X']
    for r in (200, 300):
        if 'A' in what: sheet_A(r)
        if 'D' in what: sheet_D(r)
        if 'E' in what: sheet_E(r)
        if 'B' in what: sheet_F(r, 'bwd')
        if 'C' in what: sheet_F(r, 'fwd')
    if 'R' in what: ref_base()
    if 'X' in what: compare(); compare_E()
