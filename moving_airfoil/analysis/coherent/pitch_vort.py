#!/usr/bin/env python3
"""pitch_vort.py (2026-12-31): disturbance vorticity of the mid-chord pitch rate step PS0.01-x50, Re 200/300/400, from the dense
fields (every 0.0025, t = 0.1..0.6), drawn like the plunge sheets of fig_zoom.py.

Kinematics: theta(t) = (dA/Tr) [F(t-t0) - F(t-t0-Tr)], dA = 0.5 deg, nose-up; the whole mesh rotates rigidly (clockwise) about
x = 0.5 (checked: points(t) = R(theta) points(0) to 1e-14).  U is the inertial (absolute) velocity.
Plate coordinates: cell positions are the theta = 0 mesh (constant/polyMesh); velocity components are rotated into plate axes,
  u_p = U_x cos th - U_y sin th,  v_p = U_x sin th + U_y cos th   (freestream (1,0) -> (cos th, sin th): flow from below, as in
  the plunge plate frame (1, w)).  The 2-D vorticity is a scalar, so omega from these is the absolute vorticity.
Disturbance: D = U_p(t) - U_p(t0) (each run minus its own pre-onset base).  Gradient: foammesh least squares with the plate
  face value of D = (0, -thetadot (x - 1/2)) (rigid rotation; base 0).  omega' = dDv/dx - dDu/dy.
Sheets (figs/):
  Zp_omega_th_re{r}:   omega'_pitch / theta(t)  (per unit current angle; theta plays the role of w in Z_omega_w_re{r}),
                       SAME linear range +-120 c^-1 and contours as the plunge sheets, so the two can be laid side by side.
  Zp_omega_rate_re{r}: (omega'_pitch - omega'_plunge) / thetadot0 : the pitch-rate part (the field of the kernel B), with the plunge
                       twin HS0.01 (same mesh cell-for-cell, cache_re{r}.npz) at the same t.  One range for all panels and Re.
Panels at s = SVALS (t <= 0.595, before the rate switch-off at t = 0.6)."""
import os, sys, math, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fluidfoam import readvector
from foammesh import Mesh2D
from plate_field import PlateTri
from cs_common import *
INK, MUTED = '#222222', '#666666'
plt.rcParams.update({'font.size': 8.5, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
FIG = f'{HERE}/figs'; ZV = (-0.1, 1.4, -0.15, 0.15); H = 0.001
XG = np.arange(ZV[0], ZV[1] + H / 2, H); YG = np.arange(ZV[2], ZV[3] + H / 2, H); X, Y = np.meshgrid(XG, YG)
LIM_TH, LEV = 120.0, (5, 20)
DA = math.radians(0.5); THD0 = DA / TR
PS = {r: f'{MA}/re{r}/results_B/PS0.01-x50' for r in (200, 300, 400)}

def dF(u):
    u = np.asarray(u, float); X_ = np.clip(u / TAU, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= TAU, 1.0, X_**3 * (6 * X_**2 - 15 * X_ + 10)))
def theta(t): return DA / TR * (F(np.asarray(t) - T0) - F(np.asarray(t) - T0 - TR))
def thetadot(t): return DA / TR * (dF(np.asarray(t) - T0) - dF(np.asarray(t) - T0 - TR))

class Grad:
    def __init__(self, case):
        M = Mesh2D(case); M.lsq_operator(); self.M = M
        wf = np.concatenate([np.arange(*(lambda s, n: (s, s + n))(*M.bnd[p])) for p in ('plate_upper', 'plate_lower')])
        self.xw = M.face_centres(wf)[:, 0]; assert np.array_equal(M.own[wf], M.wall_own)
        self.Wd = M._w_wall[:, None] * M.wall_d
    def omega(self, D, wall):
        """D (nc,2), wall (nw,2) values on the plate faces -> vorticity dDv/dx - dDu/dy."""
        M = self.M; g = M.grad(D, 0.0)                                        # wall value 0, then add the wall-value term
        b = np.zeros((M.nc, 2, 2)); np.add.at(b, M.wall_own, wall[:, :, None] * self.Wd[:, None, :])
        g = g + np.einsum('cij,ckj->cki', M.Minv, b)
        return g[:, 1, 0] - g[:, 0, 1]

def pitch_omega(r, G, tt):
    rd = lambda d: np.array(readvector(PS[r], d, 'U', verbose=False))[:2].T
    def Up(d, th):
        U = rd(d); c, s_ = math.cos(th), math.sin(th)
        return np.column_stack([U[:, 0] * c - U[:, 1] * s_, U[:, 0] * s_ + U[:, 1] * c])
    Ub = Up('0.1', 0.0); D = Up(f'{tt:g}', float(theta(tt))) - Ub
    wall = np.column_stack([np.zeros_like(G.xw), -float(thetadot(tt)) * (G.xw - 0.5)])
    return G.omega(D, wall)

def fields(r):
    z = np.load(f'{HERE}/cache_re{r}.npz'); t = z['t']; G = Grad(PS[r])
    assert np.array_equal(G.M.wall_own, z['wall_own'])
    pt = PlateTri(z['C'], z['wall_xy'], len(z['wall_own']) // 2, z['wall_own']); A, ok = pt.interp_matrix(X, Y); wo = z['wall_own']
    cache = {}
    def om_p(k):
        if k not in cache: cache[k] = pitch_omega(r, G, t[k])
        return cache[k]
    out = []
    for s in SVALS:
        ts = t_of_s(s, r)
        if ts > 0.595 + 1e-9: continue
        k1 = int(np.clip(np.searchsorted(t, ts), 1, len(t) - 1)); k0 = k1 - 1; a = (ts - t[k0]) / (t[k1] - t[k0])
        fp = (1 - a) * om_p(k0) + a * om_p(k1)
        fh = ((1 - a) * z['om'][k0] + a * z['om'][k1]).astype(float) * vscale(r)
        g = lambda f: np.where(ok, A @ np.r_[f, f[wo]], np.nan).reshape(X.shape)
        out.append(dict(s=s, th=float(theta(ts)), P=g(fp), R=g((fp - fh) / THD0)))
    return out

def sheet(r, F_, kind, lim):
    n = len(F_); fig, axs = plt.subplots(n, 1, figsize=(8.6, 1.58 * n + 0.0)); fig.subplots_adjust(left=0.08, right=0.84, top=1 - 1.1 / (1.58 * n), bottom=0.04, hspace=0.12)
    if kind == 'th':
        title = "$\\omega'/\\theta(t)$: disturbance vorticity per unit current pitch angle"
        sub = (f"ONE linear range for all panels: $\\pm${LIM_TH:g} $c^{{-1}}$, the same as the plunge sheets Z_omega_w (with $\\theta$ in place of $w/U_\\infty$); "
               f"contours $\\pm${LEV[0]}, $\\pm${LEV[1]} (dashed negative).  Plate coordinates (rotated back by $\\theta$); absolute vorticity.")
        lab = "$\\omega'/\\theta$  ($c^{-1}$)"
    else:
        title = "pitch-rate part $(\\omega'_{\\rm pitch}-\\omega'_{\\rm plunge})/\\dot\\theta_0$ (the field of the kernel $B$)"
        sub = (f"ONE linear range for all panels and Re: $\\pm${lim:g}; contours at $\\pm${lim / 4:g}, $\\pm${lim / 2:g} (dashed negative).  "
               "Plunge twin HS0.01 at the same $t$, same mesh cell for cell; each run minus its own pre-onset base flow.")
        lab = "$\\Delta\\omega'/\\dot\\theta_0$"
    fig.suptitle(f'Mid-chord pitch rate step PS0.01-x50, Re = {r}: {title}', x=0.08, ha='left', y=1 - 0.15 / (1.58 * n), fontsize=10.5, color=INK)
    fig.text(0.08, 1 - 0.45 / (1.58 * n), f"Clock $s=u/u_{{\\min}}$ (plunge $u_{{\\min}}={UMIN[r]}$), $u=t-t_0-\\tau/2$; $\\dot\\theta_0=\\Delta A/T_r$ constant from "
             f"$s_\\tau={s_tau(r):.3f}$; pivot $x=c/2$, nose up.", fontsize=8, color=MUTED, va='top')
    fig.text(0.08, 1 - 0.68 / (1.58 * n), sub, fontsize=8, color=MUTED, va='top', wrap=True)
    for i, d in enumerate(F_):
        ax = axs[i]; g = d['P'] / d['th'] if kind == 'th' else d['R']; L = LIM_TH if kind == 'th' else lim
        lev = LEV if kind == 'th' else (lim / 4, lim / 2)
        im = ax.pcolormesh(XG, YG, g, cmap='RdBu_r', vmin=-L, vmax=L, shading='auto', rasterized=True)
        ax.contour(XG, YG, g, [-lev[1], -lev[0], lev[0], lev[1]], colors=['#333333'], linewidths=0.35, linestyles=['--', '--', '-', '-'])
        ax.plot([0, 1], [0, 0], color='k', lw=1.4, solid_capstyle='butt')
        ax.set_xlim(ZV[0], ZV[1]); ax.set_ylim(ZV[2], ZV[3]); ax.set_aspect('equal'); ax.set_yticks([-0.1, 0, 0.1])
        ax.tick_params(labelsize=7, colors=MUTED, length=2)
        if i < n - 1: ax.set_xticklabels([])
        else: ax.set_xlabel('$x/c$')
        ax.set_ylabel('$y/c$', fontsize=7.5)
        ax.text(1.01, 0.5, f"$s={d['s']:g}$\n$u={d['s']*UMIN[r]:.4f}$\n$\\theta={math.degrees(d['th']):.3f}^\\circ$", transform=ax.transAxes, fontsize=7.5, va='center', color=INK)
    cax = fig.add_axes([0.92, 0.3, 0.012, 0.4]); cb = fig.colorbar(im, cax=cax, extend='both'); cb.set_label(lab); cb.ax.tick_params(labelsize=7, colors=MUTED)
    name = f'Zp_omega_{kind}_re{r}'
    fig.savefig(f'{FIG}/{name}.pdf'); fig.savefig(f'{FIG}/{name}.png', dpi=250); plt.close(fig); print('saved', name, flush=True)

if __name__ == '__main__':
    FF = {}
    for r in (200, 300, 400):
        FF[r] = fields(r); sheet(r, FF[r], 'th', None)
        for d in FF[r]:
            P = d['P'] / d['th']; m = (np.hypot(X, Y) > 0.01) & (np.hypot(X - 1, Y) > 0.01)
            print(f"  Re {r} s {d['s']:<4}: |omega'/theta| 99.5 pct {np.nanpercentile(abs(P[m]), 99.5):7.1f}   rate part 99.5 pct {np.nanpercentile(abs(d['R'][m]), 99.5):7.2f}")
    allR = np.concatenate([np.abs(d['R'][(np.hypot(X, Y) > 0.01) & (np.hypot(X - 1, Y) > 0.01)]) for d in FF[300]])
    lim = float(f"{np.nanpercentile(allR, 99.5):.1g}"); print('rate-part range', lim)
    for r in (200, 300, 400): sheet(r, FF[r], 'rate', lim)
