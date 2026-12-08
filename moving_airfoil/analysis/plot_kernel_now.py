#!/usr/bin/env python3
"""The viscous circulatory kernel A_c(u) of the Re 500 zero-thickness plate as it stands (2026-12-08), against Wagner.

Sources (all per radian of incidence, u = age since the step):
  - F2 rate step (cfd-test, wall-refined): direct readings (dC_L/dt)/vdot0, u = 2e-4 .. 0.0195.
    Mesh-converged (F1 vs F2 within 1 %) only for u >~ 1.5e-3; dashed below.
  - E800 R5 rate step: direct readings, u = 0.005 .. 0.45 (its acceleration stops at u = 0.5).
  - Deconvolved kernel from the five plunge ramps (analysis/deconv/fit.npz): u >= 0.1, dashed 0.05-0.1.
  - Wagner, exact: 2*pi*Phi(2u) (analysis/wagner_exact.py).
  Panel (c): local exponent p = -dlnA/dlnu (ratio-1.25 grid, as early_resolve.py) with the EARLY_RESOLVE_DESIGN §5 thresholds.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/plot_kernel_now.py  ->  analysis/figs/kernel_now.png
"""
import os, sys, io, contextlib, math
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from wagner_exact import phi
with contextlib.redirect_stdout(io.StringIO()):
    import early_resolve as er

BLUE, ORANGE, AQUA, GRAY, INK, INK2 = '#257de0', '#f47230', '#00b894', '#8a8a8a', '#191919', '#666666'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})

UMIN = 1.5e-3                                    # smallest mesh-converged age (EARLY_RESOLVE_DESIGN.md §7)
AF2 = er.R['F2'][0]; uf = np.geomspace(2e-4, 0.0195, 200); af = AF2(uf)
AR5 = er.R['E800 R5'][0]; ur = np.geomspace(5e-3, 0.45, 120); ar = AR5(ur)   # R5 holds its acceleration only to u = 0.5
fz = np.load(os.path.join(HERE, 'deconv', 'fit.npz')); nod, Ac, lo, hi = fz['nodes'], fz['Ac'], fz['Ac_lo'], fz['Ac_hi']
uw = np.geomspace(1e-4, 40, 400); aw = 2 * math.pi * np.array([phi(2 * u) for u in uw])
ainf = Ac[-1]

def pexp(A, u0, u1):                             # p = -dlnA/dlnu on a grid of ratio 1.25 (as early_resolve.py)
    n = int(round(math.log(u1 / u0) / math.log(1.25))) + 1; uu = np.geomspace(u0, u1, n)
    return uu, -np.gradient(np.log(A(uu)), np.log(uu))

fig = plt.figure(figsize=(11.5, 6.6))
gs = fig.add_gridspec(2, 2, height_ratios=[2.1, 1], hspace=0.16, wspace=0.22)
ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[:, 1])]
for k, a in enumerate(ax):
    log = k == 0
    a.plot(uw, aw, color=GRAY, lw=1.5, ls='--', label=r'Wagner (exact), $2\pi\Phi(2u)$')
    a.axhline(2 * math.pi, color=GRAY, lw=0.6, ls=':')
    m = nod >= 0.1; md = (nod >= 0.05) & (nod <= 0.1)
    a.fill_between(nod[m], lo[m], hi[m], color=ORANGE, alpha=0.18, lw=0)
    a.plot(nod[m], Ac[m], color=ORANGE, lw=2, label='deconvolved, 5 plunge ramps')
    a.plot(nod[md], Ac[md], color=ORANGE, lw=2, ls=':')
    if log: a.plot(ur, ar, color=AQUA, lw=2, label='rate step E800 R5')
    if log:
        c = uf >= UMIN
        a.plot(uf[c], af[c], color=BLUE, lw=2, label='rate step F2 (wall-refined)')
        a.plot(uf[~c], af[~c], color=BLUE, lw=2, ls='--', label='F2, not mesh-converged')
        a.axvline(UMIN, color=INK2, lw=0.6, ls=':')
        a.text(UMIN * 1.08, 30, r'mesh-converged $\rightarrow$', color=INK2, fontsize=8, va='top')
        a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(1.5e-4, 50); a.set_ylim(0.9, 40)
        a.text(60 * 0.8, 2 * math.pi * 1.04, r'$2\pi$', color=GRAY, fontsize=9, ha='right')
        a.set_title('(a) log–log; mesh-converged right of the dotted line',
                    fontsize=10, color=INK, loc='left')
        a.legend(frameon=False, fontsize=8.5, loc='upper right')
    else:
        a.set_xlim(0, 40); a.set_ylim(0, 7)
        a.text(39, ainf - 0.35, f'viscous final {ainf:.3f} = {ainf / 2 / math.pi:.2f}·2π', color=ORANGE,
               fontsize=8.5, ha='right', va='top')
        a.text(39, 2 * math.pi + 0.12, r'$2\pi$', color=GRAY, fontsize=9, ha='right')
        a.text(12, 4.55, 'viscous kernel', color=ORANGE, fontsize=9)
        a.text(12, 6.3, 'Wagner', color=GRAY, fontsize=9)
        a.set_title('(b) linear: 15–41 % below Wagner, settling faster', fontsize=10, color=INK, loc='left')
    if not log: a.set_xlabel('age since step  $u$  (chords travelled)')
    a.set_ylabel(r'$A_c(u)$  [per rad]')
    a.grid(color='#e6e6e6', lw=0.5)
ax[0].tick_params(labelbottom=False)
c = fig.add_subplot(gs[1, 0], sharex=ax[0])
for name, col, lw, lab in (('F1', INK2, 1.2, 'F1'), ('F2', BLUE, 2, 'F2 (finer)')):
    uu, pp = pexp(er.R[name][0], 2.5e-4, 0.019); ok = uu >= UMIN
    c.plot(uu[ok], pp[ok], color=col, lw=lw, label=lab); c.plot(uu[~ok], pp[~ok], color=col, lw=lw, ls='--')
uu, pp = pexp(AR5, 5e-3, 0.4); c.plot(uu, pp, color=AQUA, lw=2, label='E800 R5')
for y, t in ((0.40, 'rule: singular if p ≥ 0.40, steady'), (0.25, 'rule: finite if p ≤ 0.25, falling')):
    c.axhline(y, color=INK2, lw=0.6, ls=':'); c.text(45, y + 0.02, t, ha='right', color=INK2, fontsize=7.5, va='bottom')
c.axhline(0, color=INK2, lw=0.5)
c.axvline(UMIN, color=INK2, lw=0.6, ls=':')
c.set_ylim(-0.25, 0.8); c.set_ylabel(r'$p(u) = -\mathrm{d}\ln A_c/\mathrm{d}\ln u$')
c.set_xlabel('age since step  $u$  (chords travelled)')
c.set_title('(c) local exponent: F1, F2 agree only right of the dotted line',
            fontsize=9.5, color=INK, loc='left', pad=3)
c.legend(frameon=False, fontsize=8, loc='lower right', ncol=3, bbox_to_anchor=(1.0, 0.0)); c.grid(color='#e6e6e6', lw=0.5)
fig.suptitle('Circulatory indicial kernel, zero-thickness plate, Re 500 (state 2026-12-08)', color=INK, fontsize=11)
out = os.path.join(HERE, 'figs', 'kernel_now.png'); fig.savefig(out, dpi=170, bbox_inches='tight'); print(out)
