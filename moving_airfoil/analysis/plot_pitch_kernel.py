#!/usr/bin/env python3
"""Mid-chord pitch (camber) kernel B(u) against the plunge kernel A_c(u), Re 500 zero-thickness plate (2026-12-09).

C_L = A * w0dot + B * thetaddot, w0 = v + theta - a b thetadot.  For pitch about mid-chord (a = 0) the uniform part is
plunge-like (kernel A); B is the extra lift from a unit step in pitch RATE (the camber thetadot (x - 1/2)).
3/4-chord rule: B = (b/2) A_c.   B: P3 (u <= 1) + P1 deconvolution (u > 1), analysis/pitch_kernel_B.npz.
A_c: R10 rate-step reading on the same mesh (u <= 0.1, pitch_B_P3.npz), deconvolved fit beyond.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/plot_pitch_kernel.py -> analysis/figs/pitch_kernel_vs_plunge.png
"""
import os, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from wagner_exact import phi
H = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, GRAY, INK, INK2 = '#257de0', '#f47230', '#8a8a8a', '#191919', '#666666'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
b = 0.5
K = np.load(f'{H}/pitch_kernel_B.npz'); P3 = np.load(f'{H}/pitch_B_P3.npz'); fz = np.load(f'{H}/deconv/fit.npz')
u = np.geomspace(0.01, 39.9, 600)
B = np.interp(u, K['u'], K['B'])
m3 = (P3['u'] > 0) & (P3['u'] <= 1.0)
A = np.where(u <= 0.1, np.interp(u, P3['u'][m3], P3['A_rs'][m3]), np.interp(u, fz['nodes'], fz['Ac']))   # fit agrees to 0.2 % above 0.1; R10 slope has seam spikes
W = 2 * math.pi * np.array([float(phi(2 * x)) for x in u])           # inviscid A_c
Binf, Ainf = B[-1], A[-1]

fig = plt.figure(figsize=(13, 7.6)); gs = fig.add_gridspec(2, 2, hspace=0.32, wspace=0.22)
# (a) both kernels, log u
a = fig.add_subplot(gs[0, 0])
a.plot(u, A, color=ORANGE, lw=2, label=r'plunge  $A_c(u)$')
a.plot(u, B, color=BLUE, lw=2, label=r'pitch (camber)  $B(u)$')
a.plot(u, W, color=ORANGE, lw=1, ls='--', alpha=0.8, label=r'inviscid $A_c = 2\pi\Phi(2u)$')
a.plot(u, W * b / 2, color=BLUE, lw=1, ls='--', alpha=0.8, label=r'inviscid $B = (b/2)\,2\pi\Phi(2u)$')
a.axhline(0, color=INK2, lw=0.5); a.set_xscale('log'); a.set_xlim(0.01, 40); a.set_ylim(-0.6, 7)
a.set_ylabel('kernel  [per rad]'); a.legend(frameon=False, fontsize=8.5, loc='upper right', ncol=1)
a.set_title('(a) plunge and pitch kernels, Re 500 vs inviscid', loc='left', fontsize=10, color=INK)
# (b) B against the 3/4-rule prediction from the measured plunge kernel
c = fig.add_subplot(gs[0, 1])
c.plot(u, B, color=BLUE, lw=2, label=r'$B(u)$ measured')
c.plot(u, b / 2 * A, color=ORANGE, lw=2, ls='--', label=r'¾-chord rule from viscous plunge: $(b/2)A_c$')
c.plot(u, 0.13 * A, color=GRAY, lw=1.3, ls=':', label=r'$0.13\,A_c$  (matches the final value)')
c.axhline(0, color=INK2, lw=0.5); c.set_xscale('log'); c.set_xlim(0.01, 40); c.set_ylim(-0.6, 1.6)
c.set_ylabel(r'$B$  [per rad]'); c.legend(frameon=False, fontsize=8.5, loc='upper left')
c.set_title('(b) pitch kernel vs the ¾-chord rule', loc='left', fontsize=10, color=INK)
# (c) normalised shapes
d = fig.add_subplot(gs[1, 0])
d.plot(u, A / Ainf, color=ORANGE, lw=2, label=r'$A_c/A_c(\infty)$')
d.plot(u, B / Binf, color=BLUE, lw=2, label=r'$B/B(\infty)$')
d.plot(u, W / (2 * math.pi), color=GRAY, lw=1.2, ls='--', label=r'Wagner $\Phi(2u)$ (inviscid, both)')
d.axhline(0, color=INK2, lw=0.5); d.axhline(1, color=INK2, lw=0.5, ls=':')
d.set_xscale('log'); d.set_xlim(0.01, 40); d.set_ylim(-0.7, 1.15); d.set_xlabel('age since step  $u$  (chords)')
d.set_ylabel('normalised by final value'); d.legend(frameon=False, fontsize=8.5, loc='upper left')
d.set_title('(c) shapes, each normalised by its own final value', loc='left', fontsize=10, color=INK)
d.text(0.985, 0.03, f'$A_c(\\infty)$ = {Ainf:.2f}: per rad of incidence,\n   plate held still\n'
       f'$B(\\infty)$ = {Binf:.3f}: per unit $\\dot\\theta c/U$,\n   plate rotating steadily\n'
       'pitch-and-hold ends on $A$ alone:\n   B adds $B(\\infty)\\,\\Delta\\dot\\theta = 0$',
       transform=d.transAxes, ha='right', va='bottom', fontsize=7.8, color=INK2, linespacing=1.25,
       bbox=dict(facecolor='white', edgecolor='#dddddd', boxstyle='round,pad=0.4'))
# (d) ratio
e = fig.add_subplot(gs[1, 1])
e.plot(u, B / (b * A), color=BLUE, lw=2)
e.axhline(0.5, color=GRAY, lw=1, ls='--'); e.text(38, 0.47, 'inviscid ½  (¾-chord point)', ha='right', va='top', color=INK2, fontsize=8.5)
e.axhline(0, color=INK2, lw=0.5)
e.text(38, Binf / (b * Ainf) + 0.03, f'final {Binf/(b*Ainf):.2f}', ha='right', color=INK2, fontsize=8.5)
e.axvspan(1, 40, color=BLUE, alpha=0.05); e.text(1.15, -0.28, 'u > 1: from P1 deconvolution', color=INK2, fontsize=8)
e.set_xscale('log'); e.set_xlim(0.01, 40); e.set_ylim(-0.32, 0.6); e.set_xlabel('age since step  $u$  (chords)')
e.set_ylabel(r'$a_0(u) = B/(b\,A_c)$')
e.set_title('(d) effective rule point (pivot-relative, semichords)', loc='left', fontsize=10, color=INK)
for x in (a, c, d, e): x.grid(color='#e6e6e6', lw=0.5)
fig.suptitle('Mid-chord pitch kernel B vs plunge kernel $A_c$ — zero-thickness plate, Re 500, Δθ = 0.5°', color=INK, fontsize=11)
out = f'{H}/figs/pitch_kernel_vs_plunge.png'; fig.savefig(out, dpi=170, bbox_inches='tight'); print(out)
