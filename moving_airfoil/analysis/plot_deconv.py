#!/usr/bin/env python3
"""Figure for deconvolve.py: (a) A_c(t)/A_c(inf) against Wagner, log time; (b) the blind prediction of T_p = 0.5 and
its residual.  A_c is drawn only where the data determine it: solid from u = 0.1 (+-3 % there, 4 digits from ~0.5),
dashed over 0.05-0.1 (~+-8 %), and NOT AT ALL below 0.05, where every kernel with the same impulse fits equally and any
curve would be the regulariser's choice.  That region is summarised by the one number the data fix, I(0.02).
(The earlier lambda band was dropped: min/max of two fits is not an envelope and did not even contain the curve.)
-> analysis/figs/deconv_indicial.png"""
import numpy as np, os, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); f = np.load(os.path.join(H, 'deconv', 'fit.npz'))
C1, C2, INK, MUTE = '#2a78d6', '#eb6834', '#2b2b2b', '#8a8a85'
os.makedirs(os.path.join(H, 'figs'), exist_ok=True)
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': MUTE, 'axes.labelcolor': INK, 'xtick.color': MUTE, 'ytick.color': MUTE})
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2))

u, A, ainf = f['nodes'], f['Ac'], f['Ac'][-1]; k = u > 0
sol, das = u >= 0.1, (u >= 0.05) & (u <= 0.1)
a.plot(u[sol], A[sol] / ainf, color=C1, lw=2, label=f'viscous, Re 500  (A$_\\infty$ = {ainf:.3f}/rad)')
a.plot(u[das], A[das] / ainf, color=C1, lw=2, ls=(0, (3, 2)), label='viscous, poorly resolved (~$\\pm$8 %)')
a.plot(u[k], f['wagner'][k] / (2 * math.pi), color=C2, lw=2, label='Wagner, thin airfoil  (A$_\\infty$ = 2$\\pi$)')
a.axvspan(u[1], 0.05, color=MUTE, alpha=0.12, lw=0)
a.text(0.0068, 0.97, 'shape not\ndetermined\nby the data;\nonly the\nimpulse I(0.02)', color=MUTE, fontsize=8.5, va='top')
a.set_xscale('log'); a.set_xlim(5e-3, 40); a.set_ylim(0, 1.05); a.grid(alpha=0.25, lw=0.6)
a.set_xlabel('t  (convective times)'); a.set_ylabel('A$_c$(t) / A$_c$($\\infty$)')
uu = np.linspace(0, 0.02, 2001); I02 = float(f['m']) + np.trapz(np.interp(uu, u, A), uu)
a.set_title(f"(a) circulatory indicial response\nearly impulse I(0.02) = m + $\\int_0^{{0.02}}$A$_c$ = {I02:.3f} $\\pm$ 0.003  (thin airfoil 1.634)",
            fontsize=10, color=INK, loc='left')
a.legend(frameon=False, loc='lower right')

t, y, p = f['trow'], f['y_0.5'], f['blind_0.5']; w = t <= 6
b.plot(t[w], y[w], color=INK, lw=2, label='CFD, T$_p$ = 0.5')
b.plot(t[w], p[w], color=C1, lw=2, ls=(0, (4, 3)), label='predicted from T$_p$ = 0.05, 0.1, 0.2, 1')
b.set_xlabel('t'); b.set_ylabel('C$_L$ (wind axes)'); b.grid(alpha=0.25, lw=0.6)
b.set_title('(b) blind prediction of a run\nnot used in the fit', fontsize=10, color=INK, loc='left')
b.legend(frameon=False, loc='lower right')
r = b.inset_axes([0.5, 0.42, 0.46, 0.3])
r.plot(t[w], (p[w] - y[w]) / np.abs(y).max(), color=C1, lw=1.2); r.axhline(0, color=MUTE, lw=0.6)
r.set_title('error / peak', fontsize=8, color=MUTE); r.tick_params(labelsize=7)
for s in ('top', 'right'): r.spines[s].set_visible(False)
fig.tight_layout(); out = os.path.join(H, 'figs', 'deconv_indicial.png'); fig.savefig(out, dpi=150); print(out)
