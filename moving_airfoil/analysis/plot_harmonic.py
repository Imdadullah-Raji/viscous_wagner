#!/usr/bin/env python3
"""Figure for predict_harmonic.py: (a, b) the viscous frequency response against the thin airfoil (Theodorsen), each
normalised by its own quasi-steady lift slope; (c) the blind time-domain prediction for the k = 0.5 test case.
-> analysis/figs/harmonic_prediction.png"""
import numpy as np, os, math, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); k0 = sys.argv[1] if len(sys.argv) > 1 else '0.5'
d = np.loadtxt(os.path.join(H, 'harmonic', 'H_viscous.dat')); p = np.load(os.path.join(H, 'harmonic', f'prediction_k{k0}.npz'))
ainf = np.load(os.path.join(H, 'deconv', 'fit.npz'))['Ac'][-1]
C1, C2, INK, MUTE = '#2a78d6', '#eb6834', '#2b2b2b', '#8a8a85'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': MUTE, 'axes.labelcolor': INK, 'xtick.color': MUTE, 'ytick.color': MUTE})
fig = plt.figure(figsize=(11, 6.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1])
a, b, c = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])

k = d[:, 0]; hv = d[:, 1] + 1j * d[:, 2]; ht = d[:, 7] + 1j * d[:, 8]
for ax, yv, yt, lab in ((a, np.abs(hv) / ainf, np.abs(ht) / (2 * math.pi), '|H| / A$_\\infty$'),
                        (b, np.degrees(np.angle(hv)), np.degrees(np.angle(ht)), 'phase of H (deg, + = lift leads)')):
    ax.plot(k, yv, color=C1, lw=2, marker='o', ms=4, label='viscous, Re 500 (from the plunge ramps)')
    ax.plot(k, yt, color=C2, lw=2, marker='o', ms=4, label='thin airfoil: i$\\omega\\pi$/2 + 2$\\pi$C(k)')
    ax.set_xscale('log'); ax.set_xlabel('reduced frequency k = $\\omega$c/2U'); ax.set_ylabel(lab)
    ax.axvline(float(k0), color=MUTE, lw=0.8, ls=':'); ax.grid(alpha=0.25, lw=0.6)
a.set_title('(a) lift amplitude per unit incidence, over its quasi-steady value', fontsize=10, color=INK, loc='left')
b.set_title('(b) lift phase', fontsize=10, color=INK, loc='left')
a.legend(frameon=False, loc='upper left', fontsize=9)
b.text(float(k0) * 1.08, b.get_ylim()[0] + 5, f'test case k = {k0}', color=MUTE, fontsize=8.5)

t, P, i = p['t'], p['P'], int(p['ich'])
V = math.tan(math.radians(0.5))
c.plot(t, ainf * V * p['s'], color=MUTE, lw=1.2, ls=(0, (4, 3)), label='quasi-steady  A$_\\infty$·v(t)')
c.fill_between(t, P.min(0), P.max(0), color=C1, alpha=0.25, lw=0)
c.plot(t, P[i], color=C1, lw=2, label='predicted lift (blind; CFD not yet run)')
c.set_xlim(0, 40); c.set_ylim(-0.05, 0.062); c.set_xlabel('t  (convective times)'); c.set_ylabel('C$_L$ (wind axes)'); c.grid(alpha=0.25, lw=0.6)
c.set_title(f'(c) test case: plunge v(t) = tan(0.5°)·e(t)·sin(t − 0.1),  k = {k0},  envelope e over one period',
            fontsize=10, color=INK, loc='left')
c.legend(frameon=False, loc='upper right', fontsize=9, ncol=2)
fig.tight_layout(); out = os.path.join(os.environ.get('FIG_OUT') or os.path.join(H, 'figs'), 'harmonic_prediction.png'); fig.savefig(out, dpi=150); print(out)
