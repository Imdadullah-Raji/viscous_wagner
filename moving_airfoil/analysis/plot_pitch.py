#!/usr/bin/env python3
"""Figure for predict_pitch.py: top, the predicted C_L of the mid-chord pitch ramps (3/4-chord rule) against the same
kernel driven by theta alone; bottom, the size of the effect under test against the prediction's own spread.
-> analysis/figs/pitch_prediction.png"""
import numpy as np, os, math
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__))
C1, C2, INK, MUTE = '#2a78d6', '#eb6834', '#2b2b2b', '#8a8a85'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': MUTE, 'axes.labelcolor': INK, 'xtick.color': MUTE, 'ytick.color': MUTE})
TPS = (0.5, 1.0)
fig, ax = plt.subplots(2, 2, figsize=(11, 6.6), sharex='col')
for j, Tp in enumerate(TPS):
    p = np.load(os.path.join(H, 'pitch', f'prediction_mid_Tp{Tp}.npz')); t, P, P0, i = p['t'], p['P'], p['P0'], int(p['ich'])
    w = t <= 6; a, b = ax[0, j], ax[1, j]
    a.fill_between(t[w], P.min(0)[w], P.max(0)[w], color=C1, alpha=0.25, lw=0)
    a.plot(t[w], P[i][w], color=C1, lw=2, label='3/4-chord rule  (predicted)')
    a.plot(t[w], P0[i][w], color=C2, lw=1.6, ls=(0, (4, 3)), label='same kernel, no pitch-rate term')
    a.axvspan(0.1, 0.1 + Tp, color=MUTE, alpha=0.10, lw=0)
    a.set_ylabel('C$_L$'); a.grid(alpha=0.25, lw=0.6)
    a.set_title(f'pitch about mid-chord, 0.5° in T$_p$ = {Tp:g}  (ramp shaded)', fontsize=10, color=INK, loc='left')
    eff = np.abs(P[i] - P0[i]); spr = np.ptp(P, 0)
    b.semilogy(t[w], eff[w], color=C1, lw=2, label='effect under test  |rule − no rate term|')
    b.semilogy(t[w], np.maximum(spr[w], 1e-8), color=MUTE, lw=1.2, label='prediction spread (regularisation)')
    b.axhline(1e-4, color=MUTE, lw=0.8, ls=':'); b.text(5.9, 1.25e-4, 'CFD floor after the ramp ~1e-4', color=MUTE,
                                                       fontsize=8, ha='right')
    b.axvspan(0.1, 0.1 + Tp, color=MUTE, alpha=0.10, lw=0)
    b.set_ylim(1e-7, 0.1); b.set_xlabel('t  (convective times)'); b.set_ylabel('|ΔC$_L$|'); b.grid(alpha=0.25, lw=0.6)
ax[0, 0].legend(frameon=False, loc='upper right', fontsize=9); ax[1, 0].legend(frameon=False, loc='upper right', fontsize=9)
fig.tight_layout(); out = os.path.join(H, 'figs', 'pitch_prediction.png'); fig.savefig(out, dpi=150); print(out)
