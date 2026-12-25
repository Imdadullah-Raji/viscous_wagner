"""Figure: mid-chord moment kernels M_h, M_th at Re 100/200/300/400/500/1000 (held-out panel: Re 100/500/1000, no held-out runs at Re 200-400) vs inviscid, plunge centre of pressure, held-out PR1-x25."""
import math, os, sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import wagner_exact as we
COL = {100: '#f79143', 200: '#e56a5d', 300: '#cc4778', 400: '#ab2494', 500: '#7a02a8', 1000: '#2a0593'}; GR = '#6b6b6b'   # ordered (plasma), as cross_re (2026-12-26)
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'legend.frameon': False})
Z = {Re: np.load(f're{Re}/kernels_M.npz') for Re in (100, 200, 300, 400, 500, 1000)}
H = {Re: np.load(f're{Re}/heldout.npz') for Re in (100, 500, 1000)}
uw = np.geomspace(5e-3, 39.9, 300); ph = np.array([float(we.phi(2 * v)) for v in uw])
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.6))
a = ax[0, 0]
for Re, z in Z.items():
    m = z['u'] >= 0.005; a.plot(z['u'][m], z['Mh'][m], color=COL[Re], lw=2, label=f'Re {Re}')
a.plot(uw, math.pi / 2 * ph, color=GR, ls='--', lw=1.2, label=r'inviscid $(\pi/2)\,\Phi(2u)$')
a.set_xscale('log'); a.set_xlim(5e-3, 40); a.set_ylabel(r'$M_h(u)$'); a.set_title('(a) plunge → moment', loc='left')
a.legend(fontsize=7.5, loc='upper left', ncol=2, columnspacing=1.0, handlelength=1.6)
a = ax[0, 1]
for Re, z in Z.items():
    m = z['u'] >= 0.005; a.plot(z['u'][m], z['Mth'][m], color=COL[Re], lw=2, label=f'Re {Re}')
a.plot(uw, -math.pi / 8 * (1 - ph), color=GR, ls='--', lw=1.2, label=r'inviscid $-(\pi/8)[1-\Phi(2u)]$')
a.axhline(0, color='#cfcfcf', lw=0.6); a.set_xscale('log'); a.set_xlim(5e-3, 40); a.set_ylabel(r'$M_\theta(u)$')
a.set_title('(b) mid-chord pitch → moment', loc='left'); a.legend(fontsize=8, loc='lower right')
a = ax[1, 0]
for Re, z in Z.items():
    m = z['u'] >= 0.005; a.plot(z['u'][m], 0.5 - z['Mh'][m] / z['Kh'][m], color=COL[Re], lw=2, label=f'Re {Re}')
a.axhline(0.25, color=GR, ls='--', lw=1.2); a.text(12, 0.27, 'inviscid ¼ chord', color=GR, fontsize=8)
a.axhline(0, color='#cfcfcf', lw=0.6); a.text(0.0055, 0.01, 'leading edge', color=GR, fontsize=7)
a.set_xscale('log'); a.set_xlim(5e-3, 40); a.set_ylim(-0.15, 0.5); a.set_xlabel(r'$u=U_\infty(t-t^\prime)/c$')
a.set_ylabel(r'$x_{cp}/c = 0.5 - M_h/K_h$'); a.set_title('(c) centre of pressure, plunge memory lift', loc='left')
a = ax[1, 1]
for Re, h in H.items():
    a.plot(h['t25'], 100 * h['y25'], color=COL[Re], lw=2, label=f'CFD Re {Re}')
    a.plot(h['t25'], 100 * h['p25'], color='k', lw=0.9, ls=(0, (3, 2)))
a.plot([], [], color='k', lw=0.9, ls=(0, (3, 2)), label='kernel prediction')
a.set_xlabel(r'$U_\infty t/c$'); a.set_ylabel(r'$100\,C_{m,1/2}$'); a.set_xlim(0, 5)
a.set_title('(d) held out: PR1-x25 (pivot ¼ c)', loc='left'); a.legend(fontsize=8, loc='lower right')
for a in ax.ravel(): a.grid(color='#ececec', lw=0.5)
ax[0, 0].set_xlabel(r'$u$'); ax[0, 1].set_xlabel(r'$u$')
fig.tight_layout(); fig.savefig('moment_kernels.pdf'); fig.savefig('moment_kernels.png', dpi=200); print('ok')
