"""Moment kernels scaled by their final values (u = 39.9) vs inviscid.  (a) M_h/M_h(39.9) vs Phi(2u);
(b) M_th/M_th(39.9) (inviscid final value is 0: not scalable); (c) M_th - M_th(39.9) vs the inviscid counterpart."""
import math, os, sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')); import wagner_exact as we
COL = {100: '#f79143', 200: '#e56a5d', 300: '#cc4778', 400: '#ab2494', 500: '#7a02a8', 1000: '#2a0593'}; GR = '#6b6b6b'   # ordered (plasma), as cross_re (2026-12-26)
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6, 'legend.frameon': False})
Z = {Re: np.load(f're{Re}/kernels_M.npz') for Re in (100, 200, 300, 400, 500, 1000)}
uw = np.geomspace(5e-3, 39.9, 400); ph = np.array([float(we.phi(2 * v)) for v in uw]); ph_end = float(we.phi(2 * 39.9))
Mti = -math.pi / 8 * (1 - ph); Mti_end = -math.pi / 8 * (1 - ph_end)
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.5))
rows = []
for Re, z in Z.items():
    m = z['u'] >= 0.005; u = z['u'][m]; Mh = z['Mh'][m]; Mt = z['Mth'][m]
    ax[0].plot(u, Mh / Mh[-1], color=COL[Re], lw=2, label=f'Re {Re}')
    ax[1].plot(u, Mt / Mt[-1], color=COL[Re], lw=2, label=f'Re {Re}')
    ax[2].plot(u, Mt - Mt[-1], color=COL[Re], lw=2, label=f'Re {Re}')
    rows.append((Re, u, Mh / Mh[-1], Mt / Mt[-1], Mt - Mt[-1]))
ax[0].plot(uw, ph / ph_end, color=GR, ls='--', lw=1.3, label=r'inviscid $\Phi(2u)/\Phi(79.8)$')
ax[2].plot(uw, Mti - Mti_end, color=GR, ls='--', lw=1.3, label='inviscid')
ax[0].set_ylabel(r'$M_h(u)\,/\,M_h(39.9)$'); ax[0].set_title('(a) plunge, scaled by final value', loc='left')
ax[1].set_ylabel(r'$M_\theta(u)\,/\,M_\theta(39.9)$'); ax[1].set_title('(b) pitch, scaled by final value', loc='left')
ax[1].text(0.55, 0.80, 'inviscid final value is 0:\nno scaled inviscid curve', transform=ax[1].transAxes, color=GR, fontsize=8)
ax[2].set_ylabel(r'$M_\theta(u) - M_\theta(39.9)$'); ax[2].set_title('(c) pitch, final value removed', loc='left')
ax[2].axhline(0, color='#cfcfcf', lw=0.6)
for a in ax:
    a.set_xscale('log'); a.set_xlim(5e-3, 40); a.set_xlabel(r'$u=U_\infty(t-t^\prime)/c$'); a.grid(color='#ececec', lw=0.5)
ax[0].axhline(1, color='#cfcfcf', lw=0.6); ax[1].axhline(1, color='#cfcfcf', lw=0.6)
h_, l_ = ax[0].get_legend_handles_labels(); l_[-1] = 'inviscid (Theodorsen)'
fig.legend(h_, l_, fontsize=8.5, loc='upper center', ncol=len(l_), frameon=False, columnspacing=1.2, handlelength=1.8)
fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig('moment_kernels_scaled.pdf'); fig.savefig('moment_kernels_scaled.png', dpi=200)
print(f"{'u':>6} " + ' '.join(f'Mh/fin{Re:>5}' for Re in Z) + f" {'Phi/fin':>8} | " + ' '.join(f'Mt/fin{Re:>5}' for Re in Z)
      + ' | ' + ' '.join(f'Mt-fin{Re:>5}' for Re in Z) + f" {'inv':>8}")
for U in (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 5, 10, 20):
    i = lambda u: np.argmin(abs(u - U)); p = float(we.phi(2 * U))
    print(f"{U:6.3f} " + ' '.join(f'{r[2][i(r[1])]:11.4f}' for r in rows) + f" {p/ph_end:8.4f} | "
          + ' '.join(f'{r[3][i(r[1])]:11.3f}' for r in rows) + ' | ' + ' '.join(f'{r[4][i(r[1])]:+11.4f}' for r in rows)
          + f" {-math.pi/8*(1-p)-Mti_end:+8.4f}")
for Re, z in Z.items():
    u = z['u']; Mt = z['Mth']; i20 = np.argmin(abs(u - 20))
    print(f"Re {Re}: M_th(20) {Mt[i20]:+.4f}, M_th(39.9) {Mt[-1]:+.4f}  (change {100*(Mt[-1]/Mt[i20]-1):+.1f} %);  M_h(20) {z['Mh'][i20]:.4f} -> {z['Mh'][-1]:.4f}")
