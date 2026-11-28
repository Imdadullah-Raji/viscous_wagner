#!/usr/bin/env python3
"""Long-time limit of the plunge lift (2026-11-28).  T_p = 0.5 (local) and T_p = 0.05 dt-check ($HOST_B), both
continued from t = 40 to 100 at dt 2.5e-3, against steady SIMPLE on the identical mesh.  -> figs/tail_limit.png"""
import numpy as np, math, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from plunge_data import raw, s_sd
LS = 0.0430567     # tight/re500/steady_aoa0.5, converged to 1e-10
R = {0.5: 'matrix/plunge_da0.5_Tp0.5/postProcessing', 0.05: 'matrix_B/plunge_da0.5_Tp0.05_dtcheck/postProcessing'}
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for Tp, s in R.items():
    t, cd, cl = raw(s); th = np.arctan(np.tan(math.radians(0.5)) * s_sd(t, Tp)[0])
    L = (cl*np.cos(th) - cd*np.sin(th)) * np.cos(th)**2; m = t >= 10
    ax[0].plot(t[m], (L[m] - LS)/LS, label=f'$T_p$ = {Tp}')
    Linf = L[t >= 90].mean(); m2 = (t >= 20) & (t <= 85)
    ax[1].semilogy(t[m2], abs(Linf - L[m2]), label=f'$T_p$ = {Tp}')
    print(f'Tp={Tp}: L(100)={L[-1]:.8f}  plateau(90-100)={Linf:.8f}  (plateau-SIMPLE)/SIMPLE={(Linf-LS)/LS:+.3e}')
ax[0].axhline(0, color='k', lw=0.8, ls='--', label='steady SIMPLE'); ax[0].axvline(40, color='grey', lw=0.6, ls=':')
ax[0].set_ylim(-4e-3, 1.5e-3); ax[0].set_xlabel('t'); ax[0].set_ylabel('$(L - L_{SIMPLE})/L_{SIMPLE}$'); ax[0].legend()
ax[0].set_title('transient lift vs steady SIMPLE (same mesh)')
ax[1].set_xlabel('t'); ax[1].set_ylabel('$|L_\\infty - L|$'); ax[1].legend(); ax[1].set_title('approach to own plateau')
fig.tight_layout(); fig.savefig('figs/tail_limit.png', dpi=130)
