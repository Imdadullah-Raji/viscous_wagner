#!/usr/bin/env python3
"""Brunton & Rowley's empirical Theodorsen function C^(k) computed from our two kernels (Re 500), 2026-12-09.

Their eq. (8)-(10) (J. Fluids Struct. 2013, Fig. 4a): C_L = added mass + C2 * [3/4-chord downwash] * C^(s), so
    C^ = (C_L - added mass) / (A_inf * w_3/4),
one C^ per motion (plunge, pitch about x/c = 0.5, pitch about x/c = 0).  Theodorsen: C^ = C(k) for every motion.
Ours: C_L = A * w0' + B * theta''   with A = m delta + A_c, w0 = v + theta - a b thetadot, b = 1/2, U = c = 1,
    k = w b / U = w / 2.   Frequency domain (input e^{iwt}):
    H_c(w) = A_inf + iw int (A_c - A_inf) e^{-iwu} du        circulatory response to w0
    G_B(w) = B_inf + iw int (B - B_inf) e^{-iwu} du           response to thetadot
    plunge          : C^ = H_c / A_inf
    pitch about a   : C^ = [H_c (1 - a b iw) + iw G_B] / (A_inf (1 + (1/2 - a) b iw))
                      (a = 0 mid-chord, a = -1 leading edge, Theodorsen's convention)
    Inviscid check: B = (b/2) A_c gives C^_pitch = C^_plunge for every a.
Validity: A_c and B are known on u in [0, 39.9] (R = 30 domain: the tail beyond u ~ 10 is domain-affected), so
k below ~0.05 is not trustworthy; B is resolved only from u = 0.005 (held at B(0.005) below), so k above ~10 is not.
Run: cd moving_airfoil && python3 analysis/empirical_C.py   ->  analysis/figs/empirical_C.png, analysis/empirical_C.txt
"""
import numpy as np, os
from scipy.special import hankel2
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H_ = os.path.dirname(os.path.abspath(__file__))
f = np.load(os.path.join(H_, 'deconv', 'fit.npz')); kb = np.load(os.path.join(H_, 'pitch_kernel_B.npz'))
b = 0.5; du = 2e-4; U = np.arange(0, 39.9 + du / 2, du)
Ac = np.interp(U, f['nodes'], f['Ac']); Ainf = Ac[-1]
# u in [0.005, 0.1]: the deconvolution cannot resolve it (shortest ramp T_p 0.05; it reads 4.78 at u 0.01 against the
# measured 3.70), so splice in the R10 rate-step reading A_rs = slope/vdot0 (21-sample median against seam spikes).
rs = np.load(os.path.join(H_, 'pitch_B_P3.npz')); ur = rs['u']
Ar = np.median(np.lib.stride_tricks.sliding_window_view(np.pad(rs['A_rs'], 10, mode='edge'), 21), axis=1)
sel = (ur >= 0.005) & (ur <= 0.1); m_ = (U >= 0.005) & (U <= 0.1); Ac[m_] = np.interp(U[m_], ur[sel], Ar[sel])
B = np.interp(U, kb['u'], kb['B']); Binf = B[-1]          # np.interp holds B(0.005) for u < 0.005
def tr(K, Kinf, w): return Kinf + 1j * w * np.trapz((K - Kinf) * np.exp(-1j * w * U), U)
def theodorsen(k): h1, h0 = hankel2(1, k), hankel2(0, k); return h1 / (h1 + 1j * h0)
k = np.logspace(-2, 1.3, 140); w = 2 * k
Hc = np.array([tr(Ac, Ainf, x) for x in w]); GB = np.array([tr(B, Binf, x) for x in w])
def chat(a): return (Hc * (1 - a * b * 1j * w) + 1j * w * GB) / (Ainf * (1 + (0.5 - a) * b * 1j * w))
C = {'plunge': Hc / Ainf, 'pitch, x/c = 0.5': chat(0.0), 'pitch, x/c = 0': chat(-1.0)}
CT = theodorsen(k)
dB = lambda z: 20 * np.log10(np.abs(z)); ph = lambda z: np.degrees(np.angle(z))
# inviscid self-check: B = (b/2) A_c must collapse pitch onto plunge
GBi = np.array([tr(b / 2 * Ac, b / 2 * Ainf, x) for x in w])
chk = np.abs((Hc * (1 - 0 * 1j * w) + 1j * w * GBi) / (Ainf * (1 + 0.5 * b * 1j * w)) - Hc / Ainf).max()
lines = [f"A_inf = {Ainf:.4f}  B_inf = {Binf:.4f}  B_inf/A_inf = {Binf/Ainf:.4f} (inviscid b/2 = 0.25)",
         f"self-check (B = (b/2)A_c collapses pitch onto plunge): max |diff| = {chk:.1e}", "",
         f"{'k':>6} | {'Theodorsen':>16} | {'plunge':>16} | {'pitch x/c=0.5':>16} | {'pitch x/c=0':>16}   (dB, deg)"]
for kk in (0.01, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20):
    i = np.argmin(abs(k - kk)); row = [CT[i]] + [C[n][i] for n in C]
    lines.append(f"{k[i]:6.3f} | " + ' | '.join(f"{dB(z):+7.2f} {ph(z):+7.1f}" for z in row))
open(os.path.join(H_, 'empirical_C.txt'), 'w').write('\n'.join(lines) + '\n'); print('\n'.join(lines))
fig, ax = plt.subplots(2, 1, figsize=(6.4, 6.2), sharex=True)
ax[0].semilogx(k, dB(CT), 'k-', lw=1.6, label=r'$C(k)$, Theodorsen')
for (n, z), st in zip(C.items(), ['--', ':', '-.']):
    ax[0].semilogx(k, dB(z), 'k' + st if st != ':' else 'k:', lw=1.3, label=r'$\hat C$, ' + n + ' (Re 500)')
    ax[1].semilogx(k, ph(z), 'k' + st, lw=1.3)
ax[1].semilogx(k, ph(CT), 'k-', lw=1.6)
for a_ in ax:
    a_.axvspan(k[0], 0.05, color='0.9', zorder=0); a_.axvspan(10, k[-1], color='0.9', zorder=0); a_.grid(alpha=.3, which='both')
ax[0].set_ylabel('magnitude (dB)'); ax[1].set_ylabel('phase (deg)'); ax[1].set_xlabel(r'$k = \omega b/U_\infty$')
ax[0].legend(fontsize=8, loc='lower left'); ax[0].set_title(r'Empirical $\hat C(k)$ from the two kernels (Re 500; grey: outside the kernel range)', fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(H_, 'figs', 'empirical_C.png'), dpi=150)
