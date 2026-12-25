#!/usr/bin/env python3
"""Cross-Re comparison of the plunge kernel A = m delta + A_c and the mid-chord pitch kernel B (Re 100, 200, 300, 400, 500, 1000),
their early minima, and their frequency responses (2026-12-18; Re 200/300/400 added 2026-12-26).  Figures + numbers for CROSS_RE_REPORT.tex.

Kernel assembly (same recipe at every Re: deconvolution of the five HR ramps, rate-step reading spliced in early):
  Re 1000: re1000/analysis/kernels_final/kernels.npz (A_c: 5-ramp fit + HS0.01 on u in [0.005, 0.1]; B final).
  Re 500 : analysis/deconv/fit.npz + R10 reading (pitch_B_P3.npz A_rs) on [0.005, 0.1]  (as empirical_C.py);
           B = analysis/pitch_kernel_B.npz (P3 for u <= 1, P1 deconvolution beyond; held at B(0.005) below).
  Re 200, 300, 400 (2026-12-26): re<RE>/analysis/kernels_final/kernels.npz = the Re 100 recipe (5-ramp fit; HS0.005 reading on
           [0.005, 0.025], HS0.01 on (0.025, 0.15]; B: PS0.01-x50 - HS0.01 to u = 1 (mover-on splice), PR1/PR0.5 beyond).
  Re 100 : re100/analysis/deconv_5run/fit.npz + HS0.005 reading on [0.005, 0.025], HS0.01 on (0.025, 0.15]
           (HS0.01's tau^2 blur is ~2 % at u = 0.01 at Re 100; the deconvolution's lambda spread is
           2.5 % at u = 0.1 at Re 100, the reading and the fit agree to 0.03 % from u = 0.15).  B: u <= 1 from the pitch rate step PS0.01-x50 - HS0.01
           (re100/analysis/pitch_B_rs_re100.py), u > 1 deconvolved from PR1-x50 and PR0.5-x50 (re100/analysis/kernels_final_re100.py).
Frequency domain (input e^{iwt}, k = w b/U, b = 1/2, so w = 2k), as empirical_C.py:
  H_c(w) = A_inf + iw int_0^39.9 (A_c - A_inf) e^{-iwu} du ;  G_B(w) = B_inf + iw int (B - B_inf) e^{-iwu} du
  plunge, total     C_L / w0 = iw m + H_c                    (Theodorsen: i pi k + 2 pi C(k))
  plunge, normalised C^ = (C_L/w0 - iw pi/2) / A_inf          (Theodorsen: C(k)); removes the INVISCID added mass,
                    as Brunton & Rowley, because the m / early-A_c split is not resolved (C^ would move by iw dm/A_inf)
  mid-chord pitch   C_L / theta = iw m + H_c + iw G_B          (Theodorsen: i pi k + 2 pi C(k) (1 + i k/2))
                    C^ = (C_L/theta - iw pi/2) / (A_inf (1 + iw b/2))  (Theodorsen: C(k))
Run: cd moving_airfoil/analysis/cross_re && python3 cross_re_kernels.py
"""
import os, sys, numpy as np
from scipy.special import hankel2
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); MA = os.path.normpath(os.path.join(H, '..', '..'))
sys.path.insert(0, os.path.join(MA, 'analysis')); import wagner_exact as we
OUT = os.path.join(H, 'figs'); os.makedirs(OUT, exist_ok=True)
b = 0.5; du = 2.5e-4; U = np.arange(0, 39.9 + du / 2, du)
med = lambda y, k=10: np.median(np.lib.stride_tricks.sliding_window_view(np.pad(y, k, mode='edge'), 2 * k + 1), axis=1)
txt = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); txt.append(s)

K = {}
# ---- Re 1000
z = np.load(f'{MA}/re1000/analysis/kernels_final/kernels.npz')
K[1000] = dict(Ac=np.interp(U, z['u'], z['Ac']), B=np.interp(U, z['u'], z['B']), m=float(z['m']), spl=(0.005, 0.1))
# ---- Re 500
f = np.load(f'{MA}/analysis/deconv/fit.npz'); rs = np.load(f'{MA}/analysis/pitch_B_P3.npz'); kb = np.load(f'{MA}/analysis/pitch_kernel_B.npz')
Ac = np.interp(U, f['nodes'], f['Ac']); ur = rs['u']; Ar = med(rs['A_rs'])
s_ = (ur >= 0.005) & (ur <= 0.1); mm = (U >= 0.005) & (U <= 0.1); Ac[mm] = np.interp(U[mm], ur[s_], Ar[s_])
K[500] = dict(Ac=Ac, B=np.interp(U, kb['u'], kb['B']), m=float(f['m']), spl=(0.005, 0.1))
# ---- Re 100
f = np.load(f'{MA}/re100/analysis/deconv_5run/fit.npz'); r = np.load(f'{MA}/re100/analysis/early_A_re100.npz')['Re100']
Ac = np.interp(U, f['nodes'], f['Ac']); s_ = (r[:, 0] >= 0.005) & (r[:, 0] <= 0.15); mm = (U >= 0.005) & (U <= 0.15)
Ac[mm] = np.interp(U[mm], r[s_, 0], r[s_, 1])   # 21-sample-median reading, as Re 500 / 1000
# u in [0.005, 0.025]: HS0.005 instead (the tau^2 blur of HS0.01 is ~2 % at u = 0.01 at Re 100; HS0.005 has a quarter)
r5 = np.load(f'{MA}/re100/analysis/pitch_B_rs_re100.npz')['A_HS0.005']; m5 = (U >= 0.005) & (U <= 0.025)
Ac[m5] = np.interp(U[m5], r5[:, 0], r5[:, 1])
kf = np.load(f'{MA}/re100/analysis/kernels_final/kernels.npz'); B100 = np.interp(U, kf['u'], kf['B'])
K[100] = dict(Ac=Ac, B=B100, m=float(f['m']), spl=(0.005, 0.15))
# ---- Re 200, 300, 400 (2026-12-26): final kernels, same recipe as Re 100
for re_ in (200, 300, 400):
    z = np.load(f'{MA}/re{re_}/analysis/kernels_final/kernels.npz')
    K[re_] = dict(Ac=np.interp(U, z['u'], z['Ac']), B=np.interp(U, z['u'], z['B']), m=float(z['m']), spl=(0.005, 0.15))
K = {r: K[r] for r in sorted(K)}
RES = tuple(K)   # (100, 200, 300, 400, 500, 1000)
# rate-step readings (minimum location)
E = np.load(f'{MA}/re100/analysis/early_A_re100.npz')
RD = {100: E['Re100'], 500: E['Re500'], 1000: E['Re1000']}
for re_ in (200, 300, 400): RD[re_] = np.load(f'{MA}/re{re_}/analysis/early_A_re{re_}.npz')[f'Re{re_}']
RD = {r: RD[r] for r in sorted(RD)}
STEADY = {100: 4.2047, 500: 0.0430566706 / np.radians(0.5), 1000: None}

P('== kernel assembly')
for re, k in K.items():
    a, s0, s1 = k['Ac'], *k['spl']
    i0, i1 = np.searchsorted(U, s0), np.searchsorted(U, s1)
    k['Ainf'] = a[-1]; k['Binf'] = None if k['B'] is None else k['B'][-1]
    P(f"Re {re:4d}: m = {k['m']:.4f}  A_inf = A_c(39.9) = {a[-1]:.4f}  B_inf = {k['Binf'] if k['Binf'] is None else round(k['Binf'],4)}"
      f"  splice jumps at u = {s0}: {a[i0-1]:.4f}->{a[i0]:.4f}, at u = {s1}: {a[i1]:.4f}->{a[i1+1]:.4f}")

# ================================================================ minima
P('\n== plunge minimum (rate-step reading, quadratic fit in ln u over A < 1.02 A_min)')
MIN = {}
for re, r in RD.items():
    u, A = r[:, 0], r[:, 1]; ok = (u > 0.008) & (u < 0.45); im = np.argmin(np.where(ok, A, 1e9))
    sel = ok & (A < 1.02 * A[im]); x = np.log(u[sel]); c = np.polyfit(x, A[sel], 2)
    xm = -c[1] / (2 * c[0]); umin = np.exp(xm); Amin = np.polyval(c, xm); Ainf = K[re]['Ainf']
    MIN[re] = dict(umin=umin, Amin=Amin, curv=2 * c[0])
    # half-depth width: where A - Amin = 0.5 (A(0.45 u-range limit)...) -> use A = 1.2 A_min crossings
    def cross(level):
        lo = u[(u < umin) & ok & (A > level)]; hi = u[(u > umin) & ok & (A > level)]
        return (lo.max() if len(lo) else np.nan, hi.min() if len(hi) else np.nan)
    w5, w20 = cross(1.05 * Amin), cross(1.2 * Amin)
    MIN[re].update(w5=w5, w20=w20)
    P(f"Re {re:4d}: u_min {umin:.4f}  A_min {Amin:.4f}  A_min/A_inf {Amin/Ainf:.3f}  depth (A_inf-A_min)/A_inf {1-Amin/Ainf:.3f}"
      f"  d2A/d(ln u)^2: /A_min {2*c[0]/Amin:.3f}, /A_inf {2*c[0]/Ainf:.3f};"
      f"  1.05 A_min band u/u_min {w5[0]/umin:.2f}-{w5[1]/umin:.2f};  1.2 A_min band {w20[0]/umin:.2f}-{w20[1]/umin:.2f}")
rr = sorted(MIN)
for i in range(len(rr) - 1):
    a_, b_ = rr[i], rr[i + 1]
    P(f"  u_min exponent Re {a_}->{b_}: {np.log(MIN[b_]['umin']/MIN[a_]['umin'])/np.log(b_/a_):+.3f}")
P(f"  u_min exponent, all-Re fit: {np.polyfit(np.log(rr), np.log([MIN[r]['umin'] for r in rr]), 1)[0]:+.3f}")
P('\n  A_c / A_min at fixed u/u_min (final kernels):')
X = [0.1, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10, 30]
P('  u/u_min ' + ' '.join(f'{x:>6g}' for x in X))
for re in rr:
    um, Am = MIN[re]['umin'], MIN[re]['Amin']
    P(f'  Re {re:4d} ' + ' '.join(f'{np.interp(x*um, U, K[re]["Ac"])/Am:6.3f}' if x * um >= 0.005 else '     -' for x in X))
P('  (A_c - A_min)/A_inf at fixed u/u_min:')
for re in rr:
    um, Am, Ai = MIN[re]['umin'], MIN[re]['Amin'], K[re]['Ainf']
    P(f'  Re {re:4d} ' + ' '.join(f'{(np.interp(x*um, U, K[re]["Ac"])-Am)/Ai:6.3f}' if x * um >= 0.005 else '     -' for x in X))

P('\n== pitch kernel B')
for re in RES:
    B = K[re]['B']; Ac = K[re]['Ac']; i0 = np.searchsorted(U, 0.005); z0 = U[i0:][np.argmax(B[i0:] > 0)]
    P(f"Re {re:4d}: B(0.005) {B[i0]:+.4f}  B(0.01) {np.interp(0.01,U,B):+.4f}  zero crossing u {z0:.4f}  B_inf {B[-1]:.4f}"
      f"  B_inf/A_inf {B[-1]/Ac[-1]:.4f} (3/4 rule b/2 = 0.25)  B(0.005)/B_inf {B[i0]/B[-1]:+.3f}")
    P('   u: ' + '  '.join(f'{x:g}:{np.interp(x,U,B)/(b/2*np.interp(x,U,Ac)):+.3f}' for x in (0.01, 0.05, 0.1, 0.3, 1, 3, 10, 39.9)) + '   (B / 3/4-rule)')

# ================================================================ frequency responses
k = np.logspace(-2, np.log10(20), 160); w = 2 * k
E_ = np.exp(-1j * np.outer(w, U))
def tr(Kf, Kinf): return Kinf + 1j * w * np.trapz((Kf - Kinf)[None, :] * E_, U, axis=1)
CT = (lambda h1, h0: h1 / (h1 + 1j * h0))(hankel2(1, k), hankel2(0, k))
FR = {}; M0 = np.pi / 2       # C^ removes the INVISCID added mass (Brunton & Rowley): the m / early-A_c split is not resolved
for re, kk in K.items():
    Hc = tr(kk['Ac'], kk['Ainf']); Hpl = 1j * w * kk['m'] + Hc
    d = dict(Hc=Hc, Hpl=Hpl, Ch_pl=(Hpl - 1j * w * M0) / kk['Ainf'], Chm_pl=Hc / kk['Ainf'])
    if kk['B'] is not None:
        GB = tr(kk['B'], kk['Binf']); Hpi = 1j * w * kk['m'] + Hc + 1j * w * GB
        d.update(GB=GB, Hpi=Hpi, Ch_pi=(Hpi - 1j * w * M0) / (kk['Ainf'] * (1 + 1j * w * b / 2)))
    FR[re] = d
TH = dict(Hpl=1j * np.pi * k + 2 * np.pi * CT, Hpi=1j * np.pi * k + 2 * np.pi * CT * (1 + 1j * k / 2), Ch=CT)
# inviscid self-check with the exact Wagner kernel through the same quadrature
Aw = we.wagner_c(U); Hw = tr(Aw, Aw[-1])
P(f"\n== frequency response.  quadrature check, exact Wagner A_c = 2 pi phi(2u) on [0, 39.9]: max|H/2pi - C(k)| over k in"
  f" [0.05, 10] = {np.abs(Hw/(2*np.pi) - CT)[(k>=0.05)&(k<=10)].max():.1e}  (the tail beyond u = 39.9 is the error)")
dB = lambda z: 20 * np.log10(np.abs(z)); ph = lambda z: np.degrees(np.angle(z))
P(f"{'k':>6} | {'Theodorsen C':>14} | " + ' | '.join(f'{"C^ plunge Re "+str(r):>18}' for r in RES) + ' |  (|.|, deg)')
KS = (0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10)
for kk_ in KS:
    i = np.argmin(abs(k - kk_))
    P(f"{k[i]:6.3f} | {abs(CT[i]):6.3f} {ph(CT[i]):+7.1f} | " + ' | '.join(f'{abs(FR[r]["Ch_pl"][i]):8.3f} {ph(FR[r]["Ch_pl"][i]):+8.1f}' for r in RES))
P(f"\n{'k':>6} | {'inviscid C_L/w0':>15} | " + ' | '.join(f'{"plunge Re "+str(r):>15}' for r in RES) + '  (|C_L/w0| per rad, deg)')
for kk_ in KS:
    i = np.argmin(abs(k - kk_))
    P(f"{k[i]:6.3f} | {abs(TH['Hpl'][i]):6.3f} {ph(TH['Hpl'][i]):+7.1f} | " + ' | '.join(f'{abs(FR[r]["Hpl"][i]):6.3f} {ph(FR[r]["Hpl"][i]):+7.1f}' for r in RES))
P(f"\n{'k':>6} | {'inviscid C_L/th':>15} | " + ' | '.join(f'{"pitch Re "+str(r):>15}' for r in RES) + ' | ' + ' | '.join(f'{"C^ pitch Re "+str(r):>15}' for r in RES))
for kk_ in KS:
    i = np.argmin(abs(k - kk_))
    P(f"{k[i]:6.3f} | {abs(TH['Hpi'][i]):6.3f} {ph(TH['Hpi'][i]):+7.1f} | " + ' | '.join(f'{abs(FR[r]["Hpi"][i]):6.3f} {ph(FR[r]["Hpi"][i]):+7.1f}' for r in RES)
      + ' | ' + ' | '.join(f'{abs(FR[r]["Ch_pi"][i]):6.3f} {ph(FR[r]["Ch_pi"][i]):+7.1f}' for r in RES))
# where the phase lag of C^ plunge peaks
for re in RES:
    p_ = ph(FR[re]['Ch_pl']); sel = k <= 5; i = np.argmin(np.where(sel, p_, 1e9))
    P(f"Re {re:4d}: C^ plunge max phase lag {p_[i]:+.1f} deg at k = {k[i]:.2f};  |C^| at k = 1: {abs(np.interp(1, k, FR[re]['Ch_pl'].real) + 1j*np.interp(1, k, FR[re]['Ch_pl'].imag)):.3f}")
i = np.argmin(ph(CT)); P(f"Theodorsen: max phase lag {ph(CT)[i]:+.1f} deg at k = {k[i]:.2f}")
open(os.path.join(H, 'cross_re_numbers.txt'), 'w').write('\n'.join(txt) + '\n')
np.savez(os.path.join(H, 'cross_re_kernels.npz'), U=U[::4], k=k,
         **{f'Ac_{r}': K[r]['Ac'][::4] for r in K}, **{f'B_{r}': K[r]['B'][::4] for r in K},
         **{f'm_{r}': K[r]['m'] for r in K}, **{f'{n}_{r}': FR[r][n] for r in FR for n in FR[r]})

# ================================================================ figures
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#555555', 'axes.linewidth': 0.7, 'xtick.color': '#444444',
                     'ytick.color': '#444444', 'axes.labelcolor': '#1f1f1f', 'legend.frameon': False, 'lines.linewidth': 1.6,
                     'font.family': 'serif', 'mathtext.fontset': 'cm'})
COL = {100: '#f79143', 200: '#e56a5d', 300: '#cc4778', 400: '#ab2494', 500: '#7a02a8', 1000: '#2a0593'}   # ordered (plasma), 2026-12-26
INK = '#1f1f1f'; GR = '#8a8a8a'
LAB = {r: f'Re {r}' for r in COL}
def grid(a): a.grid(alpha=0.25, which='major', lw=0.5); a.spines[['top', 'right']].set_visible(False)
def shade_u(a): a.axvspan(1e-3, 0.005, color='0.93', zorder=0, lw=0)
uw = np.geomspace(0.005, 39.9, 600); ii = np.searchsorted(U, uw)

# Fig 1: plunge kernel
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
for re in RES:
    ax[0].semilogx(U[ii], K[re]['Ac'][ii], color=COL[re], label=LAB[re])
    ax[1].semilogx(U[ii], K[re]['Ac'][ii] / K[re]['Ainf'], color=COL[re], label=LAB[re])
    ax[0].plot(MIN[re]['umin'], MIN[re]['Amin'], 'o', ms=4.5, mfc='white', mec=COL[re], mew=1.2, zorder=5)
ax[0].semilogx(U[ii], Aw[ii], '--', color=GR, lw=1.2, label=r'inviscid, $2\pi\phi(2u)$')
ax[1].semilogx(U[ii], Aw[ii] / (2 * np.pi), '--', color=GR, lw=1.2, label=r'inviscid, $\phi(2u)$')
ax[0].set_ylim(0, 8); ax[1].set_ylim(0, 1.25)
ax[0].set_ylabel(r'$A_c(u)$  (per rad)'); ax[1].set_ylabel(r'$A_c(u)\,/\,A_c(39.9)$')
for a in ax: a.set_xlabel(r'$u = (t-t_0)\,U_\infty/c$'); a.set_xlim(0.004, 40); grid(a); shade_u(a)
ax[0].legend(loc='upper right', fontsize=8); ax[0].set_title('(a) plunge kernel, circulatory part', fontsize=9, loc='left')
ax[1].set_title('(b) normalised by its final value', fontsize=9, loc='left')
ax[0].text(0.0045, 0.3, 'not\nresolved', fontsize=7, color=GR)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig1_plunge_kernel.pdf')); fig.savefig(os.path.join(OUT, 'fig1_plunge_kernel.png'), dpi=160)

# Fig 2: minimum shape
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.8))
for re in RES:
    um, Am, Ai = MIN[re]['umin'], MIN[re]['Amin'], K[re]['Ainf']; x = U[ii] / um
    ax[0].semilogx(x, K[re]['Ac'][ii] / Am, color=COL[re], label=LAB[re])
    ax[1].semilogx(x, K[re]['Ac'][ii] / Ai, color=COL[re], label=LAB[re])
    ax[2].semilogx(U[ii], K[re]['Ac'][ii] / Ai, color=COL[re], label=LAB[re])
ax[0].set_ylim(0.95, 2.2); ax[1].set_ylim(0.3, 1.0); ax[2].set_ylim(0.3, 1.0)
for a in ax[:2]: a.set_xlim(0.05, 30); a.set_xlabel(r'$u\,/\,u_{\min}$'); a.axvline(1, color=GR, lw=0.6, ls=':')
ax[2].set_xlim(0.005, 40); ax[2].set_xlabel(r'$u$')
ax[0].set_ylabel(r'$A_c / A_{\min}$'); ax[1].set_ylabel(r'$A_c / A_c(39.9)$')
ax[0].set_title('(a) scaled by the minimum', fontsize=9, loc='left'); ax[1].set_title('(b) scaled by the final value', fontsize=9, loc='left')
ax[2].set_title('(c) as (b), unscaled time', fontsize=9, loc='left')
for a in ax: grid(a)
ax[0].legend(loc='upper center', fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig2_minimum_shape.pdf')); fig.savefig(os.path.join(OUT, 'fig2_minimum_shape.png'), dpi=160)

# Fig 3: pitch kernel
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
for re in RES:
    B = K[re]['B']; Ac = K[re]['Ac']
    ax[0].semilogx(U[ii], B[ii], color=COL[re], label=LAB[re])
    ax[0].semilogx(U[ii], b / 2 * Ac[ii], ':', color=COL[re], lw=1.2)
    ax[1].semilogx(U[ii], B[ii] / (b / 2 * Ac[ii]), color=COL[re], label=LAB[re])
ax[0].semilogx(U[ii], b / 2 * Aw[ii], '--', color=GR, lw=1.2, label=r'inviscid, $(b/2)\,2\pi\phi$')
ax[0].plot([], [], ':', color=INK, lw=1.2, label=r'$\frac{3}{4}$-chord rule $(b/2)A_c$')
ax[0].axhline(0, color=INK, lw=0.5); ax[1].axhline(0, color=INK, lw=0.5); ax[1].axhline(1, color=GR, lw=0.8, ls='--')
ax[1].text(0.006, 1.04, r'$\frac{3}{4}$-chord rule', fontsize=7.5, color=GR)
ax[0].set_ylabel(r'$B(u)$  (per rad)'); ax[1].set_ylabel(r'$B\,/\,[(b/2)A_c]$'); ax[1].set_ylim(-0.8, 1.2)
for a in ax: a.set_xlabel(r'$u$'); a.set_xlim(0.004, 40); grid(a); shade_u(a)
ax[0].set_ylim(-1.3, 1.65); ax[0].legend(loc='lower right', fontsize=7, ncol=2, columnspacing=1.0, handlelength=1.8); ax[0].set_title('(a) mid-chord pitch kernel', fontsize=9, loc='left')
ax[1].set_title(r'(b) against the $\frac{3}{4}$-chord rule', fontsize=9, loc='left')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig3_pitch_kernel.pdf')); fig.savefig(os.path.join(OUT, 'fig3_pitch_kernel.png'), dpi=160)

# Fig 4/5: frequency responses
def bode(name, keys, res, th, title, fn, ylab):
    fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.0), sharex=True)
    for re in res:
        ax[0, 0].loglog(k, abs(FR[re][keys[0]]), color=COL[re], label=LAB[re]); ax[1, 0].semilogx(k, ph(FR[re][keys[0]]), color=COL[re])
        ax[0, 1].semilogx(k, abs(FR[re][keys[1]]), color=COL[re], label=LAB[re]); ax[1, 1].semilogx(k, ph(FR[re][keys[1]]), color=COL[re])
    ax[0, 0].loglog(k, abs(th[0]), '--', color=INK, lw=1.2, label='Theodorsen'); ax[1, 0].semilogx(k, ph(th[0]), '--', color=INK, lw=1.2)
    ax[0, 1].semilogx(k, abs(th[1]), '--', color=INK, lw=1.2, label=r'$C(k)$'); ax[1, 1].semilogx(k, ph(th[1]), '--', color=INK, lw=1.2)
    for a in ax.flat:
        grid(a); a.axvspan(k[0], 0.05, color='0.93', zorder=0, lw=0); a.axvspan(10, k[-1], color='0.93', zorder=0, lw=0); a.set_xlim(k[0], k[-1])
    ax[0, 0].set_ylabel(ylab[0]); ax[0, 1].set_ylabel(ylab[1]); ax[1, 0].set_ylabel('phase (deg)'); ax[1, 1].set_ylabel('phase (deg)')
    for a in ax[1]: a.set_xlabel(r'$k = \omega b/U_\infty$')
    ax[0, 0].legend(loc='upper left', fontsize=8); ax[0, 0].set_title(title[0], fontsize=9, loc='left'); ax[0, 1].set_title(title[1], fontsize=9, loc='left')
    fig.tight_layout(); fig.savefig(os.path.join(OUT, fn + '.pdf')); fig.savefig(os.path.join(OUT, fn + '.png'), dpi=160)
    return fig, ax
fig, ax = bode('plunge', ('Hpl', 'Ch_pl'), RES, (TH['Hpl'], TH['Ch']),
               (r'(a) total lift, $C_L/w_0$', r'(b) empirical $\hat C$, plunge'), 'fig4_freq_plunge',
               (r'$|C_L/w_0|$  (per rad)', r'$|\hat C|$'))
ax[0, 1].set_ylim(0.3, 1.05)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig4_freq_plunge.pdf')); fig.savefig(os.path.join(OUT, 'fig4_freq_plunge.png'), dpi=160)
fig, ax = bode('pitch', ('Hpi', 'Ch_pi'), RES, (TH['Hpi'], TH['Ch']),
               (r'(a) total lift, $C_L/\theta$', r'(b) empirical $\hat C$, pitch about mid-chord'), 'fig5_freq_pitch',
               (r'$|C_L/\theta|$  (per rad)', r'$|\hat C|$'))
ax[0, 1].set_ylim(0.2, 1.05)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig5_freq_pitch.pdf')); fig.savefig(os.path.join(OUT, 'fig5_freq_pitch.png'), dpi=160)
print('figures ->', OUT)
