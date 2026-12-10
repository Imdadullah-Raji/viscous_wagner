#!/usr/bin/env python3
"""Figures for the note 'Taha & Rezaei (2019) as a two-kernel model' (2026-12-10).
Run: cd moving_airfoil && PYTHONPATH=analysis nice python3 reports/taha_rezaei/make_figs_tr.py > reports/taha_rezaei/make_figs_tr.out
"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ['TEXINPUTS'] = os.path.join(HERE, '..', 'rigid_paper', 'texinputs') + '//:' + os.environ.get('TEXINPUTS', '')
for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'): os.environ[v] = '1'
import math, numpy as np
from scipy.signal import fftconvolve
from scipy.special import hankel2
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import wagner_exact as we
plt.rcParams.update({'text.usetex': True, 'font.family': 'serif', 'font.serif': ['Palatino'], 'font.size': 8.5,
                     'axes.linewidth': 0.6, 'lines.linewidth': 1.3, 'legend.frameon': False, 'legend.fontsize': 7,
                     'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
                     'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02,
                     'text.latex.preamble': r'\usepackage{amsmath}\usepackage{mathpazo}'})
K, OR, BL, GR, VE, RP = '#000000', '#E69F00', '#0072B2', '#009E73', '#D55E00', '#CC79A7'   # Okabe-Ito
W1 = 6.3
FIG = os.path.join(HERE, 'figs'); os.makedirs(FIG, exist_ok=True)
def save(f, n): f.savefig(os.path.join(FIG, n)); plt.close(f); print('wrote', n)
def lab(a, s, x=0.03, y=0.92): a.text(x, y, s, transform=a.transAxes, fontsize=8.5)

AN = os.path.join(HERE, '..', '..', 'analysis')
b, lam, Be0 = 0.5, 0.332, 0.53
kap = lambda R: 2 * R**(-3 / 8) * lam**(-5 / 4) * Be0
A_INF = 4.935; kS = 1 - A_INF / (2 * math.pi)

# ---------------- measured kernels (as the paper: A_c with R10 splice, B from pitch_kernel_B.npz)
f = np.load(os.path.join(AN, 'deconv', 'fit.npz')); kb = np.load(os.path.join(AN, 'pitch_kernel_B.npz'))
rs = np.load(os.path.join(AN, 'pitch_B_P3.npz'))
du = 1e-3; u = np.arange(0, 39.9 + du / 2, du)
Ac = np.interp(u, f['nodes'], f['Ac'])
Ar = np.median(np.lib.stride_tricks.sliding_window_view(np.pad(rs['A_rs'], 10, mode='edge'), 21), axis=1)
ur = rs['u']; sel = (ur >= 0.005) & (ur <= 0.1); mm = (u >= 0.005) & (u <= 0.1); Ac[mm] = np.interp(u[mm], ur[sel], Ar[sel])
B = np.interp(u, kb['u'], kb['B'])
Kv_m, Kt_m = Ac / (2 * math.pi), B / (2 * math.pi)
D_m = Kt_m - b / 2 * Kv_m

# ---------------- linearised T&R kernels
phi = np.array([float(we.phi(2 * x)) for x in u]); w = np.gradient(phi, du); w[0] = w[1]
wphi = fftconvolve(w, phi)[:len(u)] * du
def TR(k):
    Kv = phi - k * (0.5 * phi + wphi) - 2 * b * k * w
    return Kv, b / 2 * Kv - 1.5 * b * k * phi
m = (u >= 0.5); kD = -(D_m[m] @ phi[m]) / (1.5 * b * (phi[m] @ phi[m]))
print(f"kappa_TR(500) = {kap(500):.4f}, kappa_s = {kS:.4f}, kappa_D (fit of D on u >= 0.5) = {kD:.4f}")
KAPS = [(kap(500), VE, '-.', r'T\&R, $\kappa=\kappa_{TR}(500)=%.2f$' % kap(500)),
        (kS, BL, '--', r'T\&R, $\kappa=\kappa_s=%.3f$ (static slope)' % kS),
        (kD, GR, ':', r'T\&R, $\kappa=\kappa_D=%.3f$ (fit to $D$)' % kD)]
v = u >= 0.005

# ---------------- Fig 1: static lift slope from T&R vs Re
Re = np.logspace(2, 6, 200)
fig, ax = plt.subplots(figsize=(3.3, 2.4))
ax.semilogx(Re, 1 - kap(Re), c=K, label=r'T\&R: $1-\kappa(R)$')
ax.axvspan(1e4, 1e6, color='0.92', lw=0, zorder=0); ax.text(1.3e4, 0.62, 'T\\&R validation\nrange ($10^4$--$10^5$)', fontsize=7, color='0.35')
ax.plot([500], [A_INF / (2 * math.pi)], 'o', ms=5, mfc='w', mec=VE, mew=1.2, label=r'measured, $R=500$')
ax.plot([500], [1 - kap(500)], 's', ms=4, c=K)
ax.annotate('', xy=(500, 1 - kap(500) + 0.01), xytext=(500, A_INF / (2 * math.pi) - 0.015), arrowprops=dict(arrowstyle='<->', lw=0.6, color='0.4'))
ax.set(xlabel=r'Reynolds number $R$', ylabel=r'steady lift slope $/\,2\pi$', ylim=(0.45, 1.0), xlim=(1e2, 1e6))
ax.legend(loc='lower right'); save(fig, 'tr1_static.pdf')

# ---------------- Fig 2: D(u) and a0(u)
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.5))
ax[0].semilogx(u[v], D_m[v], c=K, lw=1.8, label='measured (CFD)')
ax[1].semilogx(u[v], (Kt_m / (b * Kv_m))[v], c=K, lw=1.8, label='measured (CFD)')
for k_, c_, ls, l in KAPS:
    kv, kt = TR(k_)
    ax[0].semilogx(u[v], (kt - b / 2 * kv)[v], ls, c=c_, label=l); ax[1].semilogx(u[v], (kt / (b * kv))[v], ls, c=c_, label=l)
for a_ in ax: a_.axhline(0, c='0.6', lw=0.5); a_.set_xlabel(r'age $u=Ut/c$'); a_.set_xlim(5e-3, 40)
ax[1].axhline(0.5, c='0.6', lw=0.8, ls='--'); ax[1].text(6e-3, 0.53, r'inviscid: $a_0=\tfrac12$ (three-quarter-chord rule)', fontsize=7, color='0.35')
ax[0].set_ylabel(r'$D(u)=K_\theta-\tfrac b2 K_v$'); ax[1].set_ylabel(r'$a_0(u)=K_\theta/(bK_v)$'); ax[1].set_ylim(-0.65, 0.65)
ax[0].legend(loc='lower left', fontsize=6.3); lab(ax[0], '(a)', x=0.9); lab(ax[1], '(b)', x=0.9, y=0.05)
fig.tight_layout(w_pad=2); save(fig, 'tr2_D_a0.pdf')

# ---------------- Fig 3: kernels
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.5))
ax[0].semilogx(u[v], Kv_m[v], c=K, lw=1.8, label='measured'); ax[1].semilogx(u[v], Kt_m[v], c=K, lw=1.8, label='measured')
ax[0].semilogx(u[v], phi[v], c='0.55', lw=1, label=r'Wagner $\phi(2u)$'); ax[1].semilogx(u[v], b / 2 * phi[v], c='0.55', lw=1, label=r'inviscid $\tfrac b2\phi(2u)$')
for k_, c_, ls, l in KAPS[1:]:
    kv, kt = TR(k_); ax[0].semilogx(u[v], kv[v], ls, c=c_, label=l); ax[1].semilogx(u[v], kt[v], ls, c=c_, label=l)
for a_ in ax: a_.axhline(0, c='0.6', lw=0.5); a_.set_xlabel(r'age $u$'); a_.set_xlim(5e-3, 40)
ax[0].set_ylabel(r'plunge kernel $K_v$'); ax[1].set_ylabel(r'pitch kernel $K_\theta$')
ax[0].legend(loc='upper left', fontsize=6.3); lab(ax[0], '(a)', x=0.9, y=0.05); lab(ax[1], '(b)', x=0.9, y=0.05)
fig.tight_layout(w_pad=2); save(fig, 'tr3_kernels.pdf')

# ---------------- Fig 4: empirical Theodorsen functions, measured vs linearised T&R (each normalised by its own static slope)
kk = np.logspace(-1.3, 1, 90); ww = 2 * kk; s = 1j * ww
C = hankel2(1, kk) / (hankel2(1, kk) + 1j * hankel2(0, kk))
def trf(Kk, Kinf, q): return Kinf + 1j * q * np.trapz((Kk - Kinf) * np.exp(-1j * q * u), u)
Hc = np.array([trf(Ac, Ac[-1], q) for q in ww]); GB = np.array([trf(B, B[-1], q) for q in ww])
a34 = 1 + b / 2 * s
meas = {'plunge': Hc / Ac[-1], 'mid': (Hc + 1j * ww * GB) / (Ac[-1] * a34)}
def trC(k_):
    pl = C * ((1 - k_ * C) - k_ * 2 * b * s); pm = C * ((1 - k_ * C) * a34 - k_ * (2 * b * s + 1.5 * b * s + b * b * s * s)) / a34
    return pl / (1 - k_), pm / (1 - k_)
dB = lambda z: 20 * np.log10(np.abs(z)); ph = lambda z: np.degrees(np.angle(z))
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.5))
for a_, fn in zip(ax, (dB, ph)):
    a_.semilogx(kk, fn(C), c='0.55', lw=1, label=r'Theodorsen $C(k)$')
    a_.semilogx(kk, fn(meas['plunge']), c=K, lw=1.8, label=r'measured, plunge'); a_.semilogx(kk, fn(meas['mid']), c=K, lw=1.8, ls='--', label=r'measured, mid-chord pitch')
    pl, pm = trC(kD)
    a_.semilogx(kk, fn(pl), c=GR, lw=1.3, label=r'T\&R ($\kappa_D$), plunge'); a_.semilogx(kk, fn(pm), c=GR, lw=1.3, ls='--', label=r'T\&R ($\kappa_D$), mid-chord pitch')
    a_.set_xlabel(r'$k=\omega b/U$'); a_.set_xlim(kk[0], kk[-1])
    a_.axvspan(500**0.25, kk[-1], color='0.92', lw=0, zorder=0)
ax[1].text(4.9, -60, r'$k>R^{1/4}$', fontsize=7, color='0.35')
ax[0].set_ylabel(r'$|\hat C|$ (dB, re static slope)'); ax[1].set_ylabel(r'$\arg\hat C$ (deg)')
ax[0].legend(loc='lower left', fontsize=6.3); lab(ax[0], '(a)', x=0.9); lab(ax[1], '(b)', x=0.9)
fig.tight_layout(w_pad=2); save(fig, 'tr4_Chat.pdf')
print("\nC^ at k = 0.5, 1, 2 (dB re own static slope, deg):")
for q in (0.5, 1, 2):
    i = np.argmin(abs(kk - q)); pl, pm = trC(kD); plS, pmS = trC(kS)
    print(f" k {kk[i]:.2f}: meas plunge {dB(meas['plunge'][i]):+5.1f} {ph(meas['plunge'][i]):+6.1f} | meas mid {dB(meas['mid'][i]):+5.1f} {ph(meas['mid'][i]):+6.1f}"
          f" | TR kD plunge {dB(pl[i]):+5.1f} {ph(pl[i]):+6.1f} mid {dB(pm[i]):+5.1f} {ph(pm[i]):+6.1f}"
          f" | TR kS plunge {dB(plS[i]):+5.1f} {ph(plS[i]):+6.1f} mid {dB(pmS[i]):+5.1f} {ph(pmS[i]):+6.1f} | Theod {dB(C[i]):+5.1f} {ph(C[i]):+6.1f}")
for U_ in (0.005, 0.05, 0.15, 0.5, 2, 10, 39.9):
    i = int(round(U_ / du)); kvS, ktS = TR(kS); kvD, ktD = TR(kD)
    print(f"u {U_:6.3f}: D meas {D_m[i]:+.4f}  TR kS {ktS[i]-b/2*kvS[i]:+.4f}  kD {ktD[i]-b/2*kvD[i]:+.4f}  kTR {-1.5*b*kap(500)*phi[i]:+.4f}"
          f" | Kt meas {Kt_m[i]:+.4f} TR kS {ktS[i]:+.4f} kD {ktD[i]:+.4f} | Kv meas {Kv_m[i]:.4f} TR kS {kvS[i]:.4f} kD {kvD[i]:.4f}")
