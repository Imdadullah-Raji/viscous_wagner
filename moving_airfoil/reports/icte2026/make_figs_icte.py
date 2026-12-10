#!/usr/bin/env python3
"""[ICTE 2026 conference copy: run IDs removed from labels; + fig P4 quarter-chord blind test]
Figures and quoted numbers for the rigid-body kernel paper (reports/rigid_paper/main.tex), 2026-12-10.

Every figure is vector PDF, typeset with LaTeX (mathpazo, as the paper), at the paper's text width.
Colours: Okabe-Ito subset, validated (dataviz validator: CVD 7.6 between purple and green, so every curve also has its
own line style and a direct label or legend entry; orange is not used).
Run:  cd moving_airfoil && PYTHONPATH=analysis python3 reports/icte2026/make_figs_icte.py > reports/rigid_paper/make_figs.out
Pending data (placeholders in the paper): M-P3 (mesh check of B), P1-h (dt check of the B tail), V-k2 (sinusoid).
Each is plotted automatically once its force files exist locally.
"""
import glob, math, os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")   # P1-h shares this box
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from scipy.signal import fftconvolve
from scipy.special import hankel2
import plunge_data as pd
from plunge_data import raw, ROOT
from wagner_exact import phi

HERE = os.path.dirname(os.path.abspath(__file__))
os.environ['TEXINPUTS'] = os.path.join(HERE, 'texinputs') + ':' + os.environ.get('TEXINPUTS', '')   # type1ec stub
OUT = os.path.join(HERE, 'figs'); os.makedirs(OUT, exist_ok=True)
AN = os.path.join(ROOT, 'analysis')
plt.rcParams.update({
    'text.usetex': True, 'text.latex.preamble': r'\usepackage{amsmath}', 'font.serif': ['Palatino'],
    'font.family': 'serif', 'font.size': 9, 'axes.labelsize': 9, 'legend.fontsize': 7.5, 'xtick.labelsize': 8,
    'ytick.labelsize': 8, 'lines.linewidth': 1.15, 'axes.linewidth': 0.6, 'xtick.direction': 'in',
    'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True, 'xtick.major.width': 0.6,
    'ytick.major.width': 0.6, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4, 'legend.frameon': False,
    'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02, 'axes.titlesize': 9})
K, BL, VE, GR, PU, G5 = 'k', '#0072B2', '#D55E00', '#009E73', '#CC79A7', '0.55'
W1, W2 = 6.3, 3.15                      # full and half text width, inches
b = 0.5; A1, A3 = 4.935, -12.79
def lab(ax, s, x=0.025, y=0.95): ax.text(x, y, s, transform=ax.transAxes, va='top', ha='left', fontsize=9)
def save(fig, n): fig.savefig(os.path.join(OUT, n)); plt.close(fig); print(f"[fig] {n}")
def med21(x): return np.median(np.lib.stride_tricks.sliding_window_view(np.pad(x, 10, mode='edge'), 21), axis=1)
def S(x): x = np.clip(x, 0, 1); return x**3 * (6 * x * x - 15 * x + 10)

# ---------------------------------------------------------------- kernels (as analysis/empirical_C.py)
f = np.load(os.path.join(AN, 'deconv', 'fit.npz')); kb = np.load(os.path.join(AN, 'pitch_kernel_B.npz'))
rs = np.load(os.path.join(AN, 'pitch_B_P3.npz'))
du = 2e-4; U = np.arange(0, 39.9 + du / 2, du)
Ac = np.interp(U, f['nodes'], f['Ac']); m = float(f['m'])
Ar = med21(rs['A_rs']); sel = (rs['u'] >= 0.005) & (rs['u'] <= 0.1); mm = (U >= 0.005) & (U <= 0.1)
Ac[mm] = np.interp(U[mm], rs['u'][sel], Ar[sel])
B = np.interp(U, kb['u'], kb['B'])
print(f"m = {m:.4f};  A_c(39.9) = {Ac[-1]:.4f};  B(39.9) = {B[-1]:.4f};  B/A_c late = {B[-1]/Ac[-1]:.4f}")

# ---------------------------------------------------------------- Fig. 1: static lift curve
d = np.genfromtxt(os.path.join(ROOT, '..', 'static_airfoil', 'zero_thickness_plate', 'a3_re500_ell', 'lift_curve.csv'),
                  delimiter=',', names=True, dtype=None, encoding=None)
al = np.radians(d['aoa']); cl = d['cl']; nz = al > 0
dep = 100 * (1 - cl[nz] / (A1 * al[nz]))
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.4))
aa = np.linspace(0, 6.2, 200); ar = np.radians(aa)
ax[0].plot(aa, 2 * np.pi * ar, ':', c=G5, lw=1.0); ax[0].text(4.6, 0.57, r'$2\pi\alpha$', color=G5, fontsize=8)
ax[0].plot(aa, A1 * ar, '--', c=BL, lw=1.0); ax[0].text(4.75, 0.47, r'$a_1\alpha$', color=BL, fontsize=8)
ax[0].plot(aa, A1 * ar + A3 * ar**3, '-', c=VE, lw=1.0)
ax[0].text(5.3, 0.36, r'$a_1\alpha+a_3\alpha^3$', color=VE, fontsize=8, ha='left', va='top')
ax[0].plot(d['aoa'], cl, 'o', mfc='white', mec=K, ms=3.2, mew=0.7, zorder=5)
ax[0].set(xlabel=r'$\alpha$ (deg)', ylabel=r'$C_L$', xlim=(0, 6.2), ylim=(0, 0.68)); lab(ax[0], '(a)')
ax[1].plot(aa[1:], -100 * A3 * ar[1:]**2 / A1, '-', c=VE, lw=1.0, label=r'cubic: $-a_3\alpha^2/a_1$')
ax[1].plot(d['aoa'][nz], dep, 'o', mfc='white', mec=K, ms=3.2, mew=0.7, label='steady solutions')
for y in (1, 2): ax[1].axhline(y, c=G5, lw=0.5, ls=':')
ax[1].axvline(0.5, c=G5, lw=0.6, ls='--'); ax[1].text(0.62, 0.45, r'$\Delta\alpha=0.5^\circ$', fontsize=7.5, color='0.35')
ax[1].set(xlabel=r'$\alpha$ (deg)', ylabel=r'$1-C_L/(a_1\alpha)$ (\%)', xlim=(0, 6.2), ylim=(0, 4.2))
ax[1].legend(loc='upper left', bbox_to_anchor=(0.12, 0.99)); lab(ax[1], '(b)')
fig.tight_layout(w_pad=2); save(fig, 'fig1_static.pdf')
for x in (1, 2, 3, 4, 5, 6):
    i = np.argmin(abs(d['aoa'] - x)); print(f"static: alpha {x} deg  departure {100*(1-cl[i]/(A1*al[i])):.2f} %  cubic {-100*A3*al[i]**2/A1:.2f} %")

# ---------------------------------------------------------------- Fig. 2: kinematics and inputs
fig = plt.figure(figsize=(W1, 3.9))
gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.55, wspace=0.42)
ax = fig.add_subplot(gs[0, :]); ax.set_axis_off(); ax.set_xlim(-0.55, 3.75); ax.set_ylim(-0.62, 0.62); ax.set_aspect('equal')
def plate(x0, title, wfun, pivot=None):
    ax.plot([x0, x0 + 1], [0, 0], '-', c=K, lw=2.4, solid_capstyle='butt')
    xs = np.linspace(x0 + 0.05, x0 + 0.95, 7)
    for x in xs:
        w = wfun(x - x0)
        if abs(w) > 1e-3: ax.add_patch(FancyArrowPatch((x, 0), (x, -w), arrowstyle='-|>', mutation_scale=7, lw=0.8, color=BL))
    if pivot is not None: ax.plot(x0 + pivot, 0, 'o', mfc='white', mec=K, ms=4.5, mew=0.9, zorder=6)
    ax.text(x0 + 0.5, 0.5, title, ha='center', va='center', fontsize=8.5)
wt = lambda x: 0.30 + 0.60 * (x - 0.75)          # an example motion: uniform part + rotation about the pivot x_p = 0.75
plate(0.0, r'normal velocity $w(x,t)$', wt, pivot=0.75)
ax.text(1.12, 0.0, r'$=$', fontsize=12, ha='center', va='center')
plate(1.3, r'uniform part', lambda x: 0.30 - 0.60 * 0.25 + 0.0 * x)
ax.text(2.42, 0.0, r'$+$', fontsize=12, ha='center', va='center')
plate(2.55, r'linear part', lambda x: 0.60 * (x - 0.5), pivot=0.5)
ax.add_patch(FancyArrowPatch((-0.5, 0.12), (-0.2, 0.12), arrowstyle='-|>', mutation_scale=8, lw=0.9, color=K))
ax.text(-0.35, 0.2, r'$U$', ha='center', fontsize=9)
ax.text(0.75, 0.13, r'pivot $x_p=\tfrac12+ab$', ha='center', fontsize=7)
ax.text(3.05, -0.58, r'$\dot\theta\,(x-\tfrac12)$: kernel $K_\theta$', ha='center', fontsize=7.5, color=VE)
ax.text(1.8, -0.58, r'$w_0=v+\theta-ab\,\dot\theta$: kernel $K_v$', ha='center', fontsize=7.5, color=VE)
ax.text(-0.53, 0.6, '(a)', fontsize=9, va='top')
t = np.linspace(0, 2.0, 2000)
a1 = fig.add_subplot(gs[1, 0]); x = (t - 0.1) / 1.0
a1.plot(t, S(x), '-', c=K); a1.plot(t, np.where((x > 0) & (x < 1), 30 * x**2 * (1 - x)**2, 0) / 1.875, '--', c=BL)
a1.text(1.25, 0.86, r'$v/V$', fontsize=8); a1.text(1.2, 0.12, r'$\dot v/\dot v_{\max}$', fontsize=8, color=BL, ha='left')
a1.set(xlabel=r'$t$', xlim=(0, 2), ylim=(-0.05, 1.12), title=r'ramp, $T_p=1$'); lab(a1, '(b)')
t2 = np.linspace(0, 0.8, 4000); tau = 0.01; u2 = t2 - 0.1
rate = S(u2 / tau) - S((u2 - 0.5) / tau)
a2 = fig.add_subplot(gs[1, 1]); a2.plot(t2, rate, '-', c=K)
vel = np.cumsum(rate) * (t2[1] - t2[0]) / 0.5; a2.plot(t2, vel, '--', c=BL)
a2.text(0.33, 0.9, r'$\dot v/\dot v_0$', fontsize=8, ha='center'); a2.text(0.66, 0.78, r'$v/V$', fontsize=8, color=BL)
a2.set(xlabel=r'$t$', xlim=(0, 0.8), ylim=(-0.05, 1.12), title=r'rate step, $\tau=0.01$, $T_r=0.5$'); lab(a2, '(c)')
t3 = np.linspace(0, 6, 6000); s3 = t3 - 0.1; T3 = np.pi / 2
a3 = fig.add_subplot(gs[1, 2]); env = np.where(s3 > 0, S(s3 / T3), 0)
a3.plot(t3, env * np.sin(4 * s3), '-', c=K); a3.plot(t3, env, '--', c=BL, lw=0.8)
a3.text(4.35, 1.08, r'$E(s)$', fontsize=8, color=BL); a3.text(3.0, -1.45, r'$\theta/\theta_A$', fontsize=8)
a3.set(xlabel=r'$t$', xlim=(0, 6), ylim=(-1.6, 1.6), title=r'sinusoid, $k=2$'); lab(a3, '(d)')
save(fig, 'fig2_kinematics.pdf')

# ---------------------------------------------------------------- Fig. 3: plunge kernel K_v = A_c/2pi vs Wagner
uu = np.unique(np.r_[np.geomspace(2e-4, 39.9, 1500), 0.1485]); Acu = np.interp(uu, U, Ac); Bu = np.interp(uu, U, B)
ph = phi(2 * uu); Kv = Acu / (2 * np.pi)
lo = np.interp(uu, f['nodes'], f['Ac_lo']) / (2 * np.pi); hi = np.interp(uu, f['nodes'], f['Ac_hi']) / (2 * np.pi)
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.5))
v = uu >= 0.005
ax[0].semilogx(uu[v], ph[v], '-', c=K, label=r"Wagner, $\phi(2u)$ (exact)")
ax[0].semilogx(uu[v], Kv[v], '-', c=BL, lw=1.4, label=r'viscous, $K_v(u)=A_c/2\pi$')
ax[0].fill_between(uu[uu >= 0.1], lo[uu >= 0.1], hi[uu >= 0.1], color=BL, alpha=0.18, lw=0)
ax[0].axhline(A1 / (2 * np.pi), c=BL, ls=':', lw=0.8); ax[0].text(0.25, A1 / (2 * np.pi) + 0.015, r'$a_1/2\pi$', color=BL, fontsize=7.5)
ax[0].axhline(1, c=K, ls=':', lw=0.6)
ax[0].axvspan(10, 40, color='0.92', lw=0, zorder=0); ax[0].text(13, 0.33, '$R=30$\ndomain\naffects tail', fontsize=6.5, color='0.35')
ax[0].set(xlabel=r'age $u$', ylabel='kernel', xlim=(0.005, 40), ylim=(0.25, 1.05)); ax[0].legend(loc='upper left', bbox_to_anchor=(0.14, 1.0))
lab(ax[0], '(a)', y=0.1)
ax[1].semilogx(uu[v], Kv[v] / ph[v], '-', c=BL, lw=1.4); ax[1].axhline(1, c=K, lw=0.6, ls=':')
ax[1].axhline(A1 / (2 * np.pi), c=BL, ls=':', lw=0.8); ax[1].text(0.3, A1 / (2 * np.pi) - 0.045, r'$a_1/2\pi$', color=BL, fontsize=7.5)
ax[1].text(0.3, 1.015, 'Wagner', fontsize=7.5)
ax[1].axvspan(10, 40, color='0.92', lw=0, zorder=0)
ax[1].set(xlabel=r'age $u$', ylabel=r'$K_v(u)/\phi(2u)$', xlim=(0.005, 40), ylim=(0.5, 1.35)); lab(ax[1], '(b)', x=0.9)
fig.tight_layout(w_pad=2); save(fig, 'fig3_plunge_kernel.pdf')
r = Kv / ph
for x in (0.01, 0.013, 0.02, 0.07, 0.1, 0.25, 0.5, 1, 2, 5, 10):
    i = np.argmin(abs(uu - x)); print(f"K_v: u {x:6.3f}  K_v {Kv[i]:.4f}  phi(2u) {ph[i]:.4f}  ratio {r[i]:.3f}  A_c {Acu[i]:.4f}")
w_ = (uu >= 0.02) & (uu <= 10); print(f"K_v/phi on [0.02,10]: min {r[w_].min():.3f}  max {r[w_].max():.3f}")
i0 = np.argmin(Kv[(uu > 0.02) & (uu < 0.3)]); print(f"K_v minimum {Kv[(uu>0.02)&(uu<0.3)][i0]:.4f} at u {uu[(uu>0.02)&(uu<0.3)][i0]:.4f}")

# ---------------------------------------------------------------- Fig. 4: pitch kernel K_theta vs the 3/4 rule
Kt = Bu / (2 * np.pi); a0 = Bu / (b * Acu)
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.55))
ax[0].semilogx(uu[v], ph[v] / 4, ':', c=K, label=r"inviscid: $\tfrac14\phi(2u)$")
ax[0].semilogx(uu[v], Kv[v] / 4, '--', c=BL, label=r'$\tfrac34$-chord rule: $\tfrac{b}{2}K_v=\tfrac14K_v$')
ax[0].semilogx(uu[v], Kt[v], '-', c=VE, lw=1.4, label=r'measured: $K_\theta(u)$')
ax[0].axhline(0, c=G5, lw=0.5); ax[0].axvline(1, c=G5, lw=0.5, ls='--')
ax[0].text(0.85, 0.272, r'rate step $\leftarrow$', fontsize=6.5, color='0.35', ha='right'); ax[0].text(1.2, 0.272, r'$\rightarrow$ ramp', fontsize=6.5, color='0.35')
ax[0].axvspan(10, 40, color='0.92', lw=0, zorder=0)
ax[0].set(xlabel=r'age $u$', ylabel='pitch kernel', xlim=(0.005, 40), ylim=(-0.13, 0.29)); ax[0].legend(loc='lower right')
lab(ax[0], '(a)')
ax[1].semilogx(uu[uu >= 0.01], a0[uu >= 0.01], '-', c=VE, lw=1.4)
ax[1].axhline(0.5, c=K, ls=':', lw=0.8); ax[1].text(0.25, 0.52, r'inviscid $a_0=\tfrac12$ ($\tfrac34$ chord)', fontsize=7.5)
ax[1].axhline(0, c=G5, lw=0.5); ax[1].axvline(1, c=G5, lw=0.5, ls='--')
ax[1].axvspan(10, 40, color='0.92', lw=0, zorder=0)
ax[1].set(xlabel=r'age $u$', ylabel=r'$a_0(u)=K_\theta/(b\,K_v)$', xlim=(0.01, 40), ylim=(-0.3, 0.6)); lab(ax[1], '(b)')
fig.tight_layout(w_pad=2); save(fig, 'fig4_pitch_kernel.pdf')
for x in (0.005, 0.01, 0.05, 0.1, 0.1485, 0.2, 0.5, 1, 2, 5, 10, 39.9):
    i = np.argmin(abs(uu - x)); print(f"K_theta: u {x:7.4f}  K_th {Kt[i]:+.4f}  K_v/4 {Kv[i]/4:.4f}  a0 {a0[i]:+.3f}")

# ---------------------------------------------------------------- Fig. 5: P1 blind test and zero-fit superposition
def load_moving(case):
    fs = sorted(glob.glob(f'{ROOT}/{case}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda q: float(q.split('/')[-2]))
    a = np.vstack([np.loadtxt(q)[(0 if k == 0 else 1):, :4] for k, q in enumerate(fs)])
    a = a[np.argsort(a[:, 0], kind='stable')]; _, i = np.unique(a[::-1, 0], return_index=True); a = a[::-1][i]
    return a[:, 0], a[:, 3]
tp, cp = load_moving('pitch/pitch_mid_da0.5_Tp1')
g, Ltw = pd.lift(pd.RUNS[1.0], 1.0); DT = g[1] - g[0]
thf = math.radians(0.5); x = np.clip((g - 0.1) / 1.0, 0, 1)
tdd = np.where((x > 0) & (x < 1), thf * 60 * x * (1 - x) * (1 - 2 * x), 0)
Cp = np.interp(g, tp, cp)
BP3 = np.where(g <= rs['u'].max(), np.interp(g, rs['u'], rs['B'], left=rs['B'][rs['u'] >= 0.005][0]), 0.0)   # held at B(0.005) below, as everywhere
sup = Ltw + fftconvolve(tdd, BP3)[:len(g)] * DT; sup[g > 1.1] = np.nan
Bfull = np.interp(g, kb['u'], kb['B'], left=kb['B'][0]); Bfull[g == 0] = 0
P = np.loadtxt(os.path.join(AN, 'pitch', 'prediction_mid_Tp1.0.dat')); pr = lambda c: np.interp(g, P[:, 0], P[:, c])
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.55)); w5 = (g <= 3) & (np.arange(len(g)) % 4 == 0)
ax[0].plot(g[w5], 1e2 * pr(1)[w5], '--', c=BL, label=r'blind $\tfrac34$-rule prediction')
ax[0].fill_between(g[w5], 1e2 * pr(2)[w5], 1e2 * pr(3)[w5], color=BL, alpha=0.18, lw=0)
ax[0].plot(g[w5], 1e2 * Ltw[w5], ':', c=K, label='plunge twin (CFD)')
ax[0].plot(g[w5], 1e2 * Cp[w5], '-', c=K, lw=1.6, label='mid-chord pitch ramp (CFD)')
ax[0].plot(g[w5], 1e2 * sup[w5], '-', c=VE, lw=1.0, label=r'twin $+\,2\pi K_\theta\!*\ddot\theta$ (no fit)')
ax[0].set(xlabel=r'$t$', ylabel=r'$10^2\,C_L$', xlim=(0, 3), ylim=(-0.05, 5.4)); ax[0].legend(loc='lower right'); lab(ax[0], '(a)')
pk = np.abs(Cp).max()
ax[1].plot(g[w5], 100 * (Cp - pr(1))[w5] / pk, '--', c=BL, label=r'$\tfrac34$ rule')
ax[1].plot(g[w5], 100 * (Cp - sup)[w5] / pk, '-', c=VE, label=r'two kernels, $K_\theta$ from rate step only')
ax[1].axhline(0, c=G5, lw=0.5); ax[1].axhspan(-1.5, 1.5, color='0.9', lw=0, zorder=0)
ax[1].text(2.95, 1.9, r'pre-registered tolerance $\pm1.5\%$', fontsize=6.8, color='0.35', ha='right')
ax[1].set(xlabel=r'$t$', ylabel=r'error (\% of peak $C_L$)', xlim=(0, 3), ylim=(-24, 5)); ax[1].legend(loc='lower right'); lab(ax[1], '(b)')
fig.tight_layout(w_pad=2); save(fig, 'fig5_P1_validation.pdf')
ramp = (g >= 0.1) & (g <= 1.1); fin = np.isfinite(sup) & (g >= 0.15)
print(f"P1: peak C_L {pk:.4e};  3/4-rule max|err| in ramp {np.abs(Cp-pr(1))[ramp].max():.3e} ({100*np.abs(Cp-pr(1))[ramp].max()/pk:.1f} %)")
print(f"P1: zero-fit superposition max|err| t in [0.15,1.1] {np.abs(Cp-sup)[fin].max():.3e} ({100*np.abs(Cp-sup)[fin].max()/pk:.2f} % of peak);"
      f"  gap max {np.abs(Cp-Ltw)[g<=3].max():.3e}")

# ---------------------------------------------------------------- Fig. 6: V-k2 (blind prediction; CFD pending)
PV = np.loadtxt(os.path.join(AN, 'pitch', 'prediction_sin_k2.dat'))
fig, ax = plt.subplots(1, 1, figsize=(W1, 2.2))
ax.plot(PV[:, 0], 1e2 * PV[:, 1] * 2 * np.pi, ':', c=G5, lw=0.8, label=r'quasi-steady $2\pi\theta$')
ax.plot(PV[:, 0], 1e2 * PV[:, 3], '--', c=BL, label=r'$\tfrac34$-chord rule')
ax.plot(PV[:, 0], 1e2 * PV[:, 2], '-', c=VE, lw=1.4, label=r'two kernels ($K_v$, $K_\theta$)')
vk = os.path.join(ROOT, 'pitch', 'pitch_mid_sin_k2', 'postProcessing', 'forceCoeffs')
if glob.glob(vk + '/*/forceCoeffs.dat'):
    tv, cv = load_moving('pitch/pitch_mid_sin_k2'); ax.plot(tv, 1e2 * cv, '-', c=K, lw=0.9, label='CFD (V-k2)')
else:
    ax.text(0.99, 0.04, r'CFD record: \textit{pending}', transform=ax.transAxes, ha='right', fontsize=7.5, color='0.35')
ax.axvspan(0.1 + np.pi, 0.1 + 3 * np.pi, color='0.93', lw=0, zorder=0)
ax.text(0.1 + 2 * np.pi, 9.6, 'harmonic fit window', ha='center', fontsize=7, color='0.35')
ax.set(xlabel=r'$t$', ylabel=r'$10^2\,C_L$', xlim=(0, 10), ylim=(-10.5, 10.5)); ax.legend(loc='lower center', ncol=4, bbox_to_anchor=(0.5, 1.0))
save(fig, 'fig6_Vk2.pdf')

# ---------------------------------------------------------------- Fig. 7: empirical C^(k) (Brunton & Rowley 2013, their Fig. 4a)
def tr(Kk, Kinf, w): return Kinf + 1j * w * np.trapz((Kk - Kinf) * np.exp(-1j * w * U), U)
kk = np.logspace(-2, 1.3, 140); ww = 2 * kk
Hc = np.array([tr(Ac, Ac[-1], q) for q in ww]); GB = np.array([tr(B, B[-1], q) for q in ww])
chat = lambda a: (Hc * (1 - a * b * 1j * ww) + 1j * ww * GB) / (Ac[-1] * (1 + (0.5 - a) * b * 1j * ww))
CT = hankel2(1, kk) / (hankel2(1, kk) + 1j * hankel2(0, kk))
dBf = lambda z: 20 * np.log10(np.abs(z)); phf = lambda z: np.degrees(np.angle(z))
curves = [(CT, '-', K, 1.4, r"Theodorsen $C(k)$"), (Hc / Ac[-1], '--', BL, 1.2, r'$\hat C$, plunge'),
          (chat(0.0), '-', VE, 1.2, r'$\hat C$, pitch about mid-chord'), (chat(-1.0), '-.', GR, 1.2, r'$\hat C$, pitch about leading edge')]
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.55))
for z, ls, c, lw, l in curves:
    ax[0].semilogx(kk, dBf(z), ls, c=c, lw=lw, label=l); ax[1].semilogx(kk, phf(z), ls, c=c, lw=lw)
for a_ in ax:
    a_.axvspan(kk[0], 0.05, color='0.92', lw=0, zorder=0); a_.axvspan(10, kk[-1], color='0.92', lw=0, zorder=0)
    a_.axvline(2, c=G5, lw=0.5, ls='--'); a_.set_xlim(kk[0], kk[-1]); a_.set_xlabel(r'$k=\omega b/U$')
ax[0].set(ylabel=r'$|\hat C|$ (dB)', ylim=(-17, 1)); ax[1].set(ylabel=r'$\arg\hat C$ (deg)', ylim=(-110, 40))
ax[0].legend(loc='lower left'); lab(ax[0], '(a)', x=0.88); lab(ax[1], '(b)', x=0.88)
ax[1].text(2.15, 32, r'', fontsize=7, color='0.35')
fig.tight_layout(w_pad=2); save(fig, 'fig7_Chat.pdf')
for q in (0.1, 0.2, 0.5, 1, 2, 5, 10):
    i = np.argmin(abs(kk - q)); print("C^ k %.2f: " % kk[i] + '  '.join(f"{l.split(',')[-1].strip('$ ')[:22]}: {dBf(z)[i]:+.2f} dB {phf(z)[i]:+.1f} deg" for z, _, _, _, l in curves))

# ---------------------------------------------------------------- Fig. 8: convergence (B: dt and mesh; A_c: rate-step readings)
T0, TAU, TR = 0.1, 0.01, 0.5
def Fi(u, tau):
    X = np.clip(u / tau, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= tau, u - 0.5 * tau, tau * X**4 * (X * X - 3 * X + 2.5)))
thd0 = math.radians(0.5) / TR; vd0 = math.tan(math.radians(0.5)) / TR
def twin_L(p):
    t, cd, cl_ = raw(p); th = np.arctan(vd0 * (Fi(t - T0, TAU) - Fi(t - T0 - TR, TAU)))
    return t, (cl_ * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
gg = np.arange(0, 0.61, 2.5e-5); u8 = gg - T0 - TAU / 2; Bk = {}
for k, (pp, tw) in {'E800, $\\Delta t=5\\times10^{-5}$': ('pitch/pitch_mid_rs_da0.5_tau0.01', 'ratestep/rs_da0.5_tau0.01'),
                    'E800, $\\Delta t=2.5\\times10^{-5}$': ('pitch/pitch_mid_rs_da0.5_tau0.01_dt2.5e-5', 'ratestep/rs_da0.5_tau0.01_dt2.5e-5'),
                    'E1120, $\\Delta t=5\\times10^{-5}$': ('pitch/pitch_mid_rs_da0.5_tau0.01_E1120', 'ratestep_B/rs_da0.5_tau0.01_E1120_partial')}.items():
    try:
        tp_, _, cp_ = raw(pp + '/postProcessing'); tw_ = twin_L(tw + '/postProcessing')
        if min(tp_[-1], tw_[0][-1]) < 0.6099: raise ValueError('incomplete')
        Bk[k] = (np.interp(gg, tp_, cp_) - np.interp(gg, *tw_)) / thd0
    except Exception as e: print(f"conv: {k} not available ({e})")
fig, ax = plt.subplots(1, 3, figsize=(W1, 2.35))
sty = [('-', K, 1.5), ('--', VE, 1.1), ('-.', BL, 1.1)]; wv = (u8 >= 0.005) & (u8 <= 0.49)
for (k, Bv), (ls, c, lw) in zip(Bk.items(), sty): ax[0].plot(u8[wv], Bv[wv], ls, c=c, lw=lw, label=k)
ax[0].axhline(0, c=G5, lw=0.5); ax[0].set(xlabel=r'age $u$', ylabel=r'$B(u)=2\pi K_\theta$', xlim=(0, 0.5)); ax[0].legend(loc='lower right', fontsize=6.5)
lab(ax[0], '(a)')
base = list(Bk)[0] if Bk else None; wwin = (u8 >= 0.01) & (u8 <= 0.49)
for (k, Bv), (ls, c, lw) in list(zip(Bk.items(), sty))[1:]:
    ax[1].plot(u8[wwin], 1e3 * (Bk[base] - Bv)[wwin], ls, c=c, lw=lw)
    print(f"conv B: {base} minus {k}: max|dB| on [0.01,0.49] {np.abs(Bk[base]-Bv)[wwin].max():.2e}")
if len(Bk) < 3: ax[1].text(0.5, 0.12, r'mesh (E1120): \textit{pending}', transform=ax[1].transAxes, ha='center', fontsize=7, color='0.35')
ax[1].axhspan(-10, 10, color='0.93', lw=0, zorder=0); ax[1].axhline(0, c=G5, lw=0.5)
ax[1].set(xlabel=r'age $u$', ylabel=r'$10^3\,\Delta B$', xlim=(0, 0.5), ylim=(-12, 12)); lab(ax[1], '(b)')
ax[1].text(0.25, 10.8, 'pass band $|\\Delta B|\\le0.01$', ha='center', fontsize=6.5, color='0.35')
RS = {'E800': ('ratestep/rs_da0.5_tau0.01', 0.01, 5e-5), 'W2': ('ratestep/rs_da0.5_tau0.01_W2', 0.01, 5e-5),
      'E1120': ('ratestep_B/rs_da0.5_tau0.01_E1120_partial', 0.01, 5e-5)}
uq = np.geomspace(0.01, 0.4, 120)
def reading(case, tau, dt, t0=0.1):
    t, cd, cl_ = raw(case + '/postProcessing'); V = math.tan(math.radians(0.5))
    th = np.arctan(V / 0.5 * (Fi(t - t0, tau) - Fi(t - t0 - 0.5, tau))); L = (cl_ * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
    h = max(dt, tau / 20); gq = t0 + tau / 2 + uq
    r_ = (np.interp(gq + h, t, L) - np.interp(gq - h, t, L)) / (2 * h) / (V / 0.5)
    return np.where(gq + h <= t[-1], r_, np.nan)
for (k, (c_, tau, dt)), (ls, c, lw) in zip(RS.items(), sty):
    try:
        rq = reading(c_, tau, dt); rq = np.median(np.lib.stride_tricks.sliding_window_view(np.pad(rq, 2, mode='edge'), 5), axis=1)
        ax[2].semilogx(uq, rq, ls, c=c, lw=lw, label=k)
    except Exception as e: print('conv A_c', k, e)
ax[2].set(xlabel=r'age $u$', ylabel=r'$A_c(u)$ (rate step)', xlim=(0.01, 0.4)); ax[2].legend(loc='upper right'); lab(ax[2], '(c)', x=0.06, y=0.12)
fig.tight_layout(w_pad=1.2); save(fig, 'fig8_convergence.pdf')
try:
    A8 = {k: reading(*RS[k]) for k in RS}
    for x in (0.01, 0.02, 0.05, 0.1, 0.2):
        i = np.argmin(abs(uq - x)); print(f"conv A_c u {x}: " + '  '.join(f"{k} {A8[k][i]:.4f}" for k in A8))
except Exception as e: print(e)

# ---------------------------------------------------------------- Fig. 9: early time, and Graham's starting-flow lift
def reading_fine(case, t0, tau, dt, uqq):
    t, cd, cl_ = raw(case + '/postProcessing'); V = math.tan(math.radians(0.5))
    th = np.arctan(V / 0.5 * (Fi(t - t0, tau) - Fi(t - t0 - 0.5, tau))); L = (cl_ * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
    h = max(dt, tau / 20); gq = t0 + tau / 2 + uqq
    r_ = (np.interp(gq + h, t, L) - np.interp(gq - h, t, L)) / (2 * h) / (V / 0.5)
    return np.where((gq + h <= t[-1]) & (uqq >= tau), r_, np.nan)
uf = np.geomspace(2e-4, 0.4, 300)
E = {'F2 (finest)': ('ratestep/rs_da0.5_tau2e-4_F2_cfdtest', 1e-4, 2e-4, 1e-6), 'F1': ('ratestep/rs_da0.5_tau2e-4_F1_cfdtest', 1e-4, 2e-4, 1e-6),
     'E800': ('ratestep/rs_da0.5_tau0.01', 0.1, 0.01, 5e-5)}
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.55)); Rd = {}
for (k, a_), (ls, c, lw) in zip(E.items(), [('-', K, 1.4), ('--', VE, 1.1), ('-.', BL, 1.1)]):
    try:
        Rd[k] = reading_fine(*a_, uf); ax[0].loglog(uf, Rd[k], ls, c=c, lw=lw, label=k)
    except Exception as e: print('early', k, e)
ax[0].loglog(uf, 2 * np.pi * phi(2 * uf), ':', c=G5, lw=1.0, label=r'Wagner $2\pi\phi(2u)$')
gu = np.geomspace(4e-4, 4e-3, 10); ax[0].loglog(gu, 0.45 * gu**-0.5, '-', c=GR, lw=0.7); ax[0].text(1.5e-3, 14, r'$u^{-1/2}$', color=GR, fontsize=7.5)
ax[0].loglog(gu, 2.2 * gu**(-1 / 3), '-', c=PU, lw=0.7); ax[0].text(5e-4, 9.0, r'$u^{-1/3}$', color=PU, fontsize=7.5)
ax[0].axvspan(2e-4, 1.5e-3, color='0.92', lw=0, zorder=0); ax[0].text(2.3e-4, 1.6, 'not mesh-\nconverged', fontsize=6.5, color='0.35')
ax[0].set(xlabel=r'age $u$', ylabel=r'$A_c(u)$', xlim=(2e-4, 0.4), ylim=(1.4, 40)); ax[0].legend(loc='upper right'); lab(ax[0], '(a)', x=0.42)
if 'F2 (finest)' in Rd:
    a2_ = Rd['F2 (finest)']; ok = np.isfinite(a2_)
    uc = np.geomspace(2.5e-4, 0.018, 40); ac = np.interp(uc, uf[ok], a2_[ok]); p_ = -np.gradient(np.log(ac), np.log(uc))
    ax[1].semilogx(uc, p_, '-', c=K, lw=1.3, label='F2'); uf_ok = uf[ok]
    a2_ = np.interp(uf_ok, uf_ok, a2_[ok]); ok = np.ones_like(uf_ok, bool); uf_p = uc
    for x in (3e-4, 1e-3, 1.5e-3, 3e-3, 5e-3, 1e-2): print(f"early: u {x:.1e}  A_c(F2) {np.interp(x, uf_ok, a2_):.3f}  p {np.interp(x, uf_p, p_):.3f}")
if 'E800' in Rd:
    a8_ = Rd['E800']; ok = np.isfinite(a8_); uc8 = np.geomspace(0.012, 0.35, 40); ac8 = np.interp(uc8, uf[ok], a8_[ok])
    ax[1].semilogx(uc8, -np.gradient(np.log(ac8), np.log(uc8)), '-.', c=BL, lw=1.1, label='E800')
ax[1].axhline(0.5, c=GR, lw=0.7); ax[1].axhline(1 / 3, c=PU, lw=0.7); ax[1].axhline(0, c=G5, lw=0.5)
ax[1].text(2.5e-4, 0.53, r'$\tfrac12$', color=GR, fontsize=8); ax[1].text(2.5e-4, 0.36, r'$\tfrac13$', color=PU, fontsize=8)
ax[1].axvspan(2e-4, 1.5e-3, color='0.92', lw=0, zorder=0)
ax[1].set(xlabel=r'age $u$', ylabel=r'local exponent $-\mathrm{d}\ln A_c/\mathrm{d}\ln u$', xlim=(2e-4, 0.4), ylim=(-0.6, 1.0))
ax[1].legend(loc='lower left'); lab(ax[1], '(b)', x=0.88)
fig.tight_layout(w_pad=2); save(fig, 'fig9_early.pdf')

# ---------------------------------------------------------------- Fig. 11: blind test, pitch about the quarter chord
Pq = np.loadtxt(os.path.join(AN, 'pitch', 'prediction_P4.dat')); Sq = np.load(os.path.join(AN, 'pitch', 'score_P4.npz'))
tq, cq = Sq['t'], Sq['cl']; wq = tq <= 3
fig, ax = plt.subplots(1, 2, figsize=(W1, 2.4))
ax[0].plot(tq[wq], 1e2 * cq[wq], '-', c=K, lw=1.6, label='CFD')
for j, (lab, c_, ls) in enumerate(((r'two kernels (blind)', VE, '-'), (r'$\frac34$-chord rule', BL, '--'), ('mid-chord response, no pivot shift', '0.55', ':'))):
    ax[0].plot(Pq[:, 0], 1e2 * Pq[:, 2 + j], ls, c=c_, lw=1.0, label=lab)
    e = 100 * (np.interp(tq[wq], Pq[:, 0], Pq[:, 2 + j]) - cq[wq]) / np.abs(cq[(tq >= 0.1) & (tq <= 5)]).max()
    ax[1].plot(tq[wq], e, ls, c=c_, lw=1.0)
ax[0].set_xlim(0, 3); ax[0].set_xlabel('$t$'); ax[0].set_ylabel(r'$10^2\,C_L$'); ax[0].legend(fontsize=6.5, loc='lower right')
ax[1].axhspan(-2, 2, color='0.9', lw=0); ax[1].axhline(0, c='0.6', lw=0.5)
ax[1].set_xlim(0, 3); ax[1].set_ylim(-55, 40); ax[1].set_xlabel('$t$'); ax[1].set_ylabel(r'error (\% of peak $C_L$)')
ax[0].text(0.03, 0.93, '(a)', transform=ax[0].transAxes); ax[1].text(0.03, 0.93, '(b)', transform=ax[1].transAxes)
save(fig, 'fig11_quarter_chord.pdf')
