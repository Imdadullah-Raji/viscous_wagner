#!/usr/bin/env python3
"""Figures for FINDINGS.tex (2026-12-18; Re 200/300/400 added 2026-12-26): kernel campaign at Re 100, 200, 300, 400, 500, 1000.
Needs cross_re_kernels.py run first (cross_re_kernels.npz).  Run: cd moving_airfoil/analysis/cross_re && python3 findings_figs.py
"""
import os, sys, glob, math, numpy as np
from scipy.special import hankel2
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); MA = os.path.normpath(os.path.join(H, '..', '..')); TH = os.path.join(MA, '..')
sys.path.insert(0, os.path.join(MA, 'analysis')); import wagner_exact as we
OUT = os.path.join(H, 'figs_findings'); os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#555555', 'axes.linewidth': 0.7, 'xtick.color': '#444444',
                     'ytick.color': '#444444', 'axes.labelcolor': '#1f1f1f', 'legend.frameon': False, 'lines.linewidth': 1.6,
                     'font.family': 'serif', 'mathtext.fontset': 'cm'})
COL = {100: '#f79143', 200: '#e56a5d', 300: '#cc4778', 400: '#ab2494', 500: '#7a02a8', 1000: '#2a0593'}   # ordered (plasma)
INK = '#1f1f1f'; GR = '#8a8a8a'; RES = (100, 200, 300, 400, 500, 1000); RB = (100, 500, 1000)   # RB: Re with blind runs
def grid(a): a.grid(alpha=0.25, lw=0.5); a.spines[['top', 'right']].set_visible(False)
def save(fig, n): fig.tight_layout(); fig.savefig(os.path.join(OUT, n + '.pdf')); fig.savefig(os.path.join(OUT, n + '.png'), dpi=160); plt.close(fig)
z = np.load(os.path.join(H, 'cross_re_kernels.npz')); U = z['U']; k = z['k']
Ac = {r: z[f'Ac_{r}'] for r in RES}; Ainf = {r: Ac[r][-1] for r in RES}
B = {r: z[f'B_{r}'] for r in RES}
b = 0.5; Aw = we.wagner_c(U)
uw = np.geomspace(0.005, 39.9, 700); ii = np.searchsorted(U, uw)

# ---------------- F1 static lift
ST = {}
for r_ in (100, 200, 300, 400):
    ST[r_] = np.loadtxt(f'{TH}/static_airfoil/zero_thickness_plate/ell_re_scaling/steady_re{r_}/lift_coeffs_re{r_}.csv', comments='#')[:, :2]
a = np.genfromtxt(f'{TH}/static_airfoil/zero_thickness_plate/a3_re500_ell/lift_curve.csv', delimiter=',', skip_header=1); ST[500] = a[:, :2]
a = np.loadtxt(f'{TH}/static_airfoil/zero_thickness_plate/ell_re_scaling/steady_re1000/lift_coeffs_re1000.csv', comments='#'); ST[1000] = a[:, :2]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
al = np.linspace(0, 6, 50)
ax[0].plot(al, 2 * np.pi * np.radians(al), '--', color=GR, lw=1.2, label=r'thin plate, $2\pi\alpha$')
for r in RES:
    s = ST[r]; ax[0].plot(s[:, 0], s[:, 1], 'o-', color=COL[r], ms=3, lw=1.3, label=f'Re {r}')
    m = s[:, 0] > 0; ax[1].plot(s[m, 0], s[m, 1] / np.radians(s[m, 0]), 'o-', color=COL[r], ms=3, lw=1.3)
ax[1].axhline(2 * np.pi, color=GR, ls='--', lw=1.2)
ax[0].set_xlabel(r'$\alpha$ (deg)'); ax[0].set_ylabel(r'$C_L$'); ax[1].set_xlabel(r'$\alpha$ (deg)'); ax[1].set_ylabel(r'$C_L/\alpha$  (per rad)')
ax[1].set_ylim(3.8, 6.5); ax[0].legend(loc='upper left', fontsize=8)
ax[0].set_title('(a) static lift', fontsize=9, loc='left'); ax[1].set_title('(b) secant lift slope', fontsize=9, loc='left')
for x in ax: grid(x)
save(fig, 'F1_static')

# ---------------- F2 plunge kernel
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
for r in RES:
    ax[0].semilogx(U[ii], Ac[r][ii], color=COL[r], label=f'Re {r}'); ax[1].semilogx(U[ii], Ac[r][ii] / Ainf[r], color=COL[r], label=f'Re {r}')
ax[0].semilogx(U[ii], Aw[ii], '--', color=GR, lw=1.2, label=r'inviscid, $2\pi\phi(2u)$'); ax[1].semilogx(U[ii], Aw[ii] / (2 * np.pi), '--', color=GR, lw=1.2)
ax[0].set_ylim(0, 8); ax[1].set_ylim(0, 1.25); ax[0].set_ylabel(r'$A_c(u)$  (per rad)'); ax[1].set_ylabel(r'$A_c(u)/A_c(39.9)$')
for x in ax: x.set_xlabel(r'$u = (t-t_0)U_\infty/c$'); x.set_xlim(0.005, 40); grid(x)
ax[0].legend(loc='upper right', fontsize=8)
ax[0].set_title('(a) circulatory plunge kernel', fontsize=9, loc='left'); ax[1].set_title('(b) divided by its final value', fontsize=9, loc='left')
save(fig, 'F2_plunge_kernel')

# ---------------- F3 dip: collapse, u_min(Re), late collapse
E = np.load(f'{MA}/re100/analysis/early_A_re100.npz'); RD = {100: E['Re100'], 500: E['Re500'], 1000: E['Re1000']}
for r_ in (200, 300, 400): RD[r_] = np.load(f'{MA}/re{r_}/analysis/early_A_re{r_}.npz')[f'Re{r_}']
MIN = {}
for r in RES:
    u, A = RD[r][:, 0], RD[r][:, 1]; ok = (u > 0.008) & (u < 0.45); im = np.argmin(np.where(ok, A, 1e9))
    sel = ok & (A < 1.02 * A[im]); c = np.polyfit(np.log(u[sel]), A[sel], 2); xm = -c[1] / (2 * c[0])
    MIN[r] = (math.exp(xm), np.polyval(c, xm))
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.8))
for r in RES:
    um, Am = MIN[r]; ax[0].semilogx(U[ii] / um, Ac[r][ii] / Am, color=COL[r], label=f'Re {r}')
    ax[2].semilogx(U[ii], Ac[r][ii] / Ainf[r], color=COL[r])
    ax[1].loglog(r, um, 'o', color=COL[r], ms=6)
re_ = np.array(RES, float); p = np.polyfit(np.log(re_), np.log([MIN[r][0] for r in RES]), 1)
xx = np.geomspace(80, 1300, 20); ax[1].loglog(xx, np.exp(np.polyval(p, np.log(xx))), '-', color=INK, lw=0.9)
ax[1].text(85, 0.036, rf'fit: $u_{{\min}} = {math.exp(p[1]):.2f}\,Re^{{{p[0]:.3f}}}$', fontsize=8.5)
ax[1].loglog(xx, MIN[500][0] * (xx / 500) ** -0.5, ':', color=GR, lw=1.1); ax[1].text(600, 0.075, r'$Re^{-1/2}$', color=GR, fontsize=8)
ax[0].set_xlim(0.1, 30); ax[0].set_ylim(0.95, 2.2); ax[0].set_xlabel(r'$u/u_{\min}$'); ax[0].set_ylabel(r'$A_c/A_{\min}$'); ax[0].axvline(1, color=GR, lw=0.6, ls=':')
ax[1].set_xlabel(r'$Re$'); ax[1].set_ylabel(r'$u_{\min}$'); ax[1].set_xlim(80, 1300); ax[1].set_ylim(0.03, 0.4)
ax[2].set_xlim(0.2, 40); ax[2].set_ylim(0.45, 1.02); ax[2].set_xlabel(r'$u$'); ax[2].set_ylabel(r'$A_c/A_c(39.9)$')
ax[0].legend(loc='upper center', fontsize=8)
ax[0].set_title('(a) the dip, one shape', fontsize=9, loc='left'); ax[1].set_title('(b) position of the minimum', fontsize=9, loc='left')
ax[2].set_title(r'(c) recovery, $u \geq 0.2$', fontsize=9, loc='left')
for x in ax: grid(x)
save(fig, 'F3_dip')

# ---------------- F4 pitch kernel
zb = np.load(f'{MA}/re100/analysis/pitch_B_rs_re100.npz')
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
for r in RES:
    ax[0].semilogx(U[ii], B[r][ii], color=COL[r], label=f'Re {r}'); ax[1].semilogx(U[ii], B[r][ii] / (b / 2 * Ac[r][ii]), color=COL[r])
ax[0].semilogx(U[ii], b / 2 * Aw[ii], '--', color=GR, lw=1.2, label='inviscid')
for x in ax: x.axhline(0, color=INK, lw=0.5); x.set_xlabel(r'$u$'); x.set_xlim(0.005, 40); grid(x)
ax[1].axhline(1, color=GR, lw=1.0, ls='--'); ax[1].text(0.006, 1.04, r'$\frac{3}{4}$-chord rule', fontsize=7.5, color=GR)
ax[0].set_ylabel(r'$B(u)$  (per rad)'); ax[1].set_ylabel(r'$B/[(b/2)A_c]$'); ax[0].set_ylim(-0.8, 1.7); ax[1].set_ylim(-0.85, 1.2)
ax[0].legend(loc='upper left', fontsize=7.5, ncol=2, columnspacing=1.0, handlelength=1.6)
ax[0].set_title('(a) mid-chord pitch kernel', fontsize=9, loc='left'); ax[1].set_title(r'(b) ratio to the $\frac{3}{4}$-chord rule', fontsize=9, loc='left')
save(fig, 'F4_pitch_kernel')

# ---------------- F5 blind tests (Re 1000)
BL = f'{MA}/re1000/analysis/blind'
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
for x, (nm, pf, sf, ttl, te) in zip(ax, [('PR1-x25', 'prediction_PR1-x25.dat', 'score_PR1x25.npz', r'(a) quarter-chord ramp, $T_p = 1$', 3.0),
                                       ('PK2-x50', 'prediction_PK2-x50.dat', 'score_PK2x50.npz', r'(b) mid-chord sinusoid, $k = 2$', 5.0)]):
    pr = np.loadtxt(f'{BL}/{pf}', comments='#'); sc = np.load(f'{BL}/{sf}')
    m = sc['t'] <= te; mp = pr[:, 0] <= te
    x.plot(sc['t'][m], sc['cl'][m], color=INK, lw=2.4, alpha=0.35, label='CFD')
    x.plot(pr[mp, 0], pr[mp, 2], color=COL[1000], lw=1.2, label='two kernels (blind)')
    x.plot(pr[mp, 0], pr[mp, 3], '--', color=COL[100], lw=1.1, label=r'$\frac{3}{4}$-chord rule')
    x.set_xlabel(r'$t\,U_\infty/c$'); x.set_ylabel(r'$C_L$'); x.set_title(ttl, fontsize=9, loc='left'); grid(x); x.set_xlim(0, te)
ax[0].legend(loc='lower right', fontsize=8)
save(fig, 'F5_blind_re1000')

# ---------------- F6/F7 frequency responses
CT = (lambda h1, h0: h1 / (h1 + 1j * h0))(hankel2(1, k), hankel2(0, k))
Tpl = 1j * np.pi * k + 2 * np.pi * CT; Tpi = 1j * np.pi * k + 2 * np.pi * CT * (1 + 1j * k / 2)
ph = lambda q: np.degrees(np.angle(q)); kk = (k >= 0.05) & (k <= 5)
def bode(keys, res, th, ttl, fn, yl, ylim1):
    fig, ax = plt.subplots(2, 2, figsize=(7.2, 4.8), sharex=True)
    for r in res:
        ax[0, 0].loglog(k[kk], abs(z[f'{keys[0]}_{r}'][kk]), color=COL[r], label=f'Re {r}'); ax[1, 0].semilogx(k[kk], ph(z[f'{keys[0]}_{r}'][kk]), color=COL[r])
        ax[0, 1].semilogx(k[kk], abs(z[f'{keys[1]}_{r}'][kk]), color=COL[r]); ax[1, 1].semilogx(k[kk], ph(z[f'{keys[1]}_{r}'][kk]), color=COL[r])
    ax[0, 0].loglog(k[kk], abs(th[kk]), '--', color=INK, lw=1.1, label='Theodorsen'); ax[1, 0].semilogx(k[kk], ph(th[kk]), '--', color=INK, lw=1.1)
    ax[0, 1].semilogx(k[kk], abs(CT[kk]), '--', color=INK, lw=1.1); ax[1, 1].semilogx(k[kk], ph(CT[kk]), '--', color=INK, lw=1.1)
    for x in ax.flat: grid(x); x.set_xlim(0.05, 5)
    for x in ax[1]: x.set_xlabel(r'$k = \omega b/U_\infty$')
    ax[0, 0].set_ylabel(yl[0]); ax[0, 1].set_ylabel(yl[1]); ax[1, 0].set_ylabel('phase (deg)'); ax[1, 1].set_ylabel('phase (deg)')
    ax[0, 1].set_ylim(*ylim1); ax[0, 0].legend(loc='upper left', fontsize=8)
    ax[0, 0].set_title(ttl[0], fontsize=9, loc='left'); ax[0, 1].set_title(ttl[1], fontsize=9, loc='left')
    save(fig, fn)
bode(('Hpl', 'Ch_pl'), RES, Tpl, (r'(a) plunge: $C_L/w_0$', r'(b) plunge: empirical $\hat C(k)$'), 'F6_freq_plunge',
     (r'$|C_L/w_0|$ (per rad)', r'$|\hat C|$'), (0.3, 1.02))
bode(('Hpi', 'Ch_pi'), RES, Tpi, (r'(a) mid-chord pitch: $C_L/\theta$', r'(b) mid-chord pitch: empirical $\hat C(k)$'), 'F7_freq_pitch',
     (r'$|C_L/\theta|$ (per rad)', r'$|\hat C|$'), (0.3, 1.02))

# ---------------- appendix: X1 trends with 2-3 points; X2 Re 100 rate-step readings
DREP = {r_: f'{MA}/re{r_}/analysis/deconv_5run/report.txt' for r_ in (100, 200, 300, 400, 1000)}; DREP[500] = f'{MA}/analysis/deconv/report.txt'
I02 = {r_: float([x for x in open(DREP[r_]) if '<- chosen' in x][0].split()[3]) for r_ in RES}; Iinv = 1.6339   # deconvolved fit, chosen lambda
i0_ = np.searchsorted(U, 0.005); zc = {r_: U[i0_:][np.argmax(B[r_][i0_:] > 0)] for r_ in RES}; B5 = {r_: float(np.interp(0.005, U, B[r_])) for r_ in RES}
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6))
for r in RES:
    ax[0].loglog(r, I02[r] - Iinv, 'o', color=COL[r], ms=6); ax[1].loglog(r, zc[r], 'o', color=COL[r], ms=6); ax[2].loglog(r, -B5[r], 'o', color=COL[r], ms=6)
for x, d in zip(ax, (I02, zc, B5)):
    v = [abs(d[r] - (Iinv if d is I02 else 0)) for r in RES]; x.loglog(RES, v, '-', color=GR, lw=0.8); grid(x); x.set_xlabel(r'$Re$'); x.set_xlim(80, 1300)
from matplotlib.ticker import NullFormatter, NullLocator
for x, d, f in zip(ax, (I02, zc, B5), ('{:.3f}', '{:.3f}', '{:.2f}')):
    x.yaxis.set_minor_locator(NullLocator()); x.yaxis.set_major_formatter(NullFormatter()); x.set_yticks([])
    for r in RES:
        v = abs(d[r] - (Iinv if d is I02 else 0)); x.annotate(f.format(v), (r, v), textcoords='offset points', xytext=(6, 4), fontsize=7.5, color=INK)
    x.set_xticks(list(RES)); x.set_xticklabels(['100', '200', '', '400', '', '1000'])
ax[0].set_ylabel(r'$I(0.02) - I_{\rm inv}(0.02)$ (log)'); ax[1].set_ylabel(r'zero crossing of $B$ (log)'); ax[2].set_ylabel(r'$-B(0.005)$ (log)')
ax[0].set_title('(a) early excess impulse', fontsize=9, loc='left'); ax[1].set_title(r'(b) sign change of $B$', fontsize=9, loc='left')
ax[2].set_title(r'(c) early depth of $B$', fontsize=9, loc='left')
save(fig, 'X1_trends')
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
cs = {'A_HS0.005': ('#7f3fbf', r'$\tau = 0.005$'), 'A_HS0.01': (COL[100], r'$\tau = 0.01$'), 'A_HS0.02': ('#8a8a8a', r'$\tau = 0.02$')}
for n, (c, l) in cs.items():
    a = zb[n]; s = (a[:, 0] >= 0.005) & (a[:, 0] <= 0.45); ax[0].semilogx(a[s, 0], a[s, 1], color=c, lw=1.2, label=l)
    if n != 'A_HS0.01':
        ref = zb['A_HS0.01']; ax[1].semilogx(a[s, 0], a[s, 1] / np.interp(a[s, 0], ref[:, 0], ref[:, 1]) - 1, color=c, lw=1.0, label=l + r' vs $\tau = 0.01$')
ax[1].axhline(0, color=INK, lw=0.5); ax[1].set_ylim(-0.04, 0.08)
ax[0].set_ylim(1.5, 13); ax[0].set_xlabel(r'$u$'); ax[1].set_xlabel(r'$u$'); ax[0].set_ylabel(r'$A_c$ reading'); ax[1].set_ylabel('relative difference')
ax[0].legend(fontsize=8); ax[1].legend(fontsize=8); ax[0].set_title('(a) Re 100 rate-step readings', fontsize=9, loc='left'); ax[1].set_title(r'(b) differences', fontsize=9, loc='left')
for x in ax: grid(x); x.set_xlim(0.005, 0.45)
save(fig, 'X2_re100_readings')
for r in RES: print(r, 'u_min', MIN[r], 'slope 0.5deg', ST[r][np.argmin(abs(ST[r][:, 0] - 0.5)), 1] / np.radians(0.5), 'C_L/a at 6', ST[r][-1, 1] / np.radians(6))
print('u_min exponent', p[0])
print('excess impulse local exponents', [round(math.log((I02[b_]-Iinv)/(I02[a_]-Iinv))/math.log(b_/a_), 2) for a_, b_ in zip(RES[:-1], RES[1:])])

# ---------------- F6b: plunge C^ in convective (k) and viscous (k u_min) scaling
fig, ax = plt.subplots(2, 2, figsize=(7.2, 4.8))
kk2 = (k >= 0.02) & (k <= 10)
for r in RES:
    C = z[f'Ch_pl_{r}'][kk2]; x = k[kk2]; um = MIN[r][0]
    ax[0, 0].semilogx(x, abs(C), color=COL[r], label=f'Re {r}'); ax[1, 0].semilogx(x, ph(C), color=COL[r])
    ax[0, 1].semilogx(x * um, abs(C), color=COL[r]); ax[1, 1].semilogx(x * um, ph(C), color=COL[r])
    ax[0, 1].plot(0.33, MIN[r][1] / Ainf[r], marker='_', ms=10, mew=1.6, color=COL[r])
ax[0, 0].semilogx(k[kk2], abs(CT[kk2]), '--', color=INK, lw=1.1, label='Theodorsen'); ax[1, 0].semilogx(k[kk2], ph(CT[kk2]), '--', color=INK, lw=1.1)
for x in ax[:, 1]: x.axvline(0.3, color=GR, lw=0.8, ls=':')
for x in ax.flat: grid(x)
ax[0, 0].set_ylim(0.2, 1.45); ax[0, 1].set_ylim(0.2, 1.45); ax[1, 0].set_ylim(-22, 55); ax[1, 1].set_ylim(-22, 55)
ax[0, 0].set_xlim(0.02, 10); ax[1, 0].set_xlim(0.02, 10); ax[0, 1].set_xlim(1e-3, 2); ax[1, 1].set_xlim(1e-3, 2)
ax[0, 0].set_ylabel(r'$|\hat C|$'); ax[1, 0].set_ylabel('phase (deg)'); ax[1, 0].set_xlabel(r'$k$'); ax[1, 1].set_xlabel(r'$k\,u_{\min}$')
ax[0, 0].legend(loc='lower left', fontsize=7.5, ncol=2, columnspacing=1.0, handlelength=1.6)
ax[0, 0].set_title(r'(a) against $k$: low $k$ collapses', fontsize=9, loc='left'); ax[0, 1].set_title(r'(b) against $k\,u_{\min}$: high $k$ collapses', fontsize=9, loc='left')
save(fig, 'F6b_Chat_scaling')

# ---------------- F5b: quarter-chord blind ramps, frozen prediction and post-hoc drag-tilt term (drag_tilt_blind.py)
D = np.load(os.path.join(H, 'drag_tilt_blind.npz'))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
for r in RB:
    t_, c_, p_, q_ = D[f't_{r}'], D[f'cfd_{r}'], D[f'pred_{r}'], D[f'corr_{r}']; pk = np.abs(c_).max(); m = t_ <= 3
    ax[0].plot(t_[m], (c_[m] - p_[m]) / pk * 100, color=COL[r], label=f'Re {r}')
    ax[1].plot(t_[m], (c_[m] - q_[m]) / pk * 100, color=COL[r])
for x in ax:
    x.axhline(0, color=INK, lw=0.5); x.axhspan(-2, 2, color=GR, alpha=0.12, lw=0); grid(x); x.set_xlim(0, 3); x.set_ylim(-1, 3.2)
    x.set_xlabel(r'$t\,U_\infty/c$'); x.set_ylabel(r'$(C_L^{\rm CFD} - C_L^{\rm model})$ / peak  (%)')
ax[0].legend(loc='upper right', fontsize=8)
ax[0].set_title('(a) frozen blind prediction', fontsize=9, loc='left')
ax[1].set_title(r'(b) plus drag tilt $C_{D,0}\,\dot\theta/4$ (post hoc)', fontsize=9, loc='left')
save(fig, 'F5b_qc_dragtilt')
