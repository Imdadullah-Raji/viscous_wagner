#!/usr/bin/env python3
"""Extra figures for the deconvolution report (DECONVOLUTION_REPORT.md).  2026-11-27.
-> analysis/deconv/report_figs/*.png.  Reads deconv/fit.npz and deconv/report.txt; fig7 refits (deconvolve.py's
machinery) with the added-mass weight m held fixed."""
import numpy as np, math, os, re, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.environ.get('FIG_OUT') or os.path.join(H, 'deconv', 'report_figs'); os.makedirs(OUT, exist_ok=True)
f = np.load(os.path.join(H, 'deconv', 'fit.npz'))
CAT = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']           # validated categorical, fixed order by T_p
SEQ = ['#9dc8f7', '#6aabf1', '#338ced', '#1b64be', '#0e3d7e']           # blue ramp, for lambda (a magnitude)
INK, MUTE = '#2b2b2b', '#8a8a85'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': MUTE,
                     'axes.labelcolor': INK, 'xtick.color': MUTE, 'ytick.color': MUTE, 'legend.frameon': False})
TPS = [0.05, 0.1, 0.2, 0.5, 1.0]; COL = dict(zip(TPS, CAT)); T0 = 0.1; V = math.tan(math.radians(0.5))
t, nodes, Ac, m = f['trow'], f['nodes'], f['Ac'], float(f['m'])
def sd(t, Tp):
    x = np.clip((t - T0) / Tp, 0, 1); return x**3 * (6*x*x - 15*x + 10), 30 * x**2 * (1 - x)**2 / Tp
def title(ax, s): ax.set_title(s, fontsize=10, color=INK, loc='left')
def save(fig, n): fig.tight_layout(); fig.savefig(os.path.join(OUT, n), dpi=150); plt.close(fig); print(n)

# 1. inputs and data ---------------------------------------------------------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(12, 3.8))
tt = np.linspace(0, 1.25, 3000)
for Tp in TPS:
    s, d = sd(tt, Tp); ax[0].plot(tt, d * Tp / 1.875, color=COL[Tp], lw=2, label=f'T$_p$ = {Tp:g}')
    y = f[f'y_{Tp}']; w = t <= 2.5
    ax[1].plot(t[w], y[w], color=COL[Tp], lw=1.6, label=f'T$_p$ = {Tp:g}')
    k = t >= 0.05; ax[2].semilogx(t[k], y[k], color=COL[Tp], lw=1.6, label=f'T$_p$ = {Tp:g}')
ax[2].axhline(0.0430567, color=MUTE, lw=0.8, ls=':'); ax[2].text(2, 0.0445, 'steady value 0.04306', color=MUTE, fontsize=8)
title(ax[0], '(a) input rate, $\\dot S$ / peak'); ax[0].set_xlabel('t'); ax[0].legend(fontsize=8)
title(ax[1], '(b) measured C$_L$, early'); ax[1].set_xlabel('t'); ax[1].set_ylabel('C$_L$ (wind axes)'); ax[1].legend(fontsize=8)
title(ax[2], '(c) measured C$_L$, all of it (log time)'); ax[2].set_xlabel('t'); ax[2].set_ylim(0, 0.05); ax[2].legend(fontsize=8, loc='lower right')
for a in ax: a.grid(alpha=0.25, lw=0.6)
save(fig, 'fig1_inputs_data.png')

# 2. Duhamel: a ramp as a staircase of small steps ---------------------------------------------------------------
Tp, n = 1.0, 6; dtg = 2.5e-4; tg = np.arange(0, 6 + dtg / 2, dtg)
wag = lambda u: 2 * math.pi * (1 - 0.165 * np.exp(-0.091 * u) - 0.335 * np.exp(-0.6 * u)) * (u >= 0)   # Wagner (Jones), for illustration
A = wag(tg)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
s, _ = sd(tg, Tp); ax[0].plot(tg, s, color=INK, lw=2, label='smooth input $v(t)/V$')
edges = T0 + Tp * np.arange(n + 1) / n; stair = np.zeros_like(tg); tot = np.zeros_like(tg)
for j in range(n):
    tj = 0.5 * (edges[j] + edges[j + 1]); dsj = sd(np.array([edges[j + 1]]), Tp)[0][0] - sd(np.array([edges[j]]), Tp)[0][0]
    stair += dsj * (tg >= tj); r = dsj * V * wag(tg - tj); tot += r
    ax[1].plot(tg, r, color=SEQ[min(j, 4)], lw=1.2, label='response to each step' if j == 0 else None)
ax[0].step(tg, stair, where='post', color=CAT[1], lw=1.6, label=f'{n} small steps')
xd = V * sd(tg, Tp)[1]; from scipy.signal import fftconvolve
ax[1].plot(tg, tot, color=CAT[1], lw=2, label='sum of the step responses')
ax[1].plot(tg, fftconvolve(A, xd)[:len(tg)] * dtg, color=INK, lw=1.4, ls=(0, (4, 3)), label='convolution integral (steps → 0)')
title(ax[0], '(a) the input as a sum of steps'); title(ax[1], '(b) each step answers with a scaled, shifted A(t)  [Wagner]')
ax[0].set_xlabel('t'); ax[1].set_xlabel('t'); ax[1].set_ylabel('circulatory C$_L$'); ax[0].legend(fontsize=8); ax[1].legend(fontsize=8)
for a in ax: a.grid(alpha=0.25, lw=0.6)
save(fig, 'fig2_duhamel.png')

# 3. why the fastest ramp limits the resolution ------------------------------------------------------------------
x = np.linspace(0, 1, 20001); g = 30 * x**2 * (1 - x)**2; W = np.linspace(0, 120, 2401)
X = np.abs([np.trapz(g * np.exp(-1j * w * x), x) for w in W])
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
ax[0].semilogy(W, np.maximum(X, 1e-7), color=CAT[0], lw=2)
ax[0].axhline(2e-3, color=MUTE, lw=0.8, ls=':'); ax[0].text(118, 2.6e-3, 'error floor during the ramps ~2e-3', color=MUTE, fontsize=8, ha='right')
ax[0].set_ylim(1e-6, 2); ax[0].set_xlabel('$\\omega T_p$'); ax[0].set_ylabel('|X(ω)| / X(0)')
title(ax[0], '(a) spectrum of the smootherstep input rate')
for Tp in TPS:
    ax[1].loglog(W[1:] / Tp, np.maximum(X[1:], 1e-7), color=COL[Tp], lw=1.6, label=f'T$_p$ = {Tp:g}')
ax[1].axhline(2e-3, color=MUTE, lw=0.8, ls=':'); ax[1].set_ylim(1e-5, 2); ax[1].set_xlim(0.5, 2500)
ax[1].set_xlabel('ω (rad per convective time)'); title(ax[1], '(b) the same in absolute frequency: faster ramps reach further')
ax[1].legend(fontsize=8, loc='lower left')
for a in ax: a.grid(alpha=0.25, lw=0.6)
save(fig, 'fig3_spectrum.png')

# 4. choosing lambda ---------------------------------------------------------------------------------------------
rows = [l.split() for l in open(os.path.join(H, 'deconv', 'report.txt')) if re.match(r'^\s+\d\.\de-\d\d\s', l)]
L = np.array([[float(v) for v in r] for r in rows if len(r) == 6])
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for j, Tp in enumerate([0.05, 0.1, 0.2, 1.0]):
    ax.loglog(L[:, 0], L[:, 1 + j], color=COL[Tp], lw=1.2, label=f'left out: T$_p$ = {Tp:g}')
ax.loglog(L[:, 0], L[:, 5], color=INK, lw=2.2, label='mean')
fig.set_size_inches(8.5, 3.8)
lam = float(f['lam']); emin = L[:, 5].min()
ax.axhline(1.1 * emin, color=MUTE, lw=0.8, ls=':'); ax.axvline(lam, color=MUTE, lw=0.8)
ax.text(lam * 1.3, 1.6e-2, f'chosen λ = {lam:.0e}\n(largest within 10 %\nof the minimum)', color=MUTE, fontsize=8, va='top')
ax.set_xlabel('λ'); ax.set_ylabel('relative rms error of the left-out run'); ax.grid(alpha=0.25, lw=0.6)
title(ax, 'leave-one-run-out error (T$_p$ = 0.5 never used)'); ax.legend(fontsize=8, loc='upper left', bbox_to_anchor=(1.01, 1))
save(fig, 'fig4_lambda.png')

# 5 and 7 need refits ---------------------------------------------------------------------------------------------
sys.argv = ['x']; sys.path.insert(0, H)
src = open(os.path.join(H, 'deconvolve.py')).read().split('rep = []')[0]
g_ = {'__file__': os.path.join(H, 'deconvolve.py'), '__name__': 'deconv_import'}; exec(src, g_)
fit, err, G, Y, WROW, D, NODES, RUNS = (g_[k] for k in ('fit', 'err', 'G', 'Y', 'WROW', 'D', 'NODES', 'RUNS'))
fig, ax = plt.subplots(figsize=(7.5, 3.8)); k = NODES > 0
for c, lk in zip(SEQ, (1e-13, 1e-11, 1e-9, 1e-7, 1e-5)):
    cc = fit(sorted(RUNS), lk)
    ax.semilogx(NODES[k], cc[1:][k], color=c, lw=2.6 if lk == lam else 1.4, label=f'λ = {lk:.0e}' + ('  (chosen)' if lk == lam else ''))
ax.axvspan(NODES[1], 0.05, color=MUTE, alpha=0.12, lw=0); ax.set_xlim(5e-3, 40); ax.set_ylim(0, 8)
ax.set_xlabel('t'); ax.set_ylabel('A$_c$(t)  (per radian)'); ax.grid(alpha=0.25, lw=0.6); ax.legend(fontsize=8, loc='upper right')
title(ax, 'the fitted kernel at five values of λ (shaded: not resolved)')
save(fig, 'fig5_kernels_vs_lambda.png')

def fitm(runs, lk, mf):
    Aa = np.vstack([WROW[:, None] * G[T][:, 1:] for T in runs] + [math.sqrt(lk) * D[:, 1:]])
    b = np.concatenate([WROW * (Y[T] - mf * G[T][:, 0]) for T in runs] + [np.zeros(len(D))])
    return np.r_[mf, np.linalg.lstsq(Aa, b, rcond=None)[0]]
MS = np.linspace(1.40, 1.75, 15); E = np.array([[err(T, fitm(sorted(RUNS), lam, mf)) for T in TPS] for mf in MS])
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for j, Tp in enumerate(TPS): ax.semilogy(MS, E[:, j], color=COL[Tp], lw=1.6, marker='o', ms=3, label=f'T$_p$ = {Tp:g}')
ax.axvline(math.pi / 2, color=INK, lw=1, ls=(0, (4, 3))); ax.text(math.pi / 2 - 0.004, 6e-3, 'π/2 (inviscid)', color=INK, fontsize=8, ha='right')
ax.axvline(m, color=MUTE, lw=0.8); ax.text(m + 0.004, 6e-3, f'free fit {m:.3f}', color=MUTE, fontsize=8)
ax.set_xlabel('added-mass weight m, held fixed'); ax.set_ylabel('relative rms misfit'); ax.grid(alpha=0.25, lw=0.6)
ax.legend(fontsize=8, loc='lower left', ncol=2); title(ax, 'misfit with m fixed (λ as chosen)')
save(fig, 'fig7_m_fixed.png')
np.savetxt(os.path.join(OUT, 'm_fixed.dat'), np.column_stack([MS, E]), header='m  rel rms misfit for T_p = ' + ' '.join(map(str, TPS)), fmt='%.6e')

# 6. residuals ----------------------------------------------------------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
for Tp in TPS:
    y, p = f[f'y_{Tp}'], f[f'fit_{Tp}']; r = (p - y) / np.abs(y).max(); w = t <= 2.5
    ax[0].plot(t[w], r[w], color=COL[Tp], lw=1.2, label=f'T$_p$ = {Tp:g}')
    k = t >= 0.05; ax[1].loglog(t[k], np.maximum(np.abs(r[k]), 1e-9), color=COL[Tp], lw=1, label=f'T$_p$ = {Tp:g}')
title(ax[0], '(a) (fit − CFD) / peak, early'); ax[0].set_xlabel('t'); ax[0].legend(fontsize=8)
title(ax[1], '(b) |fit − CFD| / peak, all of it'); ax[1].set_xlabel('t'); ax[1].set_ylim(1e-8, 1e-2); ax[1].legend(fontsize=8, loc='upper left', bbox_to_anchor=(1.01, 1))
for a in ax: a.grid(alpha=0.25, lw=0.6)
save(fig, 'fig6_residuals.png')
