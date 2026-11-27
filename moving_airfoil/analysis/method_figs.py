#!/usr/bin/env python3
"""Methodology figures and worked numbers for DECONVOLUTION_REPORT.md sections 5-6.  2026-11-27.
Uses deconvolve.py's own definitions (NODES, TROW, WROW, design, penalty) without rerunning its fit, and the stored
fit in deconv/fit.npz.  -> deconv/report_figs/m1..m5 PNGs and deconv/report_figs/method_numbers.txt"""
import numpy as np, math, os
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H, 'deconv', 'report_figs')
src = open(os.path.join(H, 'deconvolve.py')).read().split('print("building design')[0]
g_ = {'__file__': os.path.join(H, 'deconvolve.py'), '__name__': 'deconv_defs'}; exec(src, g_)
NODES, TROW, WROW, design, penalty, xdot, V, T0 = (g_[k] for k in
                                                   ('NODES', 'TROW', 'WROW', 'design', 'penalty', 'xdot', 'V', 'T0'))
f = np.load(os.path.join(H, 'deconv', 'fit.npz')); m, Ac = float(f['m']), f['Ac']; c = np.r_[m, Ac]
CAT = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']; INK, MUTE = '#2b2b2b', '#8a8a85'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': MUTE,
                     'axes.labelcolor': INK, 'xtick.color': MUTE, 'ytick.color': MUTE, 'legend.frameon': False})
def title(ax, s): ax.set_title(s, fontsize=10, color=INK, loc='left')
def save(fig, n): fig.tight_layout(); fig.savefig(os.path.join(OUT, n), dpi=150); plt.close(fig); print(n)
def s_of(t, Tp): x = np.clip((t - T0) / Tp, 0, 1); return x**3 * (6*x*x - 15*x + 10)
out = []
def say(s=""): out.append(s)

# m1. the uniform-grid matrix: lower triangular, Toeplitz, zero diagonal -------------------------------------------
Tp, dt = 0.1, 0.01; tg = T0 + np.arange(0, 0.305, dt); n = len(tg)        # time measured from the ramp start t0
xd = xdot(tg, Tp); T = np.array([[dt * xd[i - j] if i >= j else 0.0 for j in range(n)] for i in range(n)])
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), gridspec_kw={'width_ratios': [1, 1.25]})
im = ax[0].imshow(np.where(T > 0, T, np.nan), cmap='Blues', origin='upper'); ax[0].set_xlabel('column j  (kernel time u = jΔt)')
ax[0].set_ylabel('row i  (time t = t$_0$ + iΔt)'); fig.colorbar(im, ax=ax[0], fraction=0.046, label='Δt · ẋ((i−j)Δt)')
ax[0].plot([0, n - 1], [0, n - 1], color=CAT[1], lw=1, ls=':'); title(ax[0], f'(a) T$_p$ = {Tp}, Δt = {dt}: matrix entries')
ax[0].text(n * 0.55, n * 0.25, 'zero\n(causality)', color=MUTE, ha='center')
ax[1].plot(tg, xd / V, color=CAT[0], lw=2, marker='o', ms=3, label='ẋ / V  (one column of the matrix, shifted)')
ax[1].axvspan(T0, T0 + Tp, color=MUTE, alpha=0.12, lw=0); ax[1].set_xlabel('t'); ax[1].set_ylabel('ṡ')
ax[1].annotate('ẋ(t$_0$) = 0 at the ramp start:\nthe diagonal is all zero',
               xy=(0.1, 0), xytext=(0.22, 8), color=INK, fontsize=9, arrowprops=dict(arrowstyle='->', color=MUTE))
title(ax[1], '(b) the input rate that fills it'); ax[1].legend(fontsize=8, loc='upper right'); ax[1].grid(alpha=0.25, lw=0.6)
save(fig, 'm1_toeplitz.png')

# m2. hats, and the kernel as a sum of hats ----------------------------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
uu = np.linspace(0, 0.03, 2000)
for k, j in enumerate(range(1, 6)):
    e = np.zeros(len(NODES)); e[j] = 1; ax[0].plot(uu, np.interp(uu, NODES, e), color=CAT[k], lw=2, label=f'φ$_{j}$')
for u in NODES[NODES <= 0.03]: ax[0].axvline(u, color=MUTE, lw=0.5, ls=':')
title(ax[0], '(a) hat functions on the first nodes (spacing 0.0025)'); ax[0].set_xlabel('u'); ax[0].legend(fontsize=8, ncol=5, loc='upper center', bbox_to_anchor=(0.5, 1.0))
ax[0].set_ylim(0, 1.25)
w = NODES <= 3; uu = np.linspace(0, 3, 4000)
ax[1].plot(uu, np.interp(uu, NODES, Ac), color=CAT[0], lw=2, label='A$_c$ = Σ c$_j$ φ$_j$')
ax[1].plot(NODES[w], Ac[w], 'o', color=CAT[1], ms=2.5, label='node values c$_j$')
ax[1].set_xlabel('u'); ax[1].set_ylabel('A$_c$ (per rad)'); ax[1].legend(fontsize=8, loc='lower right'); ax[1].grid(alpha=0.25, lw=0.6)
title(ax[1], f'(b) the fitted kernel to u = 3: {w.sum()} of the {len(NODES)} nodes')
save(fig, 'm2_hats.png')

# m3. columns of G: lift the run would give if A_c were one hat -------------------------------------------------
G = {Tp: design(Tp) for Tp in (0.05, 0.1, 1.0)}
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
for k, uj in enumerate((0.0, 0.05, 0.2, 0.5, 1.0)):
    j = int(np.argmin(abs(NODES - uj))); col = G[0.1][:, 1 + j]; w = TROW <= 1.6
    ax[0].plot(TROW[w], col[w] / V, color=CAT[k], lw=1.8, label=f'node u$_{{{j}}}$ = {NODES[j]:.3g}')
ax[0].axvspan(T0, T0 + 0.1, color=MUTE, alpha=0.12, lw=0); ax[0].set_xlabel('t$_i$'); ax[0].set_ylabel('G$_{ij}$ / V')
title(ax[0], '(a) columns of G for T$_p$ = 0.1 (ramp shaded)'); ax[0].legend(fontsize=8); ax[0].grid(alpha=0.25, lw=0.6)
j = int(np.argmin(abs(NODES - 0.05))); w = TROW <= 1.3
for k, Tp in enumerate((0.05, 0.1, 1.0)):
    ax[1].plot(TROW[w], G[Tp][w, 1 + j] / V, color=CAT[k], lw=1.8, label=f'T$_p$ = {Tp:g}')
ax[1].set_xlabel('t$_i$'); title(ax[1], f'(b) the same column, u$_{{{j}}}$ = {NODES[j]:.3g}, for three ramps')
ax[1].legend(fontsize=8); ax[1].grid(alpha=0.25, lw=0.6)
save(fig, 'm3_columns.png')

# m4. rows and weights ---------------------------------------------------------------------------------------------
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4))
ax[0].loglog(TROW[1:], np.gradient(TROW)[1:], color=CAT[0], lw=2, label='row spacing Δt$_i$')
ax[0].loglog(TROW[1:], WROW[1:], color=CAT[1], lw=2, label='weight √Δt$_i$')
ax[0].set_xlabel('t$_i$'); title(ax[0], '(a) row spacing and weight'); ax[0].legend(fontsize=8); ax[0].grid(alpha=0.25, lw=0.6)
edges = [0, 2.5, 10, 40]; rows = [((TROW >= a) & (TROW < b)).sum() for a, b in zip(edges[:-1], edges[1:])]
share_u = np.array(rows) / sum(rows); share_w = np.array([b - a for a, b in zip(edges[:-1], edges[1:])]) / 40
x = np.arange(3); ax[1].bar(x - 0.2, share_u, 0.4, color=CAT[0], label='unweighted (share of rows)')
ax[1].bar(x + 0.2, share_w, 0.4, color=CAT[1], label='weighted (share of time)')
ax[1].set_xticks(x, ['t < 2.5', '2.5 – 10', '10 – 40']); ax[1].set_ylabel('share of a constant misfit')
title(ax[1], '(b) who controls the fit if the error were the same everywhere'); ax[1].legend(fontsize=8)
save(fig, 'm4_weights.png')

# m5. why a penalty: singular values of the weighted, stacked data matrix -----------------------------------------
fz = np.load(os.path.join(H, 'deconv', 'fit.npz'))
runs = sorted(float(k[2:]) for k in fz.files if k.startswith('y_'))
Gall = {Tp: (G[Tp] if Tp in G else design(Tp)) for Tp in runs}
Wst = np.vstack([WROW[:, None] * Gall[Tp] for Tp in runs]); D = penalty(); lam = float(fz['lam'])
sv = np.linalg.svd(Wst, compute_uv=False); sv1 = np.linalg.svd(Gall[0.05] * WROW[:, None], compute_uv=False)
svr = np.sqrt(np.linalg.eigvalsh(Wst.T @ Wst + lam * D.T @ D))[::-1]
fig, ax = plt.subplots(figsize=(6.2, 3.8))
ax.semilogy(sv1 / sv1[0], color=CAT[2], lw=1.6, label='T$_p$ = 0.05 alone')
ax.semilogy(sv / sv[0], color=CAT[0], lw=2, label='all five runs stacked')
ax.semilogy(svr / svr[0], color=CAT[1], lw=2, ls=(0, (4, 3)), label=f'stacked + penalty, λ = {lam:.0e}')
ax.axhline(2e-3, color=MUTE, lw=0.8, ls=':'); ax.text(3, 1.3e-3, 'data error during ramps ~2e-3', color=MUTE, fontsize=8, va='top')
ax.set_xlabel('index'); ax.set_ylabel('singular value / largest'); ax.grid(alpha=0.25, lw=0.6); ax.legend(fontsize=8)
title(ax, 'how many combinations of the 262 unknowns the data can see'); save(fig, 'm5_singular.png')

# ---- numbers for the text -----------------------------------------------------------------------------------------
say("== uniform-grid matrix from t0, Tp 0.1, dt 0.01, rows/cols 0..7 (entries dt*xdot(t0+(i-j)dt) x 1e4) ==")
for i in range(0, 8): say("  " + " ".join(f"{1e4*T[i, j]:6.2f}" for j in range(0, 8)))
say(f"  diagonal entries are dt*xdot(0) = {T[0,0]:.1e}")
say(f"\nnodes {len(NODES)}: first {NODES[:4]}, around 0.2 {NODES[79:83]}, last {NODES[-3:]}")
say(f"rows per run {len(TROW)}: {[(TROW < 2.5).sum(), ((TROW >= 2.5) & (TROW < 10)).sum(), (TROW >= 10).sum()]}")
say(f"singular values / largest, stacked: index 50 {sv[50]/sv[0]:.1e}, 100 {sv[100]/sv[0]:.1e}, 150 {sv[150]/sv[0]:.1e}, "
    f"200 {sv[200]/sv[0]:.1e}, last {sv[-1]/sv[0]:.1e};  count above 2e-3: {(sv/sv[0] > 2e-3).sum()};  "
    f"Tp 0.05 alone above 2e-3: {(sv1/sv1[0] > 2e-3).sum()}")
say(f"with penalty: smallest/largest {svr[-1]/svr[0]:.1e}")

# worked G entry: row t = 0.15, node u = 0.05, Tp 0.1
Tp = 0.1; i = int(np.argmin(abs(TROW - 0.17))); j = int(np.argmin(abs(NODES - 0.05)))
tau = np.linspace(T0, T0 + Tp, 200001); e = np.zeros(len(NODES)); e[j] = 1
exact = np.trapz(np.interp(TROW[i] - tau, NODES, e, left=0) * xdot(tau, Tp), tau)
say(f"\nworked entry Tp 0.1: t_i {TROW[i]:.4f}, node u_{j} = {NODES[j]:.4f}: G = {G[0.1][i, 1+j]:.6e} (code, Q=2000); "
    f"fine quadrature {exact:.6e};  approx Δu*xdot(t_i-u_j) = {0.0025*xdot(TROW[i]-NODES[j], Tp):.6e}")
pred = G[0.1][i] @ c
say(f"row i dotted with c: m*xdot {G[0.1][i,0]*m:.6f} + circ {G[0.1][i,1:]@Ac:.6f} = {pred:.6f}; stored fit {fz['fit_0.1'][i]:.6f}; CFD {fz['y_0.1'][i]:.6f}")

say("\n== sample input/output tables ==")
TT = {0.1: (0.0, 0.1, 0.125, 0.15, 0.175, 0.2, 0.25, 0.3, 0.5, 1, 2, 5, 10, 20, 40),
      0.05: (0.1, 0.1125, 0.125, 0.1375, 0.15, 0.2, 0.3, 1, 10, 40),
      1.0: (0.1, 0.35, 0.6, 0.85, 1.1, 1.5, 2, 5, 10, 40)}
for Tp, times in TT.items():
    Gt = Gall[Tp]; y = fz[f'y_{Tp}']; ft = fz[f'fit_{Tp}']
    say(f"\nTp {Tp}:  t | s | x=V s | xdot | L_CFD | L_fit | m xdot | circ | (fit-CFD)/peak")
    pk = abs(y).max()
    for tt in times:
        i = int(np.argmin(abs(TROW - tt))); s = s_of(TROW[i], Tp)
        say(f"  {TROW[i]:7.4f} | {s:.5f} | {V*s:.4e} | {xdot(TROW[i], Tp) if xdot(TROW[i], Tp) > 1e-12 else 0.0:.4e} | {y[i]:.6f} | {ft[i]:.6f} | "
            f"{m*Gt[i,0]:.6f} | {Gt[i,1:]@Ac:.6f} | {(ft[i]-y[i])/pk:+.1e}")
say(f"\nm = {m:.6f}, lam = {lam:.1e}")
open(os.path.join(OUT, 'method_numbers.txt'), 'w').write("\n".join(out) + "\n"); print("\n".join(out))
