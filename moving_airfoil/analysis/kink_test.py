#!/usr/bin/env python3
"""Is the kink in the kernels near u ~ 1 physics or a seam of the methods?  (2026-12-12)

Pitch B(u): P3 direct on u <= U1, P1 (T_p = 1) deconvolution beyond, value-continuous at U1 (pitch_kernel_B.py).
  test 1  move the seam: U1 = 0.6, 0.8, 1.0.  A physical feature stays at the same u; a seam artifact moves with U1.
  test 2  overlap: pin P3 only on u <= 0.3 and let P1 decide B on (0.3, 1]; compare with P3 there.
  test 3  does the data need the kink?  refit with 10x and 100x the smoothness penalty, compare the P1 misfit.
Plunge A_c(u): one joint deconvolution of all ramps (no seam at u = 1).  The shortest ramp reads A_c almost directly:
  after the ramp, C_L(t)/V = A_c(t - t0 - T_p/2) + O(T_p^2 A_c'').
  test 4  T_p = 0.05 and 0.1 direct readings vs the fit on u in [0.3, 3].
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/kink_test.py  -> analysis/kink_test.out, figs/kink_test.png
"""
import io, contextlib, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
with contextlib.redirect_stdout(io.StringIO()):
    import pitch_P1_full as Q
import plunge_data as pd, wagner_exact as we
R = Q.R; g, dL, tdd, DT = Q.g, Q.dL, Q.tdd, Q.DT
z = np.load(f'{R}/analysis/pitch_B_P3.npz'); u3, B3 = z['u'], z['B']
ts = g[(g >= 0.15) & (g <= 10)][::4]; ii = np.searchsorted(g, ts)
s_idx = np.nonzero(tdd)[0]; s = g[s_idx]; w = tdd[s_idx] * DT
AGE = ts[:, None] - s[None, :]
def conv(fun): return (fun(AGE) * w[None, :]).sum(1)
def deconv(U1, pen=3e-2):
    nodes = np.r_[U1, np.geomspace(U1 * 1.1, 39.9, 34)]
    y = dL[ii] - conv(lambda u: np.where((u > 0) & (u <= U1), np.interp(u, u3, B3), 0.0))
    def hat(u, j): e = np.zeros(len(nodes)); e[j] = 1; return np.interp(u, nodes, e, left=0.0, right=e[-1])
    G = np.column_stack([conv(lambda u, j=j: np.where(u > U1, hat(u, j), 0.0)) for j in range(len(nodes))])
    D2 = np.diff(np.eye(len(nodes)), 2, axis=0); lam = pen * np.linalg.norm(G)
    C = np.zeros((1, len(nodes))); C[0, 0] = 1
    c = np.linalg.lstsq(np.vstack([G, lam * D2, 1e3 * C]), np.r_[y, np.zeros(len(D2)), 1e3 * np.interp(U1, u3, B3)], rcond=None)[0]
    res = G @ c - y
    return nodes, c, np.sqrt(np.mean(res**2))
def Bof(U1, nodes, c, u): return np.where(u <= U1, np.interp(u, u3, B3), np.interp(u, nodes, c))
out = []; P = lambda s_: (out.append(s_), print(s_))
uq = np.array([0.4, 0.6, 0.8, 1.0, 1.1, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0])
P("noise scale: max |DeltaC_L| on P1 = %.2e" % np.abs(dL).max())
P("\nTEST 1, move the seam (P3 on u <= U1, P1 deconvolution beyond). B(u):")
P(f"{'U1':>5} {'rms':>8} | " + ' '.join(f"{x:7.2f}" for x in uq))
fits = {}
for U1 in (0.6, 0.8, 1.0):
    n, c, r = deconv(U1); fits[U1] = (n, c); P(f"{U1:5.1f} {r:8.2e} | " + ' '.join(f"{v:7.4f}" for v in Bof(U1, n, c, uq)))
P("P3    direct  | " + ' '.join(f"{np.interp(x, u3, B3):7.4f}" if x <= 1.004 else '      -' for x in uq))
P("\nTEST 2, overlap (P3 pinned only on u <= 0.3):")
n, c, r = deconv(0.3); fits[0.3] = (n, c)
P(f"  0.3 {r:8.2e} | " + ' '.join(f"{v:7.4f}" for v in Bof(0.3, n, c, uq)))
for x in (0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
    a_, b_ = float(np.interp(x, n, c)), float(np.interp(x, u3, B3)); P(f"    u {x:.1f}: P1-only {a_:.4f}  P3 {b_:.4f}  diff {100*(a_-b_)/b_:+.1f} %")
P("\nTEST 3, does P1 need the kink?  seam at 1.0, smoothness penalty x1, x10, x100:")
for k in (1, 10, 100):
    n, c, r = deconv(1.0, 3e-2 * k); fits[('pen', k)] = (n, c)
    P(f"  x{k:<4d} rms {r:.2e} | " + ' '.join(f"{v:7.4f}" for v in Bof(1.0, n, c, uq)))
# TEST 4 plunge
f = np.load(f'{R}/analysis/deconv/fit.npz'); V = math.tan(math.radians(pd.DA))
P("\nTEST 4, plunge: direct readings from short ramps vs the joint fit, A_c(u) and A_c/(2 pi phi(2u)):")
P(f"{'u':>5} {'fit':>8} {'Tp0.05':>8} {'Tp0.1':>8} | {'ratio fit':>9} {'Tp0.05':>8} {'Tp0.1':>8}")
direct = {}
for Tp in (0.05, 0.1):
    gg, L = pd.lift(pd.RUNS[Tp], Tp); direct[Tp] = (gg - pd.T0 - Tp / 2, L / V)
uu = np.geomspace(0.3, 5, 200); W = lambda u: 2 * math.pi * np.array([float(we.phi(2 * x)) for x in np.atleast_1d(u)])
for x in (0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.4, 1.7, 2.0, 2.5, 3.0):
    fa = np.interp(x, f['nodes'], f['Ac']); d = [np.interp(x, *direct[Tp]) for Tp in (0.05, 0.1)]; wv = W(x)[0]
    P(f"{x:5.2f} {fa:8.4f} {d[0]:8.4f} {d[1]:8.4f} | {fa/wv:9.4f} {d[0]/wv:8.4f} {d[1]/wv:8.4f}")
open(f'{R}/analysis/kink_test.out', 'w').write('\n'.join(out) + '\n')
# figure
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
v = np.linspace(0.2, 3, 800)
ax[0].plot(u3[(u3 > 0.2) & (u3 < 1.005)], B3[(u3 > 0.2) & (u3 < 1.005)], 'k', lw=2.5, alpha=0.35, label='P3 direct')
for (key, lab), col in zip(((0.3, 'seam 0.3'), (0.6, 'seam 0.6'), (0.8, 'seam 0.8'), (1.0, 'seam 1.0 (paper)')), ('C2', 'C0', 'C1', 'C3')):
    n, c = fits[key]; ax[0].plot(v, Bof(key, n, c, v), color=col, lw=1.2, label=lab); ax[0].axvline(key, color=col, lw=0.6, ls=':')
ax[0].set_xlabel('u'); ax[0].set_ylabel('B'); ax[0].set_title('pitch: moving the seam', fontsize=10); ax[0].legend(fontsize=7)
for k, col in zip((1, 10, 100), ('C3', 'C4', 'C5')):
    n, c = fits[('pen', k)]; ax[1].plot(v, Bof(1.0, n, c, v), color=col, lw=1.2, label=f'penalty x{k}')
ax[1].axvline(1, color='0.5', lw=0.6, ls=':'); ax[1].set_xlabel('u'); ax[1].set_title('pitch: smoother fits, seam 1.0', fontsize=10); ax[1].legend(fontsize=7)
for Tp, col in ((0.05, 'C0'), (0.1, 'C1')):
    uu_, a_ = direct[Tp]; m = (uu_ > 0.3) & (uu_ < 5); ax[2].plot(uu_[m], a_[m] / W(uu_[m]), color=col, lw=1, label=f'direct, T_p {Tp}')
ax[2].plot(uu, np.interp(uu, f['nodes'], f['Ac']) / W(uu), 'k--', lw=1.2, label='joint fit'); ax[2].set_xscale('log')
ax[2].set_xlabel('u'); ax[2].set_ylabel(r'$A_c/2\pi\phi(2u)$'); ax[2].set_title('plunge: hump in direct readings?', fontsize=10); ax[2].legend(fontsize=7)
for a in ax: a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(f'{R}/analysis/figs/kink_test.png', dpi=110)
