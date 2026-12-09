#!/usr/bin/env python3
"""The camber (pitch) kernel B(u), 0 < u < 40, and its comparison with the plunge kernel A_c (2026-12-09).

B on u <= 1: direct from P3 (pitch_B_P3.npz, rate step + step-down recursion).
B on u > 1: deconvolved from P1 (T_p = 1 ramp): DeltaC_L(t) = int B(t-s) thetaddot(s) ds, t in [0.15, 40], with B fixed
to P3 on u <= 1 and piecewise-linear on geometric nodes 1 .. 40 (continuous at u = 1), weak 2nd-difference penalty.
Comparison: k* = argmin_k ||B - k A_c|| (several norms/windows); a0 = k/b.  Shape: B/B_end vs A_c/A_c,end.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/pitch_kernel_B.py  ->  analysis/figs/pitch_kernel_B.png
"""
import io, contextlib, math, os, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
with contextlib.redirect_stdout(io.StringIO()):
    import pitch_P1_full as Q
import wagner_exact as we
R = Q.R; g, dL, tdd, DT, b = Q.g, Q.dL, Q.tdd, Q.DT, 0.5
z = np.load(f'{R}/analysis/pitch_B_P3.npz'); u3, B3 = z['u'], z['B']; U1 = 1.0
fz = np.load(f'{R}/analysis/deconv/fit.npz'); Ac = lambda u: np.interp(u, fz['nodes'], fz['Ac'])
nodes = np.r_[U1, np.geomspace(1.1, 39.9, 34)]
def hat(u, j):                                          # piecewise-linear basis on nodes, last one held flat
    e = np.zeros(len(nodes)); e[j] = 1; return np.interp(u, nodes, e, left=0.0, right=e[-1])
# forward operator on the sample times
ts = g[(g >= 0.15)][::8]; ii = np.searchsorted(g, ts)
kn = np.r_[0, np.cumsum(np.ones(len(g)))][:len(g)] * DT                      # ages on the grid
s_idx = np.nonzero(tdd)[0]; s = g[s_idx]; w = tdd[s_idx] * DT
def conv(fun):                                          # (fun * thetaddot)(ts)
    return np.array([(fun(t - s) * w).sum() for t in ts])
B3f = lambda u: np.where(u <= U1, np.interp(u, u3, B3, left=0.0), 0.0)
y = dL[ii] - conv(B3f)
G = np.column_stack([conv(lambda u, j=j: np.where(u > U1, hat(u, j), 0.0)) for j in range(len(nodes))])
D2 = np.diff(np.eye(len(nodes)), 2, axis=0); C = np.zeros((1, len(nodes))); C[0, 0] = 1
lam = 3e-2 * np.linalg.norm(G)   # sweep 2026-12-09: 20/34/50 nodes x 1e-5..3e-2 all give rms 2.4e-5; 3e-2 removes the u = 1-2 wiggles
A_ = np.vstack([G, lam * D2, 1e3 * C]); r_ = np.r_[y, np.zeros(len(D2)), 1e3 * np.interp(U1, u3, B3)]
c = np.linalg.lstsq(A_, r_, rcond=None)[0]
res = G @ c - y
print(f"deconvolution: {len(ts)} samples, {len(nodes)} nodes; residual rms {np.sqrt(np.mean(res**2)):.2e}, max {np.abs(res).max():.2e}"
      f" (max|DeltaC_L| {np.abs(dL).max():.2e})")
uu = np.r_[np.geomspace(5e-3, U1, 200), np.geomspace(U1 * 1.001, 39.9, 300)]
B = np.where(uu <= U1, np.interp(uu, u3, B3), np.interp(uu, nodes, c))
A = Ac(uu)
print(f"{'u':>6} {'B':>8} {'A_c':>8} {'a0=B/bA':>8} {'B/B(39.9)':>10} {'A/A(39.9)':>10}")
for U in (0.01, 0.05, 0.1, 0.2, 0.5, 1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30, 39.9):
    i = np.argmin(abs(uu - U)); print(f"{U:6.2f} {B[i]:+8.4f} {A[i]:8.4f} {B[i]/(b*A[i]):+8.4f} {B[i]/B[-1]:10.4f} {A[i]/A[-1]:10.4f}")
print(f"\nk* = argmin_k ||B - k A_c||  (a0 = k/b; inviscid k = b/2 = 0.25, a0 = 0.5)")
for name, lo, hi, logw in (('u in [0.1, 10], uniform-u', 0.1, 10, False), ('u in [0.1, 10], uniform in ln u', 0.1, 10, True),
                          ('u in [0.1, 40], uniform-u', 0.1, 39.9, False), ('u in [0.01, 40], uniform in ln u', 0.01, 39.9, True),
                          ('u in [1, 40], uniform-u', 1, 39.9, False), ('u in [0.5, 1.5] (plateau)', 0.5, 1.5, False)):
    v = np.geomspace(lo, hi, 2000) if logw else np.linspace(lo, hi, 2000)
    Bv = np.where(v <= U1, np.interp(v, u3, B3), np.interp(v, nodes, c)); Av = Ac(v)
    k = (Av @ Bv) / (Av @ Av); r = np.linalg.norm(Bv - k * Av) / np.linalg.norm(Bv)
    cs = (Av @ Bv) / np.linalg.norm(Av) / np.linalg.norm(Bv)
    print(f"  {name:34s} k* = {k:.4f}  a0 = {k/b:.4f}   ||B-k*A||/||B|| = {r*100:5.1f} %   cos(A,B) = {cs:.4f}   max|B-k*A| = {np.abs(Bv-k*Av).max():.3f}")
np.savez(f'{R}/analysis/pitch_kernel_B.npz', u=uu, B=B, A=A, nodes=nodes, c=c)
# figure
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
uw = uu; aw = 2 * math.pi * np.array([float(we.phi(2 * x)) for x in uw])
k10 = 0.1213
for a, lg in zip(ax[:2], (True, False)):
    a.plot(uu, A, color='#f47230', lw=2, label=r'$A_c$ (plunge)'); a.plot(uu, B, color='#257de0', lw=2, label=r'$B$ (camber, P3 + P1)')
    a.plot(uw, aw / 4, color='#8a8a8a', ls='--', lw=1.3, label=r'inviscid $B=(b/2)\,2\pi\Phi$')
    a.axhline(0, color='#666', lw=0.5); a.set_xlabel('u'); a.grid(color='#e6e6e6', lw=0.5)
    if lg: a.set_xscale('log')
    else: a.set_xlim(0, 40)
ax[0].legend(frameon=False, fontsize=8); ax[0].set_title('(a) kernels, log u', loc='left', fontsize=10)
ax[1].set_title('(b) kernels, linear u', loc='left', fontsize=10)
ax[2].plot(uu, B / (b * A), color='#257de0', lw=2); ax[2].axhline(0.5, color='#8a8a8a', ls='--', lw=1); ax[2].text(30, 0.52, 'inviscid ½', color='#666', fontsize=8)
ax[2].set_xscale('log'); ax[2].set_xlabel('u'); ax[2].set_ylabel(r'$a_0(u)=B/(bA_c)$'); ax[2].grid(color='#e6e6e6', lw=0.5)
ax[2].axvspan(1, 40, color='#257de0', alpha=0.05); ax[2].text(1.1, -0.2, 'P1 deconvolution', fontsize=8, color='#666')
ax[2].set_title('(c) rule point a₀(u)', loc='left', fontsize=10)
fig.tight_layout(); out = f'{R}/analysis/figs/pitch_kernel_B.png'; fig.savefig(out, dpi=150); print(out)
