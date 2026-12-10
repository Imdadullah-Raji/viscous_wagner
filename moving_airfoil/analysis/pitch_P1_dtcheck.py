#!/usr/bin/env python3
"""Time-step check of the late pitch kernel B(u), 1 < u <= 4.9 (PITCH_DESIGN.md §9, P1-h + TW1-h), 2026-12-10.

base : P1   pitch/pitch_mid_da0.5_Tp1          - TW1   matrix_cfdtest/plunge_da0.5_Tp1   (dt 5e-4 to 1.6, 1e-3 to 2, 2.5e-3 after)
half : P1-h pitch/pitch_mid_da0.5_Tp1_dthalf   - TW1-h matrix/plunge_da0.5_Tp1_dthalf    (2.5e-4 to 1.6, 5e-4 to 2, 1.25e-3 to 5)
Both on t <= 5.  B on u <= 1 is held at P3 (checked separately by T-P3); B on 1 < u <= 4.9 is deconvolved from each
DeltaC_L exactly as analysis/pitch_kernel_B.py does, but with nodes on [1, 4.9] and samples on t <= 5 for BOTH pairs,
so the two B differ only through the time step.  Pass rule (fixed before the run, §9): |dB| <= 0.01 and |da0| <= 0.01.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/pitch_P1_dtcheck.py
"""
import io, contextlib, math, numpy as np
import plunge_data as pd
with contextlib.redirect_stdout(io.StringIO()):
    import pitch_P1_full as Q
R, b = pd.ROOT, 0.5
TE = 5.0
gg, Ltw_h = pd.lift('matrix/plunge_da0.5_Tp1_dthalf/postProcessing', 1.0)
g = Q.g[Q.g <= TE]; DT = Q.DT
tp, cp = Q.load('pitch/pitch_mid_da0.5_Tp1_dthalf')
print(f"P1-h to t = {tp[-1]:g}, TW1-h to {gg[-1]:g}, grid dt {DT:g}")
dL = {'base': Q.dL[:len(g)], 'half': np.interp(g, tp, cp) - np.interp(g, gg, Ltw_h)}
tdd = Q.tdd[:len(g)]
z = np.load(f'{R}/analysis/pitch_B_P3.npz'); u3, B3 = z['u'], z['B']; U1 = 1.0
fz = np.load(f'{R}/analysis/deconv/fit.npz'); Ac = lambda u: np.interp(u, fz['nodes'], fz['Ac'])
nodes = np.r_[U1, np.geomspace(1.1, 4.9, 14)]
def hat(u, j):
    e = np.zeros(len(nodes)); e[j] = 1; return np.interp(u, nodes, e, left=0.0, right=e[-1])
ts = g[g >= 0.15][::8]; ii = np.searchsorted(g, ts)
s_idx = np.nonzero(tdd)[0]; s = g[s_idx]; w = tdd[s_idx] * DT
conv = lambda fun: np.array([(fun(t - s) * w).sum() for t in ts])
B3f = lambda u: np.where(u <= U1, np.interp(u, u3, B3, left=0.0), 0.0)
G = np.column_stack([conv(lambda u, j=j: np.where(u > U1, hat(u, j), 0.0)) for j in range(len(nodes))])
D2 = np.diff(np.eye(len(nodes)), 2, axis=0); C = np.zeros((1, len(nodes))); C[0, 0] = 1
lam = 3e-2 * np.linalg.norm(G); base_conv = conv(B3f)
out = {}
for k, d in dL.items():
    y = d[ii] - base_conv
    c = np.linalg.lstsq(np.vstack([G, lam * D2, 1e3 * C]), np.r_[y, np.zeros(len(D2)), 1e3 * np.interp(U1, u3, B3)], rcond=None)[0]
    out[k] = c; print(f"{k}: deconvolution residual rms {np.sqrt(np.mean((G @ c - y)**2)):.2e}")
print(f"\nDeltaC_L itself (pitch - twin):")
print(f"{'t':>5} {'base':>11} {'dt/2':>11} {'diff':>10}")
for T in (0.15, 0.2, 0.3, 0.5, 0.8, 1.0, 1.1, 1.3, 1.6, 2, 2.5, 3, 4, 5):
    i = min(int(round(T / DT)), len(g) - 1); print(f"{T:5.2f} {dL['base'][i]:+11.4e} {dL['half'][i]:+11.4e} {dL['half'][i]-dL['base'][i]:+10.2e}")
m = g >= 0.12; dd = np.abs(dL['half'] - dL['base'])[m]
print(f"max|diff| over t in [0.12, 5]: {dd.max():.2e} at t = {g[m][dd.argmax()]:.3f};  max|DeltaC_L| {np.abs(dL['base']).max():.2e}"
      f"  -> {dd.max()/np.abs(dL['base']).max()*100:.1f} %;  as B (/theta_dot_max) {dd.max()/(math.radians(0.5)*1.875):.4f}")
print(f"\n{'u':>5} {'B base':>9} {'B dt/2':>9} {'dB':>9} {'a0 base':>9} {'a0 dt/2':>9} {'da0':>9}")
uu = np.linspace(1.0, 4.9, 400); worst = [0, 0]
for U in (1.0, 1.25, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 4.9):
    Bb, Bh = np.interp(U, nodes, out['base']), np.interp(U, nodes, out['half']); A = Ac(U)
    print(f"{U:5.2f} {Bb:+9.4f} {Bh:+9.4f} {Bh-Bb:+9.4f} {Bb/(b*A):+9.4f} {Bh/(b*A):+9.4f} {(Bh-Bb)/(b*A):+9.4f}")
dB = np.interp(uu, nodes, out['half']) - np.interp(uu, nodes, out['base'])
da = dB / (b * Ac(uu))
print(f"\nmax|dB| on (1, 4.9] = {np.abs(dB).max():.4f}  (rule <= 0.01);  max|da0| = {np.abs(da).max():.4f}  (rule <= 0.01)"
      f"  -> {'PASS' if max(np.abs(dB).max(), np.abs(da).max()) <= 0.01 else 'FAIL'}")
np.savez(f'{R}/analysis/pitch_B_P1h.npz', nodes=nodes, B_half=out['half'], B_base=out['base'])   # used by predict_P4.py
