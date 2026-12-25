#!/usr/bin/env python3
"""Re 300 (2026-12-24, copy of re100/analysis/pitch_B_rs_re100.py): early pitch kernel B(u <= 1) from the mid-chord pitch rate step PS0.01-x50 minus its plunge twin
HS0.01, and the A_c readings of the three plunge rate steps HS0.005 / HS0.01 / HS0.02.  Same recipe as Re 1000
(re1000/analysis/kernels_final_re1000.py section 1):
    DeltaC_L = thetadot0 [B(u) - B(u - Tr)],  u = t - t0 - tau/2  ->  B(u) = DeltaC_L/thetadot0 (+ B(u - Tr) for u >= Tr).
Pitch C_L is inertial = wind axes; the plunge twin is rotated to wind axes; first sample of each pitch restart dir dropped.
Output: pitch_B_rs_re300.npz (u, B, readings), pitch_B_rs_re300.out
Run: cd re300/analysis && python3 pitch_B_rs_re300.py
"""
import glob, math, os, numpy as np
from crossconv_re300 import raw
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, '..'); MA = os.path.join(R, '..')
rep = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); rep.append(s)
DA = math.radians(0.5); V = math.tan(DA); T0, TR, TAU = 0.1, 0.5, 0.01; thd0 = DA / TR; vd0 = V / TR
med = lambda y, k=10: np.median(np.lib.stride_tricks.sliding_window_view(np.pad(y, k, mode='edge'), 2 * k + 1), axis=1)

def load_pitch(d):
    parts = []
    for f in sorted(glob.glob(f'{R}/{d}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2])):
        a = np.loadtxt(f, comments='#')[:, :4]; st = float(f.split('/')[-2]); parts.append((st, a if st == 0 else a[1:]))
    out = [p[p[:, 0] <= (parts[i + 1][0] + 1e-9 if i + 1 < len(parts) else 1e99)] for i, (_, p) in enumerate(parts)]
    a = np.vstack(out); assert (np.diff(a[:, 0]) > 0).all(); return a[:, 0], a[:, 3]
def Fint(u, tau):
    X = np.clip(u / tau, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= tau, u - 0.5 * tau, tau * X**4 * (X * X - 3 * X + 2.5)))
def rs_twin(src, tau):
    t, cd, cl = raw(src)
    th = np.arctan(V / TR * (Fint(t - T0, tau) - Fint(t - T0 - TR, tau)))
    return t, (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2

tp, cp = load_pitch('results_B/PS0.01-x50')
# mover-off switch at t = 0.65 leaves a decaying transient (+1.1e-4 at the first step, 1.7e-7 by t = 0.70) that a
# mover-ON continuation of the same t = 0.65 state (PS0.01-x50-monchk, local, 2026-12-18) does not have:
# replace (0.65, 0.70] by the mover-on forces.
_f = f'{R}/results_B/PS0.01-x50-monchk/postProcessing/forceCoeffs/0.65/forceCoeffs.dat'   # Re 300: $HOST_B run, pulled 2026-12-26
_a = np.loadtxt(_f, comments='#') if os.path.exists(_f) else np.zeros((0, 4))
if len(_a) and _a[-1, 0] >= 0.70 - 1e-9:
    _w = (tp > 0.65 + 1e-9) & (tp <= 0.70 + 1e-9); assert np.allclose(np.interp(tp[_w], _a[:, 0], _a[:, 0]), tp[_w])
    P(f"splice mover-on (0.65, 0.70]: max|off - on| {np.abs(cp[_w] - np.interp(tp[_w], _a[:, 0], _a[:, 3])).max():.2e}, at t = 0.70 {abs(cp[_w][-1] - _a[-1, 3]):.1e}")
    cp = cp.copy(); cp[_w] = np.interp(tp[_w], _a[:, 0], _a[:, 3])
else:
    _w = (tp > 0.65 + 1e-9) & (tp <= _a[-1, 0] + 1e-9) if len(_a) else tp < 0
    P(f"PRELIMINARY: mover-on run PS0.01-x50-monchk not finished (to t = {_a[-1,0] if len(_a) else 0:.5f}); NO splice, the mover-off"
      f" switch transient stays on u in (0.545, 0.595]" + (f"; off - on so far max {np.abs(cp[_w] - np.interp(tp[_w], _a[:, 0], _a[:, 3])).max():.2e}" if _w.any() else ''))
tt, Lt = rs_twin('HS0.01/postProcessing', TAU)
P(f"PS0.01-x50: {len(tp)} samples to t = {tp[-1]:.5g} (dt {np.median(np.diff(tp)):.1e});  HS0.01 twin to {tt[-1]:.5g}")
g = tp; Lw = np.interp(g, tt, Lt); dL = cp - Lw; u = g - T0 - TAU / 2
P(f"pre-motion: max|DeltaC_L| (t < t0) = {np.abs(dL[g < T0]).max():.2e};  max|C_L,pitch| = {np.abs(cp[g < T0]).max():.2e}")
i65 = np.searchsorted(g, 0.65); j = slice(i65 - 3, i65 + 5)
P("after the splice, DeltaC_L around t = 0.65:", ' '.join(f'{x:+.4e}' for x in dL[j]))
d2 = np.abs(np.diff(dL, 2)); P(f"  max |2nd difference| of DeltaC_L near t = 0.65 and 0.70: {d2[np.searchsorted(g, 0.70)-5:np.searchsorted(g, 0.70)+5].max():.2e}; {d2[i65-5:i65+5].max():.2e}, elsewhere on t in [0.62, 1.1] median {np.median(d2[(g[1:-1] > 0.62) & (g[1:-1] < 1.1)]):.2e}")
Braw = dL / thd0
k = u - TR >= u[0]; B = Braw.copy()
for _ in range(3):
    Bn = Braw.copy(); Bn[k] = Braw[k] + np.interp(u[k] - TR, u, B); B = Bn
sel = u >= 0.005; uB, BB = u[sel], B[sel]

rd = {}
for name, tau in (('HS0.005', 0.005), ('HS0.01', 0.01), ('HS0.02', 0.02)):
    src = f'{name}/postProcessing'
    if not glob.glob(f'{R}/{src}/forceCoeffs/*/forceCoeffs.dat'): continue
    t_, L_ = rs_twin(src, tau)
    if t_[-1] < 1.0: P(f"({name} incomplete: to t = {t_[-1]:.3f})")
    rd[name] = (t_ - T0 - tau / 2, med(np.gradient(L_, t_) / vd0))
fz = np.load(f'{HERE}/deconv_5run/fit.npz')
P("\nA_c readings (dC_L/dt / vdot0, 21-sample median) vs deconvolved A_c (5-ramp fit):")
P(f"{'u':>6} " + ' '.join(f'{n:>9}' for n in rd) + f" {'deconv':>9}" + ''.join(f' {n+"/HS0.01-1":>14}' for n in rd if n != 'HS0.01'))
for U in (0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.06, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45):
    v = {n: np.interp(U, *rd[n]) for n in rd}
    P(f"{U:6.4f} " + ' '.join(f'{v[n]:9.4f}' for n in rd) + f" {np.interp(U, fz['nodes'], fz['Ac']):9.4f}"
      + ''.join(f' {v[n]/v["HS0.01"]-1:+14.2e}' for n in rd if n != 'HS0.01'))

P("\nEarly pitch kernel B (rate step):")
z1 = np.load(f'{MA}/re1000/analysis/kernels_final/kernels.npz'); z0 = np.load(f'{MA}/re100/analysis/pitch_B_rs_re100.npz'); z5 = np.load(f'{MA}/analysis/pitch_kernel_B.npz')
P(f"{'u':>6} {'Re 100':>9} {'Re 300':>9} {'Re 500':>9} {'Re 1000':>9}")
for U in (0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.5, 0.75, 1.0):
    P(f"{U:6.3f} {np.interp(U, z0['u'], z0['B']):+9.4f} {np.interp(U, uB, BB):+9.4f} {np.interp(U, z5['u'], z5['B']):+9.4f} {np.interp(U, z1['u'], z1['B']):+9.4f}")
zc = uB[np.argmax(BB > 0)] if (BB > 0).any() else np.nan
P(f"Re 300: B(0.005) {BB[0]:+.4f}; zero crossing u = {zc:.4f};  min B on [0.005, 1] {BB[uB <= 1].min():+.4f} at u = {uB[np.argmin(np.where(uB <= 1, BB, 9))]:.4f}")
zc0 = z0['u'][np.argmax(z0['B'] > 0)]
P(f"zero crossing: Re 100 {zc0:.4f}, Re 300 {zc:.4f}, Re 500 0.1485, Re 1000 0.0838 -> exponents 100->300 {math.log(zc/zc0)/math.log(300/100):+.3f}, 300->500 {math.log(0.1485/zc)/math.log(500/300):+.3f}, 500->1000 {math.log(0.0838/0.1485)/math.log(2):+.3f}")
np.savez(f'{HERE}/pitch_B_rs_re300.npz', u=uB, B=BB, dL=dL, t=g, **{f'A_{n}': np.c_[rd[n]] for n in rd})
open(f'{HERE}/pitch_B_rs_re300.out', 'w').write('\n'.join(rep) + '\n')
