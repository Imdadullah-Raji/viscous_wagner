#!/usr/bin/env python3
"""Re 400 (2026-12-24, copy of re100/analysis/early_A_re100.py): A_c reading from the HS0.01 plunge rate step, against Re 500 (R10) and Re 1000 (HS0.01).
A_c(u) = (dC_L/dt)/vdot0, wind axes, u = t - t0 - tau/2, 21-sample median (as Re 500/1000).  Also the early impulse
(lift jump across the rise, ~ m vdot0) and A_c normalised by each Re's static lift slope.
Run: cd re400/analysis && python3 early_A_re400.py
"""
import glob, math, os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); MA = os.path.join(H, '..', '..')
DA = math.radians(0.5); V = math.tan(DA); T0, TR, TAU = 0.1, 0.5, 0.01; vd0 = V / TR
def raw(p):
    fs = sorted(glob.glob(f'{p}/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
    a = np.vstack([np.loadtxt(f, comments='#')[:, :4] for f in fs]); a = a[np.argsort(a[:, 0], kind='stable')]
    _, i = np.unique(a[::-1, 0], return_index=True); a = a[::-1][i]; return a[:, 0], a[:, 2], a[:, 3]
def F(u):
    X = np.clip(u / TAU, 0, 1); return np.where(u <= 0, 0.0, np.where(u >= TAU, u - 0.5 * TAU, TAU * X**4 * (X * X - 3 * X + 2.5)))
med = lambda y, k=10: np.median(np.lib.stride_tricks.sliding_window_view(np.pad(y, k, mode='edge'), 2 * k + 1), axis=1)
RUNS = {'Re 100': (f'{MA}/re100/HS0.01/postProcessing', 0.146288654 / math.radians(2)),
        'Re 400': (f'{MA}/re400/HS0.01/postProcessing', 0.1684172962 / math.radians(2)),
        'Re 500': (f'{MA}/ratestep/rs_da0.5_tau0.01/postProcessing', 0.0430566706 / math.radians(0.5)),
        'Re 1000': (f'{MA}/re1000/results_B/HS0.01/postProcessing', None)}
fz = np.load(f'{MA}/re1000/analysis/deconv_5run/fit.npz'); RUNS['Re 1000'] = (RUNS['Re 1000'][0], float(fz['Ac'][-1]))
rd = {}
for k, (p, a1) in RUNS.items():
    t, cd, cl = raw(p); th = np.arctan(V / TR * (F(t - T0) - F(t - T0 - TR))); L = (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
    u = t - T0 - TAU / 2; A = med(np.gradient(L, t) / vd0)
    pre = np.interp(T0 - 0.005, t, L); j = np.interp(T0 + TAU + 0.002, t, L)
    rd[k] = (u, A, a1, L, t)
    ok = (u > 0.008) & (u < 0.45); im = np.argmin(np.where(ok, A, 1e9))
    print(f"{k:>8}: {len(t)} samples to t {t[-1]:.3f}; static slope a1 {a1:.3f}; lift jump over the rise (t0-5e-3 -> t0+tau+2e-3) / vdot0 "
          f"= {(j-pre)/vd0:.4f};  A_c min {A[im]:.3f} at u = {u[im]:.4f};  A_c(0.45)/a1 = {np.interp(0.45, u, A)/a1:.3f}")
print(f"\n{'u':>6} " + ' '.join(f'{k:>9}' for k in rd) + '   ' + ' '.join(f'{k+"/a1":>11}' for k in rd))
for U in (0.008, 0.01, 0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.4, 0.45):
    v = [np.interp(U, rd[k][0], rd[k][1]) for k in rd]
    print(f"{U:6.3f} " + ' '.join(f'{x:9.4f}' for x in v) + '   ' + ' '.join(f'{x/rd[k][2]:11.4f}' for x, k in zip(v, rd)))
np.savez(os.path.join(H, 'early_A_re400.npz'), **{k.replace(' ', ''): np.c_[rd[k][0], rd[k][1]] for k in rd})
