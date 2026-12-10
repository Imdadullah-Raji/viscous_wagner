#!/usr/bin/env python3
"""Score the P4 blind prediction (quarter-chord pitch ramp) against the CFD run.
Pass rule fixed in predict_P4.py BEFORE the run: two-kernel max|C_L,CFD - C_L,pred| over t in [0.1, 5] <= 2 % of peak |C_L,CFD|.
Checks the prediction file sha256 first. Forces: pitch/pitch_qc_da0.5_Tp1/postProcessing/forceCoeffs/*/ (concatenated, last sample per time).
Run: cd moving_airfoil && python3 analysis/score_P4.py
"""
import numpy as np, os, glob, hashlib
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
pf = f'{R}/analysis/pitch/prediction_P4.dat'
H = 'da1f312dc10e3b9fc8258cf4a3695b4454d7a781293d78184f847c9194f41ede'
h = hashlib.sha256(open(pf, 'rb').read()).hexdigest(); assert h == H, 'prediction file changed!'
print(f'prediction sha256 OK ({h[:12]}...)')
P = np.loadtxt(pf); tp = P[:, 0]
rows = []
for d in sorted(glob.glob(f'{R}/pitch/pitch_qc_da0.5_Tp1/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda s: float(s.split('/')[-2])):
    a = np.loadtxt(d, comments='#', usecols=(0, 3)); rows.append(a)
a = np.vstack(rows); a = a[np.argsort(a[:, 0], kind='stable')]
_, ix = np.unique(a[::-1, 0], return_index=True); a = a[::-1][ix]
t, cl = a[:, 0], a[:, 1]
pre = (t > 0.05) & (t < 0.1); off = cl[pre].mean()
print(f'CFD: {len(t)} samples, t {t[0]:.4g}..{t[-1]:.4g};  pre-motion mean C_L {off:.2e}, max|.| {np.abs(cl[pre]).max():.2e}  (not subtracted)')
w = (t >= 0.1) & (t <= 5.0); tw, cw = t[w], cl[w]
pk = np.abs(cw).max(); tpk = tw[np.abs(cw).argmax()]
print(f'CFD peak |C_L| {pk:.5e} at t = {tpk:.3f}   (prediction: 5.02e-2 at 0.532)')
names = ['two-kernel', '3/4 rule', 'no pivot shift']
for j, n in enumerate(names):
    e = np.interp(tw, tp, P[:, 2 + j]) - cw; k = np.abs(e).argmax()
    r = np.sqrt(np.mean(e**2))
    print(f'{n:15s} max|err| {np.abs(e).max():.3e} = {np.abs(e).max()/pk*100:5.2f} % of peak at t = {tw[k]:.3f};  rms {r/pk*100:5.2f} %'
          + ('   -> PASS' if j == 0 and np.abs(e).max() <= 0.02 * pk else ('   -> FAIL' if j == 0 else '')))
print(f"\n{'t':>5} {'CFD':>12} {'two-kernel':>12} {'3/4 rule':>12} {'no shift':>12}")
for T in (0.12, 0.15, 0.2, 0.3, 0.4, 0.5, 0.532, 0.6, 0.8, 1.0, 1.05, 1.1, 1.2, 1.5, 2, 3, 4, 5):
    i = np.abs(t - T).argmin(); print(f'{T:5.3f} {cl[i]:+12.5e} ' + ' '.join(f'{np.interp(T, tp, P[:, 2+j]):+12.5e}' for j in range(3)))
for lo, hi in ((0.1, 1.1), (1.1, 2.5), (2.5, 5.0)):
    s = (tw >= lo) & (tw <= hi); e = np.abs(np.interp(tw[s], tp, P[:, 2]) - cw[s]).max()
    print(f'two-kernel max err on t in [{lo}, {hi}]: {e/pk*100:.2f} % of peak')
np.savez(f'{R}/analysis/pitch/score_P4.npz', t=t, cl=cl)
