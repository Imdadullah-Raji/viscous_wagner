#!/usr/bin/env python3
"""Score the Re 1000 PR1-x25 blind prediction (quarter-chord pitch ramp) against the CFD run (as Re 500 score_P4.py).
Pass rule fixed before the run: two-kernel max|C_L,CFD - C_L,pred| over t in [0.1, 5] <= 2 % of peak |C_L,CFD|.
Checks the prediction sha256 first.  Forces: results_cfdtest/PR1-x25 (restart dirs merged, first sample of each dropped).
Run: cd re1000/analysis && python3 score_PR1x25.py
"""
import os, glob, hashlib, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..')
pf = os.path.join(H, 'blind', 'prediction_PR1-x25.dat')
SHA = '05d4a6861827a594c9c9ce562c72d3157cc08734245a6b739742d721863d36ef'
assert hashlib.sha256(open(pf, 'rb').read()).hexdigest() == SHA, 'prediction file changed!'
print(f'prediction sha256 OK ({SHA[:12]}...)')
Pd = np.loadtxt(pf)
parts = []
for f in sorted(glob.glob(f'{R}/results_cfdtest/PR1-x25/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2])):
    a = np.loadtxt(f, comments='#')[:, :4]; st = float(f.split('/')[-2]); parts.append((st, a if st == 0 else a[1:]))
out = [p[p[:, 0] <= (parts[i + 1][0] + 1e-9 if i + 1 < len(parts) else 1e99)] for i, (_, p) in enumerate(parts)]
a = np.vstack(out); assert (np.diff(a[:, 0]) > 0).all(); t, cl = a[:, 0], a[:, 3]
pre = (t > 0.05) & (t < 0.1)
print(f"CFD: {len(t)} samples, t {t[0]:.4g}..{t[-1]:.4g}, restart dirs {[p[0] for p in parts]};  pre-motion max|C_L| {np.abs(cl[pre]).max():.2e}")
w = (t >= 0.1) & (t <= 5.0); tw, cw = t[w], cl[w]; pk = np.abs(cw).max()
print(f"CFD peak |C_L| {pk:.5e} at t = {tw[np.abs(cw).argmax()]:.3f}   (prediction {np.abs(Pd[:,2]).max():.5e} at {Pd[np.abs(Pd[:,2]).argmax(),0]:.3f})")
res = {}
for j, nm in ((2, 'two-kernel'), (3, '3/4 rule'), (4, 'no pivot shift')):
    e = cw - np.interp(tw, Pd[:, 0], Pd[:, j]); i = np.abs(e).argmax(); res[nm] = np.abs(e).max() / pk
    rw = tw <= 1.1; po = tw > 1.1
    print(f"  {nm:>15}: max|err| {np.abs(e).max():.3e} = {res[nm]*100:5.2f} % of peak at t = {tw[i]:.3f}"
          f"   (ramp t<=1.1: {np.abs(e[rw]).max()/pk*100:5.2f} %, after: {np.abs(e[po]).max()/pk*100:5.2f} %)   {'PASS' if res[nm] <= 0.02 else 'FAIL'}")
print(f"{'t':>5} {'CFD':>11} {'two-kernel':>11} {'3/4 rule':>11} {'no shift':>11}")
for T in (0.15, 0.2, 0.3, 0.4, 0.5, 0.546, 0.6, 0.7, 0.8, 1.0, 1.1, 1.2, 1.5, 2, 3, 4, 5):
    i = np.argmin(abs(t - T)); print(f"{t[i]:5.3f} {cl[i]:+11.4e} " + ' '.join(f'{np.interp(t[i], Pd[:,0], Pd[:,j]):+11.4e}' for j in (2, 3, 4)))
np.savez(os.path.join(H, 'blind', 'score_PR1x25.npz'), t=t, cl=cl)
print(f"\nVERDICT (two-kernel, 2 % rule): {'PASS' if res['two-kernel'] <= 0.02 else 'FAIL'}")
