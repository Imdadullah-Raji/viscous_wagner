#!/usr/bin/env python3
"""Score the Re 1000 PK2-x50 blind prediction (mid-chord pitch sinusoid, k = 2) against the CFD run (as Re 500 vk2_check.py).
Pass rule fixed before the run: first-harmonic amplitude within 2 %, phase within 2 deg (fit over the last 4 full periods,
s = t - t0 in [pi, 3 pi]), and time-domain max |C_L - prediction| for t >= 0.1 within 2 % of peak |C_L|.
Checks the prediction sha256 first.  Forces: results_B/PK2-x50 (restart dirs merged, first sample of each dropped).
Run: cd re1000/analysis && python3 score_PK2x50.py
"""
import os, glob, hashlib, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..')
pf = os.path.join(H, 'blind', 'prediction_PK2-x50.dat')
SHA = 'fc006350bdea15e17868ca0a3ca39f8dad134ce5cec9f3b916a2a9197aa1e5ab'
assert hashlib.sha256(open(pf, 'rb').read()).hexdigest() == SHA, 'prediction file changed!'
print(f'prediction sha256 OK ({SHA[:12]}...)')
fs = sorted(glob.glob(f'{R}/results_B/PK2-x50/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
a = np.vstack([np.loadtxt(f, comments='#')[(0 if k == 0 else 1):, :4] for k, f in enumerate(fs)])
a = a[np.argsort(a[:, 0], kind='stable')]; _, i = np.unique(a[::-1, 0], return_index=True); a = a[::-1][i]
t, cl = a[:, 0], a[:, 3]
P = np.loadtxt(pf); pred = np.interp(t, P[:, 0], P[:, 2]); p34 = np.interp(t, P[:, 0], P[:, 3])
t0, w = 0.1, 4.0; T = 2 * np.pi / w; s = t - t0
nP = int(np.floor(s[-1] / T + 1e-9))
print(f"CFD: {len(t)} samples, t {t[0]:.4g}..{t[-1]:.4g} ({nP} full periods), restart dirs {[f.split('/')[-2] for f in fs]};"
      f"  pre-motion max|C_L| {np.abs(cl[(t > 0.05) & (t < 0.1)]).max():.2e}")
assert nP >= 6, 'record shorter than planned'
def harm(y, m):
    S = s[m]; M = np.column_stack([np.ones_like(S), np.sin(w * S), np.cos(w * S), np.sin(2 * w * S), np.cos(2 * w * S)])
    c = np.linalg.lstsq(M, y[m], rcond=None)[0]; z = c[1] + 1j * c[2]
    return abs(z), np.degrees(np.angle(z)), c[0], abs(c[3] + 1j * c[4])
lo = nP - 4; win = (s >= lo * T) & (s <= nP * T)
print(f"harmonic window s in [{lo*T:.4f}, {nP*T:.4f}]")
am, pm, cm, h2 = harm(cl, win); ap, pp, _, _ = harm(pred, win); a3, p3, _, _ = harm(p34, win)
print(f"{'measured':>11}: amplitude {am:.5e}  phase {pm:+7.2f} deg  mean {cm:+.2e}  2nd harmonic {h2:.2e}")
print(f"{'two-kernel':>11}: amplitude {ap:.5e}  phase {pp:+7.2f} deg")
print(f"{'3/4 rule':>11}: amplitude {a3:.5e}  phase {p3:+7.2f} deg")
m = s >= 0; pk = np.abs(cl[m]).max(); e = np.abs(cl - pred)[m]; j = np.argmax(e)
ok = [abs(am / ap - 1) <= 0.02, abs(pm - pp) <= 2.0, e.max() <= 0.02 * pk]
print(f"1. amplitude error {100*(am/ap-1):+.2f} %  (<= 2 %)     {'PASS' if ok[0] else 'FAIL'}")
print(f"2. phase error     {pm-pp:+.2f} deg (<= 2 deg)   {'PASS' if ok[1] else 'FAIL'}")
print(f"3. time-domain max |err| {e.max():.3e} at t = {t[m][j]:.3f} ({100*e.max()/pk:.2f} % of peak {pk:.4e}; <= 2 %)  {'PASS' if ok[2] else 'FAIL'}")
for lo_, hi_ in ((0.1, 0.1 + T), (0.1 + T, 0.1 + 2 * T), (0.1 + 2 * T, 10)):
    q = (t >= lo_) & (t <= hi_); print(f"   window t in [{lo_:.3f}, {hi_:.3f}]: max |err| {np.abs(cl - pred)[q].max()/pk*100:.2f} % of peak")
print(f"   3/4 rule time-domain max |err| {np.abs(cl - p34)[m].max():.3e} ({np.abs(cl - p34)[m].max()/pk*100:.1f} %);"
      f"  3/4 amplitude error {100*(am/a3-1):+.1f} %, phase error {pm-p3:+.2f} deg")
np.savez(os.path.join(H, 'blind', 'score_PK2x50.npz'), t=t, cl=cl)
print(f"\nVERDICT (two-kernel): {'PASS' if all(ok) else 'FAIL'}")
