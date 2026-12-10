#!/usr/bin/env python3
"""V-k2 validation (PITCH_DESIGN.md §10): measured C_L of the mid-chord pitch sinusoid against the blind prediction.
Pass rule (fixed before launch): first-harmonic amplitude within 2 %, phase within 2 deg (fit over the last 4 full
periods, s in [pi, 3 pi]), and time-domain max |C_L - prediction| for t >= 0.1 within 2 % of peak |C_L|.
Works on a partial record too (then the harmonic fit uses the last 4 periods that exist, flagged PARTIAL).
Run: cd moving_airfoil && python3 analysis/vk2_check.py [caseDir]
"""
import glob, os, sys, hashlib, numpy as np
H_ = os.path.dirname(os.path.abspath(__file__)); R = os.path.dirname(H_)
CASE = sys.argv[1] if len(sys.argv) > 1 else os.path.join(R, 'pitch', 'pitch_mid_sin_k2')
PRED = os.path.join(H_, 'pitch', 'prediction_sin_k2.dat')
SHA = 'f55e1d031dd769db16fc53a0423f161aae5e3e886bb783d6ebd65d2b205cc377'
assert hashlib.sha256(open(PRED, 'rb').read()).hexdigest() == SHA, 'prediction file changed since it was frozen'
fs = sorted(glob.glob(f'{CASE}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
a = np.vstack([np.loadtxt(f)[(0 if k == 0 else 1):, :4] for k, f in enumerate(fs)])   # drop restart's 1st sample
a = a[np.argsort(a[:, 0], kind='stable')]; _, i = np.unique(a[::-1, 0], return_index=True); a = a[::-1][i]
t, cl = a[:, 0], a[:, 3]
P = np.loadtxt(PRED); pred = np.interp(t, P[:, 0], P[:, 2]); p34 = np.interp(t, P[:, 0], P[:, 3])
t0, w = 0.1, 4.0; T = 2 * np.pi / w; s = t - t0
nP = int(np.floor(s[-1] / T + 1e-9)); full = nP >= 6
def harm(y, m):
    S = s[m]; M = np.column_stack([np.ones_like(S), np.sin(w * S), np.cos(w * S), np.sin(2 * w * S), np.cos(2 * w * S)])
    c = np.linalg.lstsq(M, y[m], rcond=None)[0]; z = c[1] + 1j * c[2]
    return abs(z), np.degrees(np.angle(z)), c[0]
print(f"record to t = {t[-1]:.4f} ({nP} full periods; restart dirs {[f.split('/')[-2] for f in fs]})")
if nP < 2: sys.exit('fewer than 2 full periods: harmonic test not yet possible')
lo = max(nP - 4, 1); win = (s >= lo * T) & (s <= nP * T)
print(f"harmonic window s in [{lo*T:.4f}, {nP*T:.4f}]" + ('' if full else '   PARTIAL: verdict provisional'))
am, pm, cm = harm(cl, win); ap, pp, _ = harm(pred, win); a3, p3, _ = harm(p34, win)
print(f"{'measured':>11}: amplitude {am:.5e}  phase {pm:+7.2f} deg  mean {cm:+.2e}")
print(f"{'two-kernel':>11}: amplitude {ap:.5e}  phase {pp:+7.2f} deg")
print(f"{'3/4 rule':>11}: amplitude {a3:.5e}  phase {p3:+7.2f} deg")
m = s >= 0; pk = np.abs(cl[m]).max(); e = np.abs(cl - pred)[m]; j = np.argmax(e)
ok = [abs(am / ap - 1) <= 0.02, abs(pm - pp) <= 2.0, e.max() <= 0.02 * pk]
print(f"1. amplitude error {100*(am/ap-1):+.2f} %  (<= 2 %)     {'PASS' if ok[0] else 'FAIL'}")
print(f"2. phase error     {pm-pp:+.2f} deg (<= 2 deg)   {'PASS' if ok[1] else 'FAIL'}")
print(f"3. time-domain max |err| {e.max():.3e} at t = {t[m][j]:.3f} ({100*e.max()/pk:.2f} % of peak {pk:.4e}; <= 2 %)  {'PASS' if ok[2] else 'FAIL'}")
print(f"   3/4 rule time-domain max |err| {np.abs(cl - p34)[m].max():.3e}")
print(f"VERDICT: {'PASS' if all(ok) else 'FAIL'}" + ('' if full else ' (provisional, partial record)'))
