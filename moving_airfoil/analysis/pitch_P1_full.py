#!/usr/bin/env python3
"""P1 (mid-chord pitch, smootherstep ramp, dA 0.5 deg, T_p = 1, t0 = 0.1) over the full run to t = 40 (2026-12-09).
PITCH_DESIGN.md §6.  1. held-angle identity  2. blind test against analysis/pitch/prediction_mid_Tp1.0.dat
3. zero-fit superposition check: DeltaC_L(t) = (B * thetaddot)(t) with B(u) from P3 (analysis/pitch_B_P3.npz, u <= 1.0)
4. late B: for t past the ramp DeltaC_L(t) = int B'(t-s) thetadot(s) ds ~= theta_f B'(t - 0.6), integrated for B(inf).
Restart artifact (PITCH_DESIGN.md §3): the first forceCoeffs sample of every restart directory is dropped.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/pitch_P1_full.py
"""
import glob, math, os, numpy as np
import plunge_data as pd
R = pd.ROOT; CASE = 'pitch/pitch_mid_da0.5_Tp1'
def load(case):
    fs = sorted(glob.glob(f'{R}/{case}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
    a = np.vstack([np.loadtxt(f)[(0 if k == 0 else 1):, :4] for k, f in enumerate(fs)])
    a = a[np.argsort(a[:, 0], kind='stable')]; _, i = np.unique(a[::-1, 0], return_index=True); a = a[::-1][i]
    return a[:, 0], a[:, 3]
tp, cp = load(CASE)
g, Ltw = pd.lift(pd.RUNS[1.0], 1.0); DT = g[1] - g[0]
th_f = math.radians(0.5); x = np.clip((g - 0.1) / 1.0, 0, 1)
thd = th_f * 30 * x**2 * (1 - x)**2; tdd = np.where((x > 0) & (x < 1), th_f * 60 * x * (1 - x) * (1 - 2 * x), 0)
Cp = np.interp(g, tp, cp); dL = Cp - Ltw
P = np.loadtxt(f'{R}/analysis/pitch/prediction_mid_Tp1.0.dat'); pred = lambda c: np.interp(g, P[:, 0], P[:, c])
z = np.load(f'{R}/analysis/pitch_B_P3.npz'); uB, BB = z['u'], z['B']
Bg = np.where(g <= uB.max(), np.interp(g, uB, BB, left=0.0), np.nan)        # B on the P1 grid, age = g
sup = np.convolve(tdd, np.nan_to_num(Bg))[:len(g)] * DT; sup[g - 0.1 > uB.max()] = np.nan
print(f"P1 to t = {tp[-1]:g};  twin to {g[-1]:g};  restart dirs: {[f.split('/')[-2] for f in sorted(glob.glob(f'{R}/{CASE}/postProcessing/forceCoeffs/*/'))]}")
print(f"{'t':>5} {'C_L pitch':>11} {'C_L twin':>11} {'DeltaC_L':>11} {'from P3 B':>11} {'blind pred':>11} {'meas-pred':>10} {'spread':>9}")
for T in (0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.1, 1.3, 1.6, 2, 3, 5, 10, 20, 30, 40):
    i = int(round(T / DT)); sp = pred(3)[i] - pred(2)[i]
    print(f"{T:5.2f} {Cp[i]:11.5e} {Ltw[i]:11.5e} {dL[i]:+11.3e} {sup[i]:+11.3e} {pred(1)[i]:11.5e} {Cp[i]-pred(1)[i]:+10.2e} {sp:9.2e}")
# 1. held-angle identity
for a_, b_ in ((10, 40), (39, 40)):
    m = (g >= a_) & (g <= b_); print(f"held-angle |DeltaC_L| max on [{a_},{b_}]: {np.abs(dL[m]).max():.2e}")
# 2. blind test (§6.1): ramp |err| <= family spread (1.5 % of peak), after the ramp <= max(spread, 1e-4)
pk = np.abs(Cp).max(); ramp = (g >= 0.1) & (g <= 1.1); post = g > 1.1
e = np.abs(Cp - pred(1)); sp = pred(3) - pred(2)
print(f"blind test: ramp max|err| = {e[ramp].max():.3e} ({e[ramp].max()/pk*100:.2f} % of peak C_L {pk:.4e}), allowed {0.015*pk:.2e};"
      f"  after ramp max|err| = {e[post].max():.3e}, allowed {max(sp[post].max(), 1e-4):.2e}")
# 3. superposition from P3
m = (g >= 0.15) & np.isfinite(sup)
print(f"P3 -> P1 superposition (t in [0.15, {g[m].max():.2f}]): max|DeltaC_L - B*thdd| = {np.abs(dL[m]-sup[m]).max():.2e}"
      f" against max|DeltaC_L| {np.abs(dL[m]).max():.2e}")
# 4. late B'
print("late: B'(u) ~ DeltaC_L/theta_f at u = t - 0.6")
for T in (2, 3, 5, 7, 10, 15, 20, 30, 40):
    i = int(round(T / DT)); print(f"  u {T-0.6:5.1f}  B' ~ {dL[i]/th_f:+.4e}")
for u1 in (1.0, 1.5):
    t1 = u1 + 0.6; m = g >= t1; I = dL[m].sum() * DT / th_f
    iB = np.argmin(abs(uB - u1)); print(f"B(inf) ~ B({u1}) + int_{{u>{u1}}} B' = {BB[iB]:.4f} + {I:.4f} = {BB[iB]+I:.4f}  (record to u = 39.4)")
