#!/usr/bin/env python3
"""BLIND predictions for the Re 100 validation runs (2026-12-18), written BEFORE any of their forces are read.
Same model and recipe as Re 500 (analysis/predict_P4.py, analysis/predict_sin_pitch.py).

Kernels: kernels_final/kernels.npz (kernels_final_re100.py): m, A_c (5-ramp deconvolution; HS0.005 reading spliced on
[0.005, 0.025], HS0.01 on (0.025, 0.15]), B (PS0.01-x50 - HS0.01 on u <= 1, joint PR1/PR0.5 ramp deconvolution beyond);
B held at B(0.005) below.  Same code as re1000/analysis/predict_blind_re1000.py; pass rules unchanged.
Model (kernels referred to MID-CHORD; pivot x_p enters through kinematics only):
    w0 = theta + (1/2 - x_p) thetadot,   C_L = m w0' + (A_c * w0')(t) + (B * theta'')(t).
1. PR1-x25: pitch ramp about the quarter chord, theta = 0.5 deg * smootherstep((t - 0.1)/1), x_p = 0.25, t <= 5.
   Columns: t, theta, C_L two-kernel, C_L 3/4 rule (B = (b/2) A_c), C_L no pivot shift (w0 = theta).
   Pass rule (fixed, as Re 500 P4): two-kernel max|C_L,CFD - C_L,pred| over t in [0.1, 5] <= 2 % of peak |C_L,CFD|.
2. PK2-x50: mid-chord pitch sinusoid k = 2 (w = 4), theta_A = 0.5 deg, t0 = 0.1, amplitude eased in by smootherstep over
   the first period, t <= 10.  Columns: t, theta, C_L two-kernel, C_L 3/4 rule.  Theodorsen first harmonic printed.
   Pass rule (fixed, as Re 500 V-k2): first-harmonic amplitude within 2 %, phase within 2 deg (last 4 full periods),
   time-domain max|C_L - pred| for t >= 0.1 within 2 % of peak |C_L|.
Output: blind/prediction_PR1-x25.dat, blind/prediction_PK2-x50.dat, blind/SHA256SUMS (also kernels.npz), blind/predict.out
Run: cd re100/analysis && python3 predict_blind_re100.py
"""
import os, hashlib, numpy as np
from scipy.signal import fftconvolve
from scipy.special import hankel2

H = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H, 'blind'); os.makedirs(OUT, exist_ok=True)
KF = os.path.join(H, 'kernels_final', 'kernels.npz')
for f in ('prediction_PR1-x25.dat', 'prediction_PK2-x50.dat'):
    assert not os.path.exists(os.path.join(OUT, f)), f'{f} exists: predictions are frozen, not regenerated'
z = np.load(KF); U = z['u']; du = U[1] - U[0]; m = float(z['m']); Ac = z['Ac'].copy(); B = z['B'].copy()
B[U < 0.005] = B[np.searchsorted(U, 0.005)]
b = 0.5; rep = []
def P(s): print(s); rep.append(s)
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest()
P(f"kernels {KF}  sha256 {sha(KF)}\nm = {m:.5f}, A_c(39.9) = {Ac[-1]:.4f}, B(39.9) = {B[-1]:.4f}, du = {du:g}")
def conv(K, g, n): return fftconvolve(g, K[:n])[:n] * du

# ---------------------------------------------------------------- 1. PR1-x25
XP, t0, Tp, thf, TEND = 0.25, 0.1, 1.0, np.radians(0.5), 5.0
t = np.arange(0, TEND + du / 2, du); n = len(t)
x = np.clip((t - t0) / Tp, 0, 1); inr = (t > t0) & (t < t0 + Tp)
th = thf * x**3 * (6 * x * x - 15 * x + 10); th1 = thf * 30 * x**2 * (1 - x)**2 / Tp
th2 = np.where(inr, thf * 60 * x * (1 - x) * (1 - 2 * x) / Tp**2, 0.0)
w1 = th1 + (0.5 - XP) * th2
CL = m * w1 + conv(Ac, w1, n) + conv(B, th2, n)
CL34 = m * w1 + conv(Ac, w1, n) + conv(b / 2 * Ac, th2, n)
CLns = m * th1 + conv(Ac, th1, n) + conv(B, th2, n)
p1 = os.path.join(OUT, 'prediction_PR1-x25.dat')
np.savetxt(p1, np.column_stack([t, th, CL, CL34, CLns]), fmt='%.10e',
           header='PR1-x25 blind prediction 2026-12-18 (Re 100): pitch about x_p = 0.25, 0.5 deg smootherstep, Tp = 1, t0 = 0.1\n'
                  f't  theta[rad]  CL_two_kernel  CL_3/4_rule  CL_no_pivot_shift   (m = {m:.5f})')
pk = np.abs(CL).max()
P(f"\nPR1-x25: peak |C_L| two-kernel {pk:.5e} at t = {t[np.abs(CL).argmax()]:.3f};  pass band 2 % of peak = {0.02*pk:.3e}")
for T in (0.15, 0.2, 0.3, 0.5, 0.6, 0.8, 1.0, 1.1, 1.5, 2, 3, 5):
    i = int(round(T / du)); P(f"  t {T:4.2f}  two-kernel {CL[i]:+.5e}  3/4 rule {CL34[i]:+.5e}  no shift {CLns[i]:+.5e}")
P(f"  max|3/4 rule - two-kernel| = {np.abs(CL34-CL).max():.3e} ({np.abs(CL34-CL).max()/pk*100:.1f} % of peak);"
  f"  max|no shift - two-kernel| = {np.abs(CLns-CL).max():.3e} ({np.abs(CLns-CL).max()/pk*100:.1f} %)")

# ---------------------------------------------------------------- 2. PK2-x50
k = 2.0; w = 2 * k; T = 2 * np.pi / w; thA = np.radians(0.5); TEND = 10.0
t = np.arange(0, TEND + du / 2, du); n = len(t); s = t - t0
x = np.clip(s / T, 0, 1); on = (s > 0) & (s < T)
E = x**3 * (6 * x**2 - 15 * x + 10); E1 = np.where(on, 30 * x**2 * (1 - x)**2 / T, 0); E2 = np.where(on, 60 * x * (1 - x) * (1 - 2 * x) / T**2, 0)
sn, cs = np.sin(w * s), np.cos(w * s)
th = np.where(s > 0, thA * E * sn, 0); th1 = np.where(s > 0, thA * (E1 * sn + E * w * cs), 0)
th2 = np.where(s > 0, thA * (E2 * sn + 2 * E1 * w * cs - E * w**2 * sn), 0)
CL = m * th1 + conv(Ac, th1, n) + conv(B, th2, n)
CL34 = m * th1 + conv(Ac, th1, n) + conv(b / 2 * Ac, th2, n)
nP = int(np.floor((TEND - t0) / T)); win = (s >= (nP - 4) * T) & (s <= nP * T)
def harm(y):
    S_ = s[win]; M = np.column_stack([np.ones_like(S_), np.sin(w * S_), np.cos(w * S_), np.sin(2 * w * S_), np.cos(2 * w * S_)])
    c = np.linalg.lstsq(M, y[win], rcond=None)[0]; zz = c[1] + 1j * c[2]; return abs(zz), np.degrees(np.angle(zz)), c[0]
Ck = hankel2(1, k) / (hankel2(1, k) + 1j * hankel2(0, k))
zT = thA * ((np.pi / 2) * 1j * w + 2 * np.pi * Ck * (1 + 0.5 * b * 1j * w))
p2 = os.path.join(OUT, 'prediction_PK2-x50.dat')
np.savetxt(p2, np.column_stack([t, th, CL, CL34]), fmt='%.10e',
           header=f'PK2-x50 blind prediction 2026-12-18 (Re 100): mid-chord pitch, k=2, thetaA=0.5deg, t0=0.1, smootherstep ease over T={T:.6f}\n'
                  f't  theta[rad]  CL_two_kernel  CL_3/4_rule   (m = {m:.5f})')
P(f"\nPK2-x50: {nP} full periods to t = {TEND}; harmonic window s in [{(nP-4)*T:.4f}, {nP*T:.4f}];  peak |C_L| two-kernel {np.abs(CL).max():.5e}")
for nm, y in (('two-kernel', CL), ('3/4 rule', CL34)):
    a, ph, c0 = harm(y); P(f"  {nm:>11}: amplitude {a:.5e}  phase {ph:+7.2f} deg  mean {c0:+.2e}")
P(f"  {'Theodorsen':>11}: amplitude {abs(zT):.5e}  phase {np.degrees(np.angle(zT)):+7.2f} deg")
P(f"  max|two-kernel - 3/4 rule| = {np.abs(CL - CL34).max():.3e}")

open(os.path.join(OUT, 'SHA256SUMS'), 'w').write(''.join(f'{sha(p)}  {os.path.basename(p)}\n' for p in (p1, p2, KF)))
P('\n' + open(os.path.join(OUT, 'SHA256SUMS')).read())
open(os.path.join(OUT, 'predict.out'), 'w').write('\n'.join(rep) + '\n')
