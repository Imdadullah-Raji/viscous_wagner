#!/usr/bin/env python3
"""BLIND prediction for the validation run V-k2 (2026-12-09): mid-chord pitch sinusoid at k = 2, written BEFORE launch.

Motion (case pitch/pitch_mid_sin_k2, inertial frame, E800, Re 500):
    s = t - t0,  t0 = 0.1,  w = 2k = 4,  T = 2 pi / w,  theta_A = 0.5 deg
    theta(t) = theta_A * E(s) * sin(w s),   E = smootherstep(s / T) over the first period, 1 after (theta is C2).
Model (PITCH_DESIGN.md): C_L = A * w0' + B * theta'',  A = m delta + A_c,  w0 = theta for a = 0 (mid-chord pivot).
    so  C_L = m theta' + (A_c * theta')(t) + (B * theta'')(t).
Kernels exactly as analysis/empirical_C.py: A_c from deconv/fit.npz with the R10 rate-step reading spliced in on
u in [0.005, 0.1]; B from pitch_kernel_B.npz (held at B(0.005) below u = 0.005).
Comparison models: (i) 3/4-chord rule, B = (b/2) A_c; (ii) Theodorsen (inviscid, harmonic part only).
Output: analysis/pitch/prediction_sin_k2.dat  (t, theta[rad], C_L two-kernel, C_L 3/4 rule)
        and the first-harmonic amplitude/phase of each model over the analysis window (last 4 full periods).
Run: cd moving_airfoil && python3 analysis/predict_sin_pitch.py
"""
import numpy as np, os, hashlib
from scipy.signal import fftconvolve
from scipy.special import hankel2
H_ = os.path.dirname(os.path.abspath(__file__))
f = np.load(os.path.join(H_, 'deconv', 'fit.npz')); kb = np.load(os.path.join(H_, 'pitch_kernel_B.npz'))
b = 0.5; du = 2e-4; U = np.arange(0, 39.9 + du / 2, du)
Ac = np.interp(U, f['nodes'], f['Ac']); m = float(f['m'])
rs = np.load(os.path.join(H_, 'pitch_B_P3.npz')); ur = rs['u']
Ar = np.median(np.lib.stride_tricks.sliding_window_view(np.pad(rs['A_rs'], 10, mode='edge'), 21), axis=1)
sel = (ur >= 0.005) & (ur <= 0.1); m_ = (U >= 0.005) & (U <= 0.1); Ac[m_] = np.interp(U[m_], ur[sel], Ar[sel])
B = np.interp(U, kb['u'], kb['B'])

k = 2.0; w = 2 * k; T = 2 * np.pi / w; t0 = 0.1; thA = np.radians(0.5); TEND = 10.0
t = np.arange(0, TEND + du / 2, du); s = t - t0
x = np.clip(s / T, 0, 1); on = (s > 0) & (s < T)
E = x**3 * (6 * x**2 - 15 * x + 10)
E1 = np.where(on, 30 * x**2 * (1 - x)**2 / T, 0)
E2 = np.where(on, 60 * x * (1 - x) * (1 - 2 * x) / T**2, 0)
sn, cs = np.sin(w * s), np.cos(w * s)
th = np.where(s > 0, thA * E * sn, 0)
th1 = np.where(s > 0, thA * (E1 * sn + E * w * cs), 0)
th2 = np.where(s > 0, thA * (E2 * sn + 2 * E1 * w * cs - E * w**2 * sn), 0)
conv = lambda K, g: fftconvolve(g, K)[:len(t)] * du
CL = m * th1 + conv(Ac, th1) + conv(B, th2)
CL34 = m * th1 + conv(Ac, th1) + conv(b / 2 * Ac, th2)

# first harmonic over the last 4 full periods: fit c0 + a sin(w s) + c cos(w s) (+ 2nd harmonic)
nP = int(np.floor((TEND - t0) / T)); win = (s >= (nP - 4) * T) & (s <= nP * T)
def harm(y):
    S = s[win]; M = np.column_stack([np.ones_like(S), np.sin(w * S), np.cos(w * S), np.sin(2 * w * S), np.cos(2 * w * S)])
    c = np.linalg.lstsq(M, y[win], rcond=None)[0]; z = c[1] + 1j * c[2]
    return abs(z), np.degrees(np.angle(z)), c[0]    # y = Im(z e^{iws}): amplitude, phase lead over theta, mean
# Theodorsen, a = 0: C_L = pi b (th') /U... in c=1,U=1: C_L = (pi/2) th' + 2 pi C(k) [th + (1/2) b th']  (no th'' term)
Ck = hankel2(1, k) / (hankel2(1, k) + 1j * hankel2(0, k))
zT = thA * ((np.pi / 2) * 1j * w + 2 * np.pi * Ck * (1 + 0.5 * b * 1j * w))
out = os.path.join(H_, 'pitch', 'prediction_sin_k2.dat')
np.savetxt(out, np.column_stack([t, th, CL, CL34])[::5], fmt='%.10e',
           header=f'V-k2 blind prediction 2026-12-09: mid-chord pitch, k=2, thetaA=0.5deg, t0=0.1, smootherstep ease over T={T:.6f}\n'
                  f't  theta[rad]  CL_two_kernel  CL_3/4_rule   (m = {m:.5f})')
h = hashlib.sha256(open(out, 'rb').read()).hexdigest()
print(f"m = {m:.4f}  A_c(inf) = {Ac[-1]:.4f}  B(inf) = {B[-1]:.4f};  periods to t={TEND}: {nP}; window s in [{(nP-4)*T:.4f}, {nP*T:.4f}]")
print(f"peak |C_L| two-kernel = {np.abs(CL).max():.5e}")
for n, y in (('two-kernel', CL), ('3/4 rule', CL34)):
    a, p, c0 = harm(y); print(f"{n:>11}: amplitude {a:.5e}  phase {p:+7.2f} deg  mean {c0:+.2e}")
print(f"{'Theodorsen':>11}: amplitude {abs(zT):.5e}  phase {np.degrees(np.angle(zT)):+7.2f} deg")
print(f"max |two-kernel - 3/4 rule| = {np.abs(CL - CL34).max():.3e}   wrote {out}\nsha256 {h}")
