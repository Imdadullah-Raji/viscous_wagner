#!/usr/bin/env python3
"""Linearised Taha & Rezaei (2019, JFM 868) viscous theory, cast as two kernels, against the measured K_v, K_theta (2026-12-10).

T&R relax the Kutta condition: a trailing-edge singularity B_v = kappa * S(t) with (their eqs 3.13, 4.4, 4.9, 2.4b)
    S = -(a0/2 + 2 a1 + 4 a2)/U^2,   kappa = 2 eps^3 lambda^(-5/4) B_e(0),  eps = R^(-1/8), lambda = 0.332, B_e(0) ~ 0.53 (fig 3b),
and viscous lift -2 pi C(k) B_v (eq 4.6).  With their a_n written in our mid-chord variables (w0 = v + theta - a b thetadot,
q = thetadot; the pivot a cancels identically -- same kinematic structure as ours):
    S = C*alpha34 + 2b w0' + (3b/2) q + b^2 q',     alpha34 = w0 + (b/2) q,
so in Laplace form (C = Theodorsen function, C/s <-> Wagner step response phi(2u)):
    K_v^     = C(1 - kappa C)/s - 2 b kappa C
    K_theta^ = (b/2) K_v^ - (3b/2) kappa C/s        =>   K_theta - (b/2) K_v = -(3b/2) kappa phi(2u)
i.e. linearised T&R ALREADY breaks the 3/4 rule, with a negative Wagner-shaped pitch-rate term.  It also lowers the added mass
by 2 pi b kappa (the 1/2 delta of C in -2 b kappa C).  Theory is asymptotic in eps = R^(-1/8) (0.46 at R = 500) and k << R^(1/4).
Two kappa values: T&R's own at R = 500, and kappa_s fitted to OUR static lift slope (1 - kappa = A_c(inf)/2pi).
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/taha_rezaei_compare.py
"""
import math, os, numpy as np
import wagner_exact as we
H_ = os.path.dirname(os.path.abspath(__file__))
kb = np.load(os.path.join(H_, 'pitch_kernel_B.npz'))     # u, B = 2 pi K_theta, A = A_c = 2 pi K_v
b, R, lam, Be0 = 0.5, 500.0, 0.332, 0.53
kTR = 2 * R**(-3 / 8) * lam**(-5 / 4) * Be0
Ainf = 4.935                                               # static slope a1 (paper), = A_c(inf)
kS = 1 - Ainf / (2 * math.pi)
print(f"kappa: T&R at R=500 {kTR:.3f} (steady slope 2pi(1-kappa) = {2*math.pi*(1-kTR):.3f});  fitted to measured slope {kS:.3f}"
      f"   [T&R at R=1e4: {2*1e4**(-3/8)*lam**(-5/4)*Be0:.3f}]")
du = 1e-3; u = np.arange(0, 40 + du / 2, du)
phi = np.array([float(we.phi(2 * x)) for x in u])          # Wagner step response, phi(0) = 1/2
w = np.gradient(phi, du); w[0] = w[1]                       # regular part of the impulse response of C (C <-> delta/2 + w)
wphi = np.convolve(w, phi)[:len(u)] * du
def TR(k):
    Kv = phi - k * (0.5 * phi + wphi) - 2 * b * k * w     # regular part; delta part -b*k*delta (added-mass loss 2 pi b k)
    Kt = b / 2 * Kv - 1.5 * b * k * phi
    return Kv, Kt
Km_v, Km_t = np.interp(u, kb['u'], kb['A']) / (2 * math.pi), np.interp(u, kb['u'], kb['B']) / (2 * math.pi)
print(f"\nadded mass: measured m = 1.567-1.585 (potential pi/2 = {math.pi/2:.4f});  T&R m = pi/2 - 2 pi b kappa = "
      f"{math.pi/2 - 2*math.pi*b*kTR:.3f} (kappa_TR), {math.pi/2 - 2*math.pi*b*kS:.3f} (kappa_s)")
print(f"\nD(u) = K_theta - (b/2) K_v   [inviscid 0];  a0 = K_theta/(b K_v)  [inviscid 0.5]")
print(f"{'u':>6} {'D meas':>9} {'D TR':>9} {'D TR(ks)':>9} | {'a0 meas':>8} {'a0 TR':>8} {'a0 TR(ks)':>9} | {'Kv meas':>8} {'Kv TR(ks)':>9} {'Kt meas':>8} {'Kt TR(ks)':>9}")
KvT, KtT = TR(kTR); KvS, KtS = TR(kS)
for U in (0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.5, 1, 2, 5, 10, 20, 39.9):
    i = int(round(U / du)); Dm = Km_t[i] - b / 2 * Km_v[i]
    print(f"{U:6.3f} {Dm:+9.4f} {KtT[i]-b/2*KvT[i]:+9.4f} {KtS[i]-b/2*KvS[i]:+9.4f} | {Km_t[i]/(b*Km_v[i]):+8.3f} "
          f"{KtT[i]/(b*KvT[i]):+8.3f} {KtS[i]/(b*KvS[i]):+9.3f} | {Km_v[i]:8.4f} {KvS[i]:9.4f} {Km_t[i]:+8.4f} {KtS[i]:+9.4f}")
m = (u >= 0.5) & (u <= 39.9); Dm = (Km_t - b / 2 * Km_v)[m]; sh = phi[m]
kfit = -(Dm @ sh) / (1.5 * b * (sh @ sh))
print(f"\nbest kappa for D = -(3b/2) kappa phi on u in [0.5, 40]: {kfit:.3f}; rel. rms misfit "
      f"{np.linalg.norm(Dm + 1.5*b*kfit*sh)/np.linalg.norm(Dm)*100:.1f} %  (cf. kappa_s {kS:.3f}, kappa_TR {kTR:.3f})")
np.savez(os.path.join(H_, 'taha_rezaei_compare.npz'), u=u, phi=phi, KvT=KvT, KtT=KtT, KvS=KvS, KtS=KtS, kTR=kTR, kS=kS)
