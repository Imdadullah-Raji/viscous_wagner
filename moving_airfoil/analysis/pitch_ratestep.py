#!/usr/bin/env python3
"""P3 (2026-12-09): the camber kernel B(u) from the mid-chord pitch rate step, PITCH_DESIGN.md §1, §5, §6.

P3  pitch/pitch_mid_rs_da0.5_tau0.01   theta(t) = (dA/Tr)[F(t-t0) - F(t-t0-Tr)], dA 0.5 deg, tau 0.01, Tr 0.5, t0 0.1
R10 ratestep/rs_da0.5_tau0.01          plunge twin, v(t) = tan(dA)/Tr [same F]   (same E800 mesh, t0, dt 5e-5)
Mid-chord pivot (a = 0): w0 = v + theta is identical in both, so DeltaC_L = C_L,pitch - C_L,twin = B * thetaddot.
thetaddot is a pulse of area thetadot0 at t0 + tau/2, so B(u) = DeltaC_L / thetadot0 at u = t - t0 - tau/2 (u >> tau),
until the rate steps back down at u = Tr.  A_c(u) = (dL_twin/dt)/vdot0 from the same twin (added mass drops out of
the slope at constant vdot0), and the deconvolved kernel (deconv/fit.npz) as a cross-check.
a0(u) = B / (b A_c), b = 1/2, m_q = 0 (§1).  Inviscid: B = (b/2) A_c, a0 = 1/2.  §6 rule: a0 constant within ±5 %.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/pitch_ratestep.py
"""
import math, os, numpy as np
from plunge_data import raw, ROOT
import wagner_exact as we
T0, TAU, TR, DA, b = 0.1, 0.01, 0.5, 0.5, 0.5
def F(u):
    X = np.clip(u / TAU, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= TAU, u - 0.5 * TAU, TAU * X**4 * (X * X - 3 * X + 2.5)))
thd0 = math.radians(DA) / TR; vd0 = math.tan(math.radians(DA)) / TR
tp, _, clp = raw('pitch/pitch_mid_rs_da0.5_tau0.01/postProcessing')            # fixed freestream: already wind-axis lift
tt, cdt, clt = raw('ratestep/rs_da0.5_tau0.01/postProcessing')
th = np.arctan(vd0 * (F(tt - T0) - F(tt - T0 - TR)))
Lt = (clt * np.cos(th) - cdt * np.sin(th)) * np.cos(th)**2                      # twin, wind axes (as early_kernel.py)
tend = min(tp[-1], tt[-1]); print(f"P3 to t = {tp[-1]:.5g}, R10 to t = {tt[-1]:.5g}; theta_dot0 = {thd0:.6e}, vdot0 = {vd0:.6e}")
g = np.arange(0, tend, 5e-5)
Lp, Lw = np.interp(g, tp, clp), np.interp(g, tt, Lt); dL = Lp - Lw
u = g - T0 - TAU / 2
B = dL / thd0
Ac_rs = np.gradient(Lw, g) / vd0
fz = np.load(os.path.join(ROOT, 'analysis', 'deconv', 'fit.npz')); Ac_dc = lambda x: np.interp(x, fz['nodes'], fz['Ac'])
print(f"pre-motion check: max |DeltaC_L| for t < t0 = {np.abs(dL[g < T0]).max():.2e}")
print(f"{'u':>6} {'C_L pitch':>11} {'C_L twin':>11} {'DeltaC_L':>11} {'B(u)':>9} {'A_c (R10)':>10} {'A_c (dec)':>10}"
      f" {'a0 (R10)':>9} {'a0 (dec)':>9} {'B_inv':>8}")
for U in (0.005, 0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.49):
    i = np.argmin(abs(u - U)); ar, ad = Ac_rs[i], Ac_dc(U)
    binv = (b / 2) * 2 * math.pi * float(we.phi(2 * U))
    print(f"{U:6.3f} {Lp[i]:11.5e} {Lw[i]:11.5e} {dL[i]:+11.4e} {B[i]:+9.4f} {ar:10.4f} {ad:10.4f} {B[i]/(b*ar):+9.4f} {B[i]/(b*ad):+9.4f} {binv:8.4f}")
# after the step-down (u > Tr): DeltaC_L = thd0 [B(u) - B(u - Tr)]
print("\nafter the rate steps down (theta held at 0.5 deg): DeltaC_L should decay to the held-angle identity, 0")
for U in (0.5, 0.55, 0.6, 0.7, 0.8, 0.9, 0.99):
    i = np.argmin(abs(u - U))
    if g[i] < tend: print(f"  u {U:5.2f}  t {g[i]:.4f}  DeltaC_L {dL[i]:+.4e}  ({dL[i]/Lw[i]*100:+.3f} % of twin C_L)")
np.savez(os.path.join(ROOT, 'analysis', 'pitch_B_P3.npz'), u=u, B=B, dL=dL, Ac_rs=Ac_rs)
