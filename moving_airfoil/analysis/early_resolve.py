#!/usr/bin/env python3
"""EARLY_RESOLVE_DESIGN.md §5 readings (2026-12-08): A^_c(u) = (dC_L/dt)/vdot0 at t = t0 + tau/2 + u, wind axes.
Runs: F1 (cfd-test, to u = 0.02), F1/F2 benches (local, to u = 3e-4), and the E800 / W2 / E1120 rate steps for the overlap.
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/early_resolve.py
"""
import numpy as np, math, os
from plunge_data import raw, ROOT
DA = 0.5; V = math.tan(math.radians(DA)); VD0 = V / 0.5
def F(u, tau):
    X = np.clip(u / tau, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= tau, u - 0.5 * tau, tau * X**4 * (X * X - 3 * X + 2.5)))
RUNS = {  # name: (case, t0, tau, dt)
    'F1':       ('ratestep/rs_da0.5_tau2e-4_F1_cfdtest', 1e-4, 2e-4, 1e-6),
    'F2':       ('ratestep/rs_da0.5_tau2e-4_F2_cfdtest', 1e-4, 2e-4, 1e-6),
    'F1bench':  ('ratestep/rs_da0.5_tau2e-4_F1_bench', 1e-4, 2e-4, 1e-6),
    'F2bench':  ('ratestep/rs_da0.5_tau2e-4_F2_bench', 1e-4, 2e-4, 1e-6),
    'E800 R5':  ('ratestep_cfdtest/rs_da0.5_tau0.005', 0.1, 0.005, 2.5e-5),
    'E800 R10': ('ratestep/rs_da0.5_tau0.01', 0.1, 0.01, 5e-5),
    'W2 R10':   ('ratestep/rs_da0.5_tau0.01_W2', 0.1, 0.01, 5e-5),
    'E1120 R10':('ratestep/rs_da0.5_tau0.01_E1120', 0.1, 0.01, 5e-5)}
def reading(name):
    case, t0, tau, dt = RUNS[name]
    t, cd, cl = raw(case + '/postProcessing')
    th = np.arctan(V / 0.5 * (F(t - t0, tau) - F(t - t0 - 0.5, tau)))
    L = (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
    h = max(dt, tau / 20)
    def A(u):
        g = t0 + tau / 2 + np.asarray(u, float)
        ok = (g + h <= t[-1]) & (np.asarray(u) >= tau)            # readings only once the rise is over (u >= tau)
        r = (np.interp(g + h, t, L) - np.interp(g - h, t, L)) / (2 * h) / VD0
        return np.where(ok, r, np.nan)
    return A, t[-1] - t0 - tau / 2
R = {}
for k in RUNS:
    if os.path.isdir(os.path.join(ROOT, RUNS[k][0], 'postProcessing')): R[k] = reading(k)
U = [2e-4, 3e-4, 5e-4, 7e-4, 1e-3, 2e-3, 3e-3, 5e-3, 7.5e-3, 0.01, 0.015, 0.0195]
print("A^_c(u) readings, (dC_L/dt)/vdot0;  runs and last u:", {k: f"{v[1]:.4g}" for k, v in R.items()})
print(f"{'u':>8} " + " ".join(f"{k:>10}" for k in R))
for u in U: print(f"{u:8.1e} " + " ".join(f"{float(R[k][0](u)):10.4f}" for k in R))
for run in ('F1', 'F2'):
    if run not in R: continue
    A1 = R[run][0]; uu = np.geomspace(2.5e-4, 0.019, 40); a = A1(uu)
    p = -np.gradient(np.log(a), np.log(uu))
    print(f"\nlocal exponent p(u) = -dlnA/dlnu on {run} (smoothed over a factor 1.25 in u):")
    for u in (2.5e-4, 3e-4, 5e-4, 7e-4, 1e-3, 2e-3, 3e-3, 5e-3, 1e-2):
        print(f"  u {u:7.1e}  p {np.interp(math.log(u), np.log(uu), p):6.3f}  A {float(A1(u)):8.4f}")
    print(f"candidate forms (fitted on E800 R5, 0.0075-0.02), {run}/form - 1:")
    for nm, f in (('0.390/sqrt(u) - 0.210', lambda u: 0.390 / np.sqrt(u) - 0.210),
                  ('0.079 u^-0.76 + 1.01', lambda u: 0.079 * u**-0.76 + 1.01),
                  ('1.318 + 17.41/(1+u/0.0016)', lambda u: 1.318 + 17.41 / (1 + u / 0.0016))):
        print(f"  {nm:28} " + " ".join(f"{u:.0e}:{float(A1(u))/f(u)-1:+7.1%}" for u in (3e-4, 5e-4, 1e-3, 3e-3, 1e-2, 0.0195)))
if 'F1' in R and 'F2' in R:
    print("\nF2/F1 - 1:", " ".join(f"{u:.0e}:{float(R['F2'][0](u))/float(R['F1'][0](u))-1:+.2%}" for u in U))
