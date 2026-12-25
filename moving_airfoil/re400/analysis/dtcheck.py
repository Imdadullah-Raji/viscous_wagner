#!/usr/bin/env python3
"""Hold-phase time-step check (2026-12-26; same quantities as the Re 200 check in RE200_DESIGN.md 2026-12-24 20:50).
base: PR0.5-x50 - HR0.5 (hold dt 1.25e-3);  half: PR0.5-x50-dt2 - HR0.5-dt2 (same t = 2 states, hold dt 6.25e-4 on t 2 -> 4).
Pitch C_L inertial = wind axes (first sample of each restart dir dropped); twin rotated to wind axes.
Reports DeltaC_L = pitch - twin for base and half and their relative difference; pass ~1 % (Re 100 0.1-0.7 %, Re 200 <= 1.0 %).
Run: cd re<RE>/analysis && python3 dtcheck.py
"""
import glob, math, os, re, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, '..'); RE = re.sub(r'\D', '', os.path.basename(os.path.abspath(R)))
DA = math.radians(0.5); V = math.tan(DA); T0, TP = 0.1, 0.5
def load(d, col):
    parts = []
    for f in sorted(glob.glob(f'{R}/{d}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2])):
        a = np.loadtxt(f, comments='#')[:, :4]; st = float(f.split('/')[-2]); parts.append((st, a if st == 0 else a[1:]))
    out = [p[p[:, 0] <= (parts[i + 1][0] + 1e-9 if i + 1 < len(parts) else 1e99)] for i, (_, p) in enumerate(parts)]
    a = np.vstack(out); assert (np.diff(a[:, 0]) > 0).all(); return a
def S(x):
    x = np.clip(x, 0, 1); return x**3 * (6 * x**2 - 15 * x + 10)
def wind(a):
    th = np.arctan(V * S((a[:, 0] - T0) / TP)); return (a[:, 3] * np.cos(th) - a[:, 2] * np.sin(th)) * np.cos(th)**2
pb = load('results_cfdtest/PR0.5-x50', 3); ph = load('results_cfdtest/PR0.5-x50-dt2', 3)
tb = load('results_B/HR0.5', 3); th_ = load('results_B/HR0.5-dt2', 3)
print(f"Re {RE}: pitch base to {pb[-1,0]:g}, half {ph[0,0]:g}..{ph[-1,0]:g};  twin base to {tb[-1,0]:g}, half {th_[0,0]:g}..{th_[-1,0]:g}")
T = np.array([2.05, 2.1, 2.25, 2.5, 3.0, 3.5, 4.0])
Pb, Ph = np.interp(T, pb[:, 0], pb[:, 3]), np.interp(T, ph[:, 0], ph[:, 3])
Wb, Wh = np.interp(T, tb[:, 0], wind(tb)), np.interp(T, th_[:, 0], wind(th_))
print(f"{'t':>5} {'dCL base':>11} {'dCL half':>11} {'rel %':>7} {'pitch moves':>12} {'twin moves':>11}")
for i, t in enumerate(T):
    db, dh = Pb[i] - Wb[i], Ph[i] - Wh[i]
    print(f"{t:5.2f} {db:+11.4e} {dh:+11.4e} {100*(dh/db-1):+7.2f} {Ph[i]-Pb[i]:+12.2e} {Wh[i]-Wb[i]:+11.2e}")
for nm, d in (('PR0.5-x50-dt2', 'results_cfdtest/PR0.5-x50-dt2'), ('HR0.5-dt2', 'results_B/HR0.5-dt2')):
    L = glob.glob(f'{R}/{d}/log.run_4')
    if L: print(f"{nm}: max Co {max(float(l.split()[-1]) for l in open(L[0], errors='ignore') if l.startswith('Courant')):.3f}")
