#!/usr/bin/env python3
"""pitch_impulse_inv.py (2026-12-31): inviscid reference for the regional split of T (bound-region impulse rate) of the
pitch-rate kernel.  Wagner wake (wagner_split.solve, semichord units, plate on -1 <= x <= 1, wake element at xi = 1 + s - sigma).
Bound sheet induced (with Kutta) by a wake element of strength g dsigma at xi:  gamma(x) ~ g sqrt((xi+1)/(xi-1)) sqrt((1-x)/(1+x))/(xi-x)
(total = g(sqrt((xi+1)/(xi-1)) - 1), Kelvin-consistent with the Kutta integral of wagner_split).  The quasi-steady rotation
sheet 2 thetadot sqrt(x(1-x)) is constant after onset and does not enter T.  Bound impulse about the TE in region R:
I_R(s) = int_0^s g(sig) h(eta) F_R(1+eta) dsig, eta = s - sig, h = sqrt((eta+2)/eta), F_R(xi) = int_R (x_c - 1)(1+cos p)/(xi+cos p) dp
(x = -cos p).  eta = q^2 removes the singularity: h deta = 2 sqrt(q^2+2) dq.  T_R = c dI_R/du; c fixed so that the full-chord
sum equals 0.25 x 2B_inv (wagner_split) - the check is that c is constant in u."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wagner_split import solve, split as wsplit
S, GW, _ = solve(smax=1.2, n=2500); g = np.diff(GW) / np.diff(S)
REG = {'LE x<0.1': (0, 0.1), 'plate 0.1-0.9': (0.1, 0.9), 'TE 0.9-1': (0.9, 1.0)}
p = np.linspace(0, np.pi, 20001); xc = (1 - np.cos(p)) / 2
eta_t = np.geomspace(1e-12, 3, 400)
F = {q: np.array([np.trapezoid(((xc - 1) * (1 + np.cos(p)) / (1 + e + np.cos(p)))[(xc >= a) & (xc <= b)], p[(xc >= a) & (xc <= b)]) for e in eta_t])
     for q, (a, b) in REG.items()}
GL, GW8 = np.polynomial.legendre.leggauss(8)
def I(s):
    out = {q: 0.0 for q in REG}
    for k in range(len(g)):
        a, b = S[k], min(S[k + 1], s)
        if a >= s: break
        qa, qb = np.sqrt(s - b), np.sqrt(s - a); qq = 0.5 * (qb - qa) * GL + 0.5 * (qb + qa); ww = 0.5 * (qb - qa) * GW8
        hh = 2 * np.sqrt(qq ** 2 + 2) * ww
        for q in REG: out[q] += g[k] * (hh @ np.interp(qq ** 2, eta_t, F[q]))
    return out
if __name__ == '__main__':
    us = np.linspace(0.005, 0.55, 110); Iu = [I(2 * u) for u in us]
    dI = {q: np.gradient(np.array([d[q] for d in Iu]), us) for q in REG}; tot = sum(dI.values())
    Tinv = 0.25 * wsplit(us)[1]; r = Tinv / tot; c = np.median(r[5:-5])
    print(f'normalisation c = {c:.5f}; c(u)/c - 1 over 0.03 <= u <= 0.5: {np.ptp(r[(us>0.03)&(us<0.5)])/abs(c):.2e}')
    for uv in (0.02, 0.03, 0.05, 0.1, 0.15, 0.2, 0.3, 0.45):
        k = np.argmin(abs(us - uv)); print(f'u {us[k]:.3f}: T_inv {Tinv[k]:+.3f} | ' + '  '.join(f'{q} {c*dI[q][k]:+.3f}' for q in REG))
    np.savez('pitch_impulse_inv.npz', u=us, T_inv=Tinv, **{f'Tinv_{q}': c * dI[q] for q in REG})
