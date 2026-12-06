#!/usr/bin/env python3
"""Exact Wagner function (2026-12-06), replacing the Jones / Garrick approximations wherever Wagner is a REFERENCE.
    phi(s) = (2/pi) * int_0^inf  F(k)/k  sin(k s) dk,     F = Re C(k),  C = Theodorsen's function (Hankel functions),
s = 2 U t / c (semichords travelled).  Checks: phi(0+) = 1/2, phi(inf) = 1, and 1 - phi -> 1/s  (u D -> 1/2, u = s/2).
The integral is tabulated once on a log grid (cache wagner_exact_table.npz next to this file) and interpolated in log s.
    phi(s)      -> Wagner function;     wagner_c(u) -> 2 pi phi(2u), the thin-airfoil circulatory indicial function."""
import os, math, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CACHE = os.path.join(HERE, 'wagner_exact_table.npz')

def _phi_quad(s):
    from scipy.special import hankel2
    from scipy.integrate import quad
    def F(k):
        h1, h0 = hankel2(1, k), hankel2(0, k); return (h1 / (h1 + 1j * h0)).real
    a = quad(lambda k: F(k) / k * math.sin(k * s), 1e-14, 1, limit=4000)[0]
    b = quad(lambda k: (F(k) - 0.5) / k, 1, np.inf, weight='sin', wvar=s, limit=4000)[0]   # F -> 1/2 as k -> inf
    c = 0.5 * quad(lambda k: 1 / k, 1, np.inf, weight='sin', wvar=s)[0]
    return 2 / math.pi * (a + b + c)

def _table():
    if os.path.exists(CACHE):
        z = np.load(CACHE); return z['s'], z['phi']
    import warnings; warnings.filterwarnings('ignore')
    s = np.geomspace(1e-5, 1e4, 1201); p = np.array([_phi_quad(x) for x in s])
    np.savez(CACHE, s=s, phi=p); return s, p
_S, _P = _table()

def phi(s):
    s = np.asarray(s, float)
    out = np.interp(np.log(np.clip(s, _S[0], _S[-1])), np.log(_S), _P)
    out = np.where(s <= _S[0], 0.5 + s / 8, out)                     # phi = 1/2 + s/8 + ... (matches Garrick at 0)
    return np.where(s >= _S[-1], 1 - 1 / s, out)                      # asymptote 1 - 1/s

def wagner_c(u):
    return 2 * math.pi * phi(2 * np.asarray(u, float))

if __name__ == '__main__':
    jones = lambda s: 1 - 0.165 * np.exp(-0.0455 * s) - 0.335 * np.exp(-0.3 * s)
    print("   u      exact     Jones    Garrick   u*D_exact")
    for u in (0.0075, 0.1, 1, 5, 10, 40, 100, 1000):
        s = 2 * u; print(f"{u:7g}  {float(phi(s)):.6f}  {jones(s):.6f}  {(s+2)/(s+4):.6f}  {u*(1-float(phi(s))):.4f}")
    print("spot check vs direct quadrature at u = 3, 30:", float(phi(6)), _phi_quad(6), float(phi(60)), _phi_quad(60))
