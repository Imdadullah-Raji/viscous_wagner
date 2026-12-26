#!/usr/bin/env python3
"""wagner_split.py (2026-12-26): inviscid reference for the trailing-edge-origin impulse split of the plunge step response.
Wagner's problem (flat wake moving at U), half-chord units b = 1, s = 2u.  Kutta condition for a unit quasi-steady
circulation:   1 = int_0^s g(sig) sqrt((2 + s - sig)/(s - sig)) dsig,   shed circulation Gw(s) = int_0^s g.
Circulatory lift fraction (von Karman-Sears):  phi(s) = int_0^s g(sig) xi/sqrt(xi^2 - 1) dsig,  xi = 1 + s - sig.
Product integration (g piecewise constant on a geometric grid, kernels integrated exactly).
Split per unit plunge velocity (c = U = 1, Gamma_0 = pi):  2W_inv = 2 pi Gw(2u)  (wake moves at U: d/dt int (x-1) gamma_w = U Gw),
2B_inv = 2 pi [phi(2u) - Gw(2u)].  Self-check: phi against wagner_exact.phi."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from wagner_exact import phi as phi_exact
K = lambda tau: np.sqrt(tau * (tau + 2)) + 2 * np.log(np.sqrt(tau) + np.sqrt(tau + 2))     # int sqrt((tau+2)/tau)
J = lambda tau: np.sqrt(tau * (tau + 2))                                                    # int (1+tau)/sqrt(tau(tau+2))

def solve(smax=1.2, n=2500):
    sg = np.r_[0.0, np.geomspace(1e-9, smax, n)]; g = np.zeros(n); Gw = np.zeros(n + 1); ph = np.zeros(n + 1)
    for m in range(1, n + 1):
        sm = sg[m]; a, b = sg[:m], sg[1:m + 1]
        wK = K(sm - a) - K(np.maximum(sm - b, 0)); wJ = J(sm - a) - J(np.maximum(sm - b, 0))
        g[m - 1] = (1 - g[:m - 1] @ wK[:m - 1]) / wK[m - 1]
        Gw[m] = Gw[m - 1] + g[m - 1] * (b[-1] - a[-1]); ph[m] = g[:m] @ wJ
    return sg, Gw, ph

if __name__ == '__main__' or True:
    _S, _GW, _PH = solve()
def split(u):
    s = 2 * np.asarray(u, float)
    Gw = np.interp(s, _S, _GW); ph = np.asarray(phi_exact(s))
    return 2 * np.pi * ph, 2 * np.pi * (ph - Gw), 2 * np.pi * Gw          # K_inv, 2B_inv, 2W_inv

if __name__ == '__main__':
    for s in (1e-4, 1e-2, 0.1, 0.25, 0.5, 1.0):
        print(f's={s:<6g} phi (product int) {np.interp(s, _S, _PH):.5f}  exact {float(phi_exact(s)):.5f}   Gw/Gamma0 {np.interp(s, _S, _GW):.5f}')
    for u in (0.01, 0.03, 0.08, 0.124, 0.2, 0.3, 0.45):
        k, b, w = split(u); print(f'u={u}: K_inv {k:.3f} = 2B {b:.3f} + 2W {w:.3f}')
