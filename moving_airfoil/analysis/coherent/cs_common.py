"""cs_common.py (2026-12-26): constants and definitions for the HS0.01 coherent-structure plots (see README.md)."""
import math, os, numpy as np
MA = '/home/raji/Research/Thesis/moving_airfoil'
HERE = os.path.dirname(os.path.abspath(__file__))
T0, TR, TAU = 0.1, 0.5, 0.01
V = math.tan(math.radians(0.5)); WD0 = V / TR                  # plunge velocity amplitude, rate-step input wdot0
UMIN = {200: 0.1241, 300: 0.0967, 400: 0.0811}                               # findings_numbers.txt (age u = t - t0 - tau/2)
CASE = {r: f'{MA}/re{r}/HS0.01' for r in UMIN}
SVALS = (0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 3.9)   # Re 200 data end at s = 3.99 (t = 0.6, input switch-off)
VIEW = (-0.25, 1.75, -0.5, 0.5)

def F(u):
    u = np.asarray(u, float); X = np.clip(u / TAU, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= TAU, u - 0.5 * TAU, TAU * X**4 * (X * X - 3 * X + 2.5)))
def w_of_t(t):                                                   # plate-frame freestream y-velocity
    return V / TR * (F(np.asarray(t) - T0) - F(np.asarray(t) - T0 - TR))
def age(t): return np.asarray(t) - T0 - TAU / 2
def t_of_s(s, r): return T0 + TAU / 2 + s * UMIN[r]
def s_tau(r): return (TAU / 2) / UMIN[r]
def vscale(r): return WD0 * UMIN[r]                              # plunge velocity at s = 1 (velocity/vorticity scale)
