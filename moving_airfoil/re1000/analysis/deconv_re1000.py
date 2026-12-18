#!/usr/bin/env python3
"""Re 1000 plunge kernel A from TWO ramps (HR0.05, HR1), 2026-12-14.  First look, not the final campaign fit.

Method identical to the Re 500 deconvolve.py (viscous-wagner/moving_airfoil/analysis):
    L_k(t) = m xdot_k(t) + int_0^t A_c(u) xdot_k(t - u) du,   A = m delta + A_c,   x_k = tan(dA) s_k
A_c piecewise linear on the SAME nodes (uniform 0.0025 to u = 0.2, geometric x1.03 to 39.9), same rows and sqrt
row weights, same penalty lam * int (A_c'')^2 d ln(u + 0.01).
lambda is NOT tuned on Re 1000 data: it is the Re 500 choice, 1e-9 (pre-registered); sensitivity over lam x 1e-2..1e5.
Blind test: the fit predicts HR0.1 and HR0.5, which are still running and were not used, over the part already computed.
Reference: EXACT Wagner (wagner_exact.py), not Jones.
"""
import numpy as np, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(1, os.path.join(HERE, '../../analysis'))
from crossconv_re1000 import lift, SRC, T0, DA, STEADY
from wagner_exact import wagner_c

V = math.tan(math.radians(DA)); LAM = 1e-9
OUT = os.path.join(HERE, 'deconv_2run'); os.makedirs(OUT, exist_ok=True)
NODES = np.r_[np.arange(0, 0.2, 0.0025), 0.2 * 1.03 ** np.arange(0, 400)]
NODES = np.r_[NODES[NODES < 39.9], 39.9]
TROW = np.round(np.r_[np.arange(0, 2.5, 5e-4), np.arange(2.5, 10, 5e-3), np.arange(10, 40 + 1e-9, 0.05)], 9)     # round: arange drift put the last row 4e-13 past t = 40
WROW = np.sqrt(np.gradient(TROW)); Q = 2000

def xdot(t, Tp):
    x = np.clip((t - T0) / Tp, 0, 1); return V * 30 * x**2 * (1 - x)**2 / Tp

def design(Tp):
    tau = T0 + Tp * (np.arange(Q) + 0.5) / Q; w = xdot(tau, Tp) * Tp / Q
    u = TROW[:, None] - tau[None, :]; ok = u >= 0; u = np.minimum(u, NODES[-1])
    j = np.clip(np.searchsorted(NODES, u, 'right') - 1, 0, len(NODES) - 2)
    f = (u - NODES[j]) / (NODES[j + 1] - NODES[j])
    ww = np.where(ok, w[None, :], 0.0); row = np.broadcast_to(np.arange(len(TROW))[:, None], u.shape)
    n = len(NODES); M = np.zeros(len(TROW) * n)
    np.add.at(M, (row * n + j).ravel(), (ww * (1 - f)).ravel())
    np.add.at(M, (row * n + j + 1).ravel(), (ww * f).ravel())
    return np.column_stack([xdot(TROW, Tp), M.reshape(len(TROW), n)])

def penalty():
    x = np.log(NODES + 0.01); n = len(NODES); D = np.zeros((n - 2, n + 1))
    for i in range(n - 2):
        h0, h1 = x[i + 1] - x[i], x[i + 2] - x[i + 1]
        D[i, 1 + i:4 + i] = np.array([2 / (h0 * (h0 + h1)), -2 / (h0 * h1), 2 / (h1 * (h0 + h1))]) * math.sqrt((h0 + h1) / 2)
    return D

TRAIN, BLIND = [0.05, 1.0], [T for T in sorted(SRC) if T not in (0.05, 1.0)]
G, Y, MASK = {}, {}, {}
for T in sorted(SRC):
    G[T] = design(T); y, tend = lift(SRC[T], T, TROW)
    MASK[T] = TROW <= tend + 1e-9; Y[T] = np.nan_to_num(y)
D = penalty()

def fit(runs, lam):
    W = {T: WROW * MASK[T] for T in runs}          # rows past a run's last sample carry no data: weight 0
    A = np.vstack([W[T][:, None] * G[T] for T in runs] + [math.sqrt(lam) * D])
    b = np.concatenate([W[T] * Y[T] for T in runs] + [np.zeros(len(D))])
    return np.linalg.lstsq(A, b, rcond=None)[0]

def score(T, c):
    m = MASK[T]; d = (G[T] @ c - Y[T])[m]; y = Y[T][m]; t = TROW[m]; r = WROW[m]
    rel = math.sqrt(((r * d) @ (r * d)) / ((r * y) @ (r * y))); pk = np.abs(y).max()
    win = [np.abs(d[(t >= lo) & (t < hi)]).max() / pk for lo, hi in ((0, 2.5), (2.5, 10), (10, 40.01)) if ((t >= lo) & (t < hi)).any()]
    return rel, win, t[-1]

rep = []
def say(s=""): print(s); rep.append(s)
c = fit(TRAIN, LAM); m, Ac = c[0], c[1:]
say(f"Re 1000 plunge kernel from {['HR%g' % T for T in TRAIN]}, lambda {LAM:.0e} (Re 500 choice, not tuned here)")
say("\nfit quality            rel rms    max|dL|/peak  [0,2.5) [2.5,10) [10,40]   (data to t)")
for T in sorted(SRC):
    rel, win, te = score(T, c)
    say(f"  HR{T:<5g} {'TRAIN' if T in TRAIN else 'BLIND':6}    {rel:.2e}           " + "  ".join(f"{x:.1e}" for x in win) + f"     {te:.2f}")
I = lambda c, u0: c[0] + np.trapz(np.interp(np.linspace(0, u0, 4001), NODES, c[1:]), np.linspace(0, u0, 4001))
Iw = lambda u0: math.pi / 2 + np.trapz(wagner_c(np.linspace(1e-9, u0, 4001)), np.linspace(1e-9, u0, 4001))
U = (0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10, 20, 39.9)
say(f"\nA_c(39.9) = {Ac[-1]:.4f}/rad;  steady slope a1 = {STEADY / V:.4f} (static sweep 5.193 from odd fit)")
say("\nsensitivity to lambda (rows) and reference:")
say("   lambda     m     A_c(0+)  I(.02)  I(.05)  I(.1)  | " + " ".join(f"A({u:g})".rjust(7) for u in U))
fam = {}
for k in (1e-2, 1e-1, 1, 10, 1e2, 1e3, 1e4, 1e5):
    ck = c if k == 1 else fit(TRAIN, LAM * k); fam[k] = ck
    say(f"  {LAM*k:8.1e}  {ck[0]:.4f} {ck[1]:7.2f}   {I(ck,.02):.4f}  {I(ck,.05):.4f}  {I(ck,.1):.4f} | "
        + " ".join(f"{np.interp(u, NODES, ck[1:]):7.4f}" for u in U) + ("   <- used" if k == 1 else ""))
say(f"  Wagner(ex) {math.pi/2:.4f} {math.pi:7.2f}   {Iw(.02):.4f}  {Iw(.05):.4f}  {Iw(.1):.4f} | " + " ".join(f"{wagner_c(u):7.4f}" for u in U))
r5 = np.loadtxt(os.path.join(HERE, '../../analysis/deconv/A.dat'))
say("  Re500 A_c                                        | " + " ".join(f"{np.interp(u, r5[:,0], r5[:,1]):7.4f}" for u in U))
say("  Re1000 A/A(39.9)                                 | " + " ".join(f"{np.interp(u, NODES, Ac)/Ac[-1]:7.4f}" for u in U))
say("  Re500  A/A(39.9)                                 | " + " ".join(f"{np.interp(u, r5[:,0], r5[:,1])/r5[-1,1]:7.4f}" for u in U))
say("  Wagner/2pi                                       | " + " ".join(f"{wagner_c(u)/(2*math.pi):7.4f}" for u in U))
np.savetxt(os.path.join(OUT, 'A.dat'), np.column_stack([NODES, Ac]), fmt='%.6e',
           header=f"Re 1000 plate, A = m delta + A_c from HR0.05 + HR1 only (first look)\nm = {m:.6f}  lambda = {LAM:.0e}\nu  A_c(u) [per rad]")
np.savez(os.path.join(OUT, 'fit.npz'), nodes=NODES, Ac=Ac, m=m, trow=TROW, lo=fam[1e-2][1:], hi=fam[1e5][1:],
         **{f"y_{T}": Y[T] for T in SRC}, **{f"fit_{T}": G[T] @ c for T in SRC}, **{f"mask_{T}": MASK[T] for T in SRC})
open(os.path.join(OUT, 'report.txt'), 'w').write("\n".join(rep) + "\n")
