#!/usr/bin/env python3
"""Re 200 plunge kernel A from all FIVE ramps (HR0.05, HR0.1, HR0.2, HR0.5, HR1), 2026-12-24 (Re 200 copy of re100/analysis, 2026-12-24; Re-specific constants and comparison rows edited).
Copy of re1000/analysis/deconv5_re1000.py (2026-12-15), only paths, labels and comparison rows changed.

Method identical to the Re 500 deconvolve.py (viscous-wagner/moving_airfoil/analysis):
    L_k(t) = m xdot_k(t) + int_0^t A_c(u) xdot_k(t - u) du,   A = m delta + A_c,   x_k = tan(dA) s_k
A_c piecewise linear on the SAME nodes (uniform 0.0025 to u = 0.2, geometric x1.03 to 39.9), same rows and sqrt
row weights, same penalty lam * int (A_c'')^2 d ln(u + 0.01).
lambda chosen exactly as Re 500 (deconvolve.py), WITHOUT HR0.5: leave-one-run-out over HR0.05, HR0.1, HR0.2, HR1 on
the grid 1e-14 .. 1e-2 (half decades); score = weighted rel rms misfit of the left-out run; parsimony rule: the LARGEST
lambda whose mean LOO score is within 10 % of the minimum.  Then the four-run fit predicts HR0.5 blind.  The final A
uses all five runs at that lambda; sensitivity over lambda x 1e-2 .. 1e5.
Reference: EXACT Wagner (wagner_exact.py), not Jones.
"""
import numpy as np, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(1, os.path.join(HERE, '../../analysis'))
R1000 = os.path.join(HERE, '../../re1000/analysis')
from crossconv_re200 import lift, SRC, T0, DA, STEADY
from wagner_exact import wagner_c

V = math.tan(math.radians(DA)); LAM = 1e-9
OUT = os.path.join(HERE, 'deconv_5run'); os.makedirs(OUT, exist_ok=True)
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

ALL = sorted(SRC); assert ALL == [0.05, 0.1, 0.2, 0.5, 1.0], ALL
for T in ALL: assert SRC[T].startswith('results_'), f"HR{T} not the finished run: {SRC[T]}"
TRAIN = [T for T in ALL if T != 0.5]
G, Y, MASK = {}, {}, {}
for T in ALL:
    G[T] = design(T); y, tend = lift(SRC[T], T, TROW)
    MASK[T] = TROW <= tend + 1e-9; Y[T] = np.nan_to_num(y); assert MASK[T].all(), (T, tend)
D = penalty()

def fit(runs, lam):
    A = np.vstack([WROW[:, None] * G[T] for T in runs] + [math.sqrt(lam) * D])
    b = np.concatenate([WROW * Y[T] for T in runs] + [np.zeros(len(D))])
    return np.linalg.lstsq(A, b, rcond=None)[0]

def err(T, c):
    r = WROW * (G[T] @ c - Y[T]); return math.sqrt((r @ r) / ((WROW * Y[T]) @ (WROW * Y[T])))

def windows(T, c):
    d = G[T] @ c - Y[T]; pk = np.abs(Y[T]).max()
    return [np.abs(d[(TROW >= lo) & (TROW < hi)]).max() / pk for lo, hi in ((0, 2.5), (2.5, 10), (10, 40.01))]

rep = []
def say(s=""): print(s, flush=True); rep.append(s)
say("Re 200 plunge kernel A, five ramps; sources: " + ", ".join(f"HR{T:g}={SRC[T]}" for T in ALL))
say("\nlambda selection, leave-one-run-out over " + str(['HR%g' % T for T in TRAIN]) + " (HR0.5 unseen):")
say("   lambda     " + "  ".join(f"out=HR{T:<5g}" for T in TRAIN) + "    mean")
loo = []
for lam in 10.0 ** np.arange(-14, -1.9, 0.5):
    e = [err(T, fit([U for U in TRAIN if U != T], lam)) for T in TRAIN]
    say(f"  {lam:8.1e}   " + "  ".join(f"{x:11.2e}" for x in e) + f"   {np.mean(e):.3e}"); loo.append((lam, np.mean(e)))
emin = min(e for _, e in loo); lam_min = min(loo, key=lambda p: p[1])[0]
LAMC = max(l for l, e in loo if e <= 1.1 * emin)
say(f"LOO minimum {emin:.3e} at lambda {lam_min:.1e};  chosen lambda = {LAMC:.1e} (largest within 10 % of the minimum);"
    f"  Re 500 chose 1e-9")
c4 = fit(TRAIN, LAMC)
say(f"\nBLIND prediction of HR0.5 from the four:  rel rms {err(0.5, c4):.2e};  max|dL|/peak by window "
    "[0,2.5) [2.5,10) [10,40]: " + "  ".join(f"{x:.1e}" for x in windows(0.5, c4)) + "   (Re 500: rel rms 1.1e-4)")
for k in (1e-2, 1e-1, 10, 1e2):
    say(f"   same with lambda x {k:g}: rel rms {err(0.5, fit(TRAIN, LAMC * k)):.2e}")
c = fit(ALL, LAMC); m, Ac = c[0], c[1:]
say(f"\nFINAL fit, all five runs, lambda {LAMC:.1e}:   rel rms per run: " + "  ".join(f"HR{T:g} {err(T, c):.2e}" for T in ALL))
I = lambda c, u0: c[0] + np.trapz(np.interp(np.linspace(0, u0, 4001), NODES, c[1:]), np.linspace(0, u0, 4001))
Iw = lambda u0: math.pi / 2 + np.trapz(wagner_c(np.linspace(1e-9, u0, 4001)), np.linspace(1e-9, u0, 4001))
U = (0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10, 20, 39.9)
say(f"A_c(39.9) = {Ac[-1]:.4f}/rad;  m = {m:.4f};  steady slope a1 = {STEADY / V:.4f} (static sweep: C_L(0.5)/V = 4.5293)")
say("\nRESOLVED vs NOT: final fit over lambda x 1e-2 .. x 1e5 (rows):")
say("   lambda     m     A_c(0+)  I(.02)  I(.05)  I(.1)  | " + " ".join(f"A({u:g})".rjust(7) for u in U))
fam = {}
for k in (1e-2, 1e-1, 1, 10, 1e2, 1e3, 1e4, 1e5):
    ck = c if k == 1 else fit(ALL, LAMC * k); fam[k] = ck
    say(f"  {LAMC*k:8.1e}  {ck[0]:.4f} {ck[1]:7.2f}   {I(ck,.02):.4f}  {I(ck,.05):.4f}  {I(ck,.1):.4f} | "
        + " ".join(f"{np.interp(u, NODES, ck[1:]):7.4f}" for u in U) + ("   <- chosen" if k == 1 else ""))
c2 = np.load(os.path.join(R1000, 'deconv_5run/fit.npz'))
say("  Re1000 A_c (5-run)                               | " + " ".join(f"{np.interp(u, c2['nodes'], c2['Ac']):7.4f}" for u in U))
say(f"  Wagner(ex) {math.pi/2:.4f} {math.pi:7.2f}   {Iw(.02):.4f}  {Iw(.05):.4f}  {Iw(.1):.4f} | " + " ".join(f"{wagner_c(u):7.4f}" for u in U))
c1 = np.load(os.path.join(HERE, '../../re100/analysis/deconv_5run/fit.npz'))
say("  Re100 A_c (5-run)                                | " + " ".join(f"{np.interp(u, c1['nodes'], c1['Ac']):7.4f}" for u in U))
r5 = np.loadtxt(os.path.join(HERE, '../../analysis/deconv/A.dat'))
say("  Re500 A_c                                        | " + " ".join(f"{np.interp(u, r5[:,0], r5[:,1]):7.4f}" for u in U))
say("  Re200  A/A(39.9)                                 | " + " ".join(f"{np.interp(u, NODES, Ac)/Ac[-1]:7.4f}" for u in U))
say("  Re100  A/A(39.9)                                 | " + " ".join(f"{np.interp(u, c1['nodes'], c1['Ac'])/c1['Ac'][-1]:7.4f}" for u in U))
say("  Re1000 A/A(39.9)                                 | " + " ".join(f"{np.interp(u, c2['nodes'], c2['Ac'])/c2['Ac'][-1]:7.4f}" for u in U))
say("  Re500  A/A(39.9)                                 | " + " ".join(f"{np.interp(u, r5[:,0], r5[:,1])/r5[-1,1]:7.4f}" for u in U))
say("  Wagner/2pi                                       | " + " ".join(f"{wagner_c(u)/(2*math.pi):7.4f}" for u in U))
np.savetxt(os.path.join(OUT, 'A.dat'), np.column_stack([NODES, Ac]), fmt='%.6e',
           header=f"Re 200 plate, A = m delta + A_c, five ramps\nm = {m:.6f}  lambda = {LAMC:.1e}\nu  A_c(u) [per rad]")
np.savez(os.path.join(OUT, 'fit.npz'), nodes=NODES, Ac=Ac, m=m, lam=LAMC, trow=TROW, loo=np.array(loo),
         lo=fam[1e-2][1:], hi=fam[1e5][1:], fam_lam=LAMC * 10.0 ** np.arange(-2, 3),
         fam=np.array([fit(ALL, LAMC * 10.0 ** k) for k in range(-2, 3)]), blind_05=G[0.5] @ c4,
         **{f"y_{T}": Y[T] for T in ALL}, **{f"fit_{T}": G[T] @ c for T in ALL})
open(os.path.join(OUT, 'report.txt'), 'w').write("\n".join(rep) + "\n")
