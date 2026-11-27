#!/usr/bin/env python3
"""Indicial lift function A(t) of the plate (Re 500) from the plunge-ramp runs, by joint regularised least squares.

Model (Duhamel, input x_k(t) = V s_k(t), V = tan dA, i.e. the plunge-induced incidence):
    L_k(t) = m xdot_k(t) + int_0^t A_c(u) xdot_k(t - u) du,         A(t) = m delta(t) + A_c(t)
m is the added-mass (non-circulatory) impulse, pi/2 in thin-airfoil theory; A_c is piecewise linear on nodes that are
uniform (0.0025) to u = 0.2 and geometric beyond, to 39.9.  All runs are fitted together: each ramp's input spectrum
has zeros at different frequencies, so the stack is better posed than any single run.  Rows are weighted by
sqrt(row spacing), so the misfit approximates the L2 norm in time.  Penalty: lam * int (d2 A_c/dx2)^2 dx, x = ln(u + 0.01)
(curvature in log-time, consistent across the uniform and geometric node spacings).  FFT division is not used (spectral zeros, non-periodic records,
the delta): see the 2026-10-26 discussion.

lam is chosen WITHOUT T_p = 0.5: leave-one-run-out over the other four.  Then a fit to those four predicts T_p = 0.5
blind.  The final A uses all five runs.  Output: analysis/deconv/ (A.dat, report.txt).
"""
import numpy as np, math, os, sys
from plunge_data import DA, T0, RUNS, lift

V = math.tan(math.radians(DA))
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'deconv'); os.makedirs(OUT, exist_ok=True)
NODES = np.r_[np.arange(0, 0.2, 0.0025), 0.2 * 1.03 ** np.arange(0, 400)]
NODES = np.r_[NODES[NODES < 39.9], 39.9]
TROW = np.r_[np.arange(0, 2.5, 5e-4), np.arange(2.5, 10, 5e-3), np.arange(10, 40 + 1e-9, 0.05)]
WROW = np.sqrt(np.gradient(TROW))
Q = 2000                                          # quadrature points across each ramp

def xdot(t, Tp):
    x = np.clip((t - T0) / Tp, 0, 1); return V * 30 * x**2 * (1 - x)**2 / Tp

DT1 = {0.05: 2.5e-4, 0.1: 5e-4, 0.2: 5e-4, 0.5: 5e-4, 1.0: 5e-4}   # ramp-phase dt of each run

def design(Tp, c=0.0):
    """Columns: [m, A_c(nodes)].  Row i, node j: int phi_j(t_i - tau - c dt) xdot(tau) dtau, midpoint rule over the ramp.
    c dt is the solver's lag in applying the frame velocity (dt differs between runs, so no common kernel absorbs it)."""
    tau = T0 + Tp * (np.arange(Q) + 0.5) / Q; w = xdot(tau, Tp) * Tp / Q
    u = TROW[:, None] - tau[None, :] - c * DT1[Tp]; ok = u >= 0
    u = np.minimum(u, NODES[-1])
    j = np.clip(np.searchsorted(NODES, u, 'right') - 1, 0, len(NODES) - 2)
    f = (u - NODES[j]) / (NODES[j + 1] - NODES[j])
    ww = np.where(ok, w[None, :], 0.0); row = np.broadcast_to(np.arange(len(TROW))[:, None], u.shape)
    n = len(NODES); M = np.zeros(len(TROW) * n)
    np.add.at(M, (row * n + j).ravel(), (ww * (1 - f)).ravel())
    np.add.at(M, (row * n + j + 1).ravel(), (ww * f).ravel())
    return np.column_stack([xdot(TROW - c * DT1[Tp], Tp), M.reshape(len(TROW), n)])

def penalty():
    """sqrt-weighted second derivative of A_c in x = ln(u + 0.01), on the non-uniform nodes: ||D c||^2 ~ int A_c''(x)^2 dx.
    (Plain second differences over node index under-penalised the dense uniform nodes and let A_c ring at 0.05-0.2.)"""
    x = np.log(NODES + 0.01); n = len(NODES); D = np.zeros((n - 2, n + 1))
    for i in range(n - 2):
        h0, h1 = x[i + 1] - x[i], x[i + 2] - x[i + 1]
        D[i, 1 + i:4 + i] = np.array([2 / (h0 * (h0 + h1)), -2 / (h0 * h1), 2 / (h1 * (h0 + h1))]) * math.sqrt((h0 + h1) / 2)
    return D

print("building design matrices ...", file=sys.stderr)
G = {T: design(T) for T in RUNS}
Y = {}
for T, src in RUNS.items():
    g, L = lift(src, T); Y[T] = np.interp(TROW, g, L)
D = penalty()

def fit(runs, lam):
    A = np.vstack([WROW[:, None] * G[T] for T in runs] + [math.sqrt(lam) * D])
    b = np.concatenate([WROW * Y[T] for T in runs] + [np.zeros(len(D))])
    return np.linalg.lstsq(A, b, rcond=None)[0]

def err(T, c):
    """weighted rms misfit relative to the weighted rms of the signal"""
    r = WROW * (G[T] @ c - Y[T]); return math.sqrt((r @ r) / ((WROW * Y[T]) @ (WROW * Y[T])))

def windows(T, c):
    d = G[T] @ c - Y[T]; pk = np.abs(Y[T]).max()
    return [np.abs(d[(TROW >= lo) & (TROW < hi)]).max() / pk for lo, hi in ((0, 2.5), (2.5, 10), (10, 40.01))]

rep = []
def say(s=""): print(s); rep.append(s)

TRAIN = [T for T in sorted(RUNS) if T != 0.5]
say(f"runs: {sorted(RUNS)}   nodes {len(NODES)}   rows/run {len(TROW)}   V = tan({DA} deg) = {V:.6g}")
say("\nlambda selection, leave-one-run-out over " + str(TRAIN) + " (T_p = 0.5 unseen):")
say("   lambda     " + "  ".join(f"out={T:<5}" for T in TRAIN) + "    mean")
loo = []
for lam in 10.0 ** np.arange(-14, -1.9, 0.5):
    e = [err(T, fit([U for U in TRAIN if U != T], lam)) for T in TRAIN]
    say(f"  {lam:8.1e}   " + "  ".join(f"{x:9.2e}" for x in e) + f"   {np.mean(e):.3e}"); loo.append((lam, np.mean(e)))
# parsimony ("one-standard-error") rule: the LOO minimum sits at tiny lambda because T_p = 0.05 chases its own ~2e-3
# non-LTI floor and makes A_c ring at 0.05-0.2, below the resolvable time scale.  Take the LARGEST lambda within 10 %.
emin = min(e for _, e in loo); lam = max(l for l, e in loo if e <= 1.1 * emin)
say(f"LOO minimum {emin:.3e};  chosen lambda = {lam:.1e} (largest within 10 % of it)")

if 0.5 in RUNS:
    c4 = fit(TRAIN, lam)
    say(f"\nBLIND prediction of T_p = 0.5 from {TRAIN}:  rel rms {err(0.5, c4):.2e};  max|dL|/peak by window "
        "[0,2.5) [2.5,10) [10,40]: " + "  ".join(f"{x:.1e}" for x in windows(0.5, c4)))

c = fit(sorted(RUNS), lam)
say(f"\nFINAL fit, all runs, lambda {lam:.1e}:")
say("   T_p    rel rms    max|dL|/peak  [0,2.5) [2.5,10) [10,40]")
for T in sorted(RUNS):
    say(f"  {T:5}   {err(T, c):.2e}           " + "  ".join(f"{x:.1e}" for x in windows(T, c)))
m, Ac = c[0], c[1:]
slope = Y[0.05][-1] / V
def wagner(u):                                   # thin airfoil, Jones' approximation, s = 2u semichords
    return 2 * math.pi * (1 - 0.165 * np.exp(-0.0455 * 2 * u) - 0.335 * np.exp(-0.3 * 2 * u))
def impulse(c, u0):                               # m + int_0^u0 A_c: what the data fix even where A_c is unresolved
    uu = np.linspace(0, u0, 4001); return c[0] + np.trapz(np.interp(uu, NODES, c[1:]), uu)
def impulse_w(u0):
    uu = np.linspace(0, u0, 4001); return math.pi / 2 + np.trapz(wagner(uu), uu)

say(f"\nA_c(39.9) = {Ac[-1]:.4f} per rad   static slope L(40)/V of T_p = 0.05: {slope:.4f};  thin airfoil 2 pi = {2*math.pi:.4f}")
say("\nRESOLVED vs NOT: final fit over lambda x 1e-2 .. x 1e5.  The split between m and A_c inside u < ~0.05 (the fastest")
say("ramp) is not determined by the data; the cumulative impulse I(u0) = m + int_0^u0 A_c is, and so is A_c beyond ~0.25.")
U = (0.05, 0.1, 0.25, 0.5, 1, 2, 5, 10, 20)
say("   lambda     m     A_c(0+)  I(.02)  I(.05)  I(.1)  | " + " ".join(f"A({u})".rjust(7) for u in U))
for k in (1e-2, 1e-1, 1, 10, 1e2, 1e3, 1e4, 1e5):
    ck = c if k == 1 else fit(sorted(RUNS), lam * k)
    say(f"  {lam*k:8.1e}  {ck[0]:.4f} {ck[1]:7.2f}   {impulse(ck,.02):.4f}  {impulse(ck,.05):.4f}  {impulse(ck,.1):.4f} | "
        + " ".join(f"{np.interp(u, NODES, ck[1:]):7.4f}" for u in U) + ("   <- chosen" if k == 1 else ""))
say(f"  Wagner     {math.pi/2:.4f} {math.pi:7.2f}   {impulse_w(.02):.4f}  {impulse_w(.05):.4f}  {impulse_w(.1):.4f} | "
    + " ".join(f"{wagner(u):7.4f}" for u in U))
say("  A/A(inf)                                         | " + " ".join(f"{np.interp(u, NODES, Ac)/Ac[-1]:7.4f}" for u in U))
say("  Wagner/2pi                                       | " + " ".join(f"{wagner(u)/(2*math.pi):7.4f}" for u in U))
say("  (A(inf) = A_c(39.9); the tail is still rising ~1e-4 there, see PITCHUP_DESIGN T_END note)")
np.savetxt(os.path.join(OUT, 'A.dat'), np.column_stack([NODES, Ac]),
           header=f"indicial lift A(t) = m delta(t) + A_c(t), Re 500 plate, from plunge ramps {sorted(RUNS)}\n"
                  f"m = {m:.6f}   lambda = {lam:.1e}\nu  A_c(u)   [per radian of incidence]", fmt='%.6e')
np.savez(os.path.join(OUT, 'fit.npz'), nodes=NODES, Ac=Ac, m=m, lam=lam, trow=TROW, wagner=wagner(NODES),
         Ac_lo=fit(sorted(RUNS), lam * 1e-2)[1:], Ac_hi=fit(sorted(RUNS), lam * 1e5)[1:],
         # the regularisation family used by predict_harmonic.py for its spread: lambda x 1e-2 .. 1e2
         fam_lam=lam * 10.0 ** np.arange(-2, 3), fam=np.array([fit(sorted(RUNS), lam * 10.0 ** k) for k in range(-2, 3)]),
         **{f"y_{T}": Y[T] for T in RUNS}, **{f"fit_{T}": G[T] @ c for T in RUNS},
         **({"blind_0.5": G[0.5] @ c4} if 0.5 in RUNS else {}))
open(os.path.join(OUT, 'report.txt'), 'w').write("\n".join(rep) + "\n")
