#!/usr/bin/env python3
"""BLIND prediction of a pitch ramp about MID-CHORD from the plunge kernel, under the inviscid 3/4-chord rule.  2026-10-31.

Model (Theodorsen's split, applied to the viscous kernel A = m delta + A_c from deconvolve.py; c = U = 1):
    C_L(t) = m thetadot + (1/2 - x_p)(pi/2) thetaddot  +  int A_c(u) alpha34dot(t - u) du,
    alpha_34 = theta + (3/4 - x_p) thetadot,   theta = dTh s((t - t0)/T_p), smootherstep, t0 = 0.1.
At x_p = 1/2 the thetaddot added-mass term vanishes and the leading-edge suction parameter is theta alone, so the
nonlinearity is that of plunge (PITCHUP_DESIGN section 4).  What is NEW against plunge is only the (1/4) thetadot in
alpha_34: the hypothesis under test is A_q = (3/4 - x_p) A_alpha, i.e. Pistolesi's rule holds viscously at Re 500.
The freestream is fixed, so the CFD's inertial liftDir already gives wind-axis lift (no rotation needed).

Spread = regularisation family (lambda x 1e-2..1e2): a LOWER bound on the ambiguity of the unresolved early kernel,
which reaches this prediction through (1/4) thetaddot (PITCHUP_DESIGN 12.4, 12.9).  Also reported: the prediction
WITHOUT the rate term (theta alone driving the plunge kernel), so the size of the effect being tested is on record.
Usage: predict_pitch.py [Tp ...]  (default 0.5 1)   ->  analysis/pitch/
"""
import numpy as np, math, os, sys, hashlib, datetime
from scipy.signal import fftconvolve

H_ = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H_, 'pitch'); os.makedirs(OUT, exist_ok=True)
f = np.load(os.path.join(H_, 'deconv', 'fit.npz'))
NODES, FAM = f['nodes'], f['fam']; ICH = list(f['fam_lam']).index(float(f['lam']))
DTH, XP, T0, DT, TMAX = 0.5, 0.5, 0.1, 2.5e-4, 40.0
th = math.radians(DTH); t = np.arange(0, TMAX + DT / 2, DT)

def motion(Tp):
    x = np.clip((t - T0) / Tp, 0, 1); inr = (t > T0) & (t < T0 + Tp)
    s = x**3 * (6*x*x - 15*x + 10)
    return th * s, th * 30 * x**2 * (1 - x)**2 / Tp, np.where(inr, th * 60 * x * (1 - x) * (1 - 2*x) / Tp**2, 0.0)

def predict(c, Tp):
    theta, td, tdd = motion(Tp)
    A = np.interp(t, NODES, c[1:], right=c[-1]); conv = lambda y: fftconvolve(A, y)[:len(t)] * DT
    nc = c[0] * td + (0.5 - XP) * (math.pi / 2) * tdd
    circ = conv(td + (0.75 - XP) * tdd)
    return nc + circ, nc + conv(td)                    # (3/4-chord rule, without the rate term)

rep = []
def say(s=""): print(s); rep.append(s)
stamp = datetime.datetime.now().astimezone().isoformat(timespec='seconds')
say(f"BLIND pitch-ramp predictions, mid-chord pivot (x_p = {XP}), dTheta = {DTH} deg, t0 = {T0}; written {stamp}")
for Tp in [float(a) for a in sys.argv[1:]] or [0.5, 1.0]:
    R = np.array([predict(c, Tp) for c in FAM]); P, P0 = R[:, 0], R[:, 1]; Lp = P[ICH]
    ramp = t < T0 + Tp + 0.3; pk = np.abs(Lp).max(); ipk = np.abs(Lp).argmax()
    say(f"\nT_p = {Tp}:  peak C_L {pk:.5f} at t = {t[ipk]:.4f}   (added mass m*thetadot peak {FAM[ICH,0]*th*1.875/Tp:.5f})")
    say(f"  family spread: ramp window max {np.ptp(P[:, ramp], 0).max():.2e} ({np.ptp(P[:, ramp], 0).max()/pk:.1%} of peak);"
        f"  after it {np.ptp(P[:, ~ramp], 0).max():.1e}")
    say("  effect under test, (3/4-rule) - (no rate term), and the family spread at the same times:")
    for tt in (T0 + Tp / 2, T0 + Tp, T0 + Tp + 0.25, T0 + Tp + 0.5, T0 + Tp + 1, T0 + Tp + 2, T0 + Tp + 5, 20, 40):
        i = np.searchsorted(t, tt)
        say(f"    t {tt:6.3f}:  C_L {Lp[i]:.6f}   rate effect {Lp[i] - P0[ICH][i]:+.2e}   spread {np.ptp(P[:, i]):.1e}")
    fn = os.path.join(OUT, f'prediction_mid_Tp{Tp}.dat')
    np.savetxt(fn, np.column_stack([t, Lp, P.min(0), P.max(0), P0[ICH], motion(Tp)[0]])[::2],
               header=f"BLIND prediction, written {stamp}, before any CFD of this case.\n"
                      f"pitch about mid-chord, theta = {DTH} deg * smootherstep((t-{T0})/{Tp}); model: 3/4-chord rule on the "
                      f"plunge kernel (predict_pitch.py)\nt  CL_pred  CL_min  CL_max (lambda family)  CL_no_rate_term  theta(rad)",
               fmt='%.8e')
    h = hashlib.sha256(open(fn, 'rb').read()).hexdigest(); say(f"  -> {fn}\n     sha256 {h}")
    np.savez(os.path.join(OUT, f'prediction_mid_Tp{Tp}.npz'), t=t, P=P, P0=P0, ich=ICH, theta=motion(Tp)[0])
open(os.path.join(OUT, 'report.txt'), 'w').write("\n".join(rep) + "\n")
