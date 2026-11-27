#!/usr/bin/env python3
"""Predictions from the deconvolved kernel A = m delta + A_c (deconvolve.py) for SINUSOIDAL plunge.  2026-10-31.

1. Frequency response.  For x = x^ e^{iwt}, L = H(w) x^ e^{iwt} with
       H(w) = iw m + A_inf + iw int_0^U (A_c(u) - A_inf) e^{-iwu} du        (A_inf = A_c(39.9), U = 39.9)
   i.e. the viscous analogue of Theodorsen's iw pi/2 + 2 pi C(k), k = w c/2U = w/2.  Self-check: the same integral on
   Wagner's (Jones) kernel must reproduce C(k) from the Hankel functions.
   Only the TOTAL H is determined by the data.  Splitting it into added mass + circulatory needs m, which is not
   determined (deconv/README.md): moving dm from m into early A_c changes the "circulatory" part by iw dm.
2. A time-domain BLIND prediction of one test case, written before the CFD run exists:
       s(t) = e(t) sin(w (t - t0)),  e = smootherstep over one period from t0 = 0.1,   x = tan(dA) s,  dA = 0.5 deg
   lift in instantaneous wind axes, as plunge_data.lift() computes it from the CFD.  The spread is the regularisation
   family (lambda x 1e-2 .. 1e2).  Not included: the static cubic (-1.7e-4 relative at 0.5 deg) and the unsettled
   long-time limit (A_inf pinned to ~0.1-0.4 %, PITCHUP_DESIGN 12.6), which shifts mainly the low-k response.
Usage: predict_harmonic.py [k=0.5]   ->  analysis/harmonic/
"""
import numpy as np, math, os, sys, hashlib, datetime
from scipy.special import hankel2
from scipy.signal import fftconvolve

H_ = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(H_, 'harmonic'); os.makedirs(OUT, exist_ok=True)
f = np.load(os.path.join(H_, 'deconv', 'fit.npz'))
NODES, FAM = f['nodes'], f['fam']                      # FAM rows: [m, A_c(nodes)] for lambda x 1e-2 .. 1e2
ICH = list(f['fam_lam']).index(float(f['lam']))         # the chosen kernel's row
DA, T0 = 0.5, 0.1; V = math.tan(math.radians(DA))
du = 1e-4; U = np.arange(0, NODES[-1] + du / 2, du)

def H(w, c):
    """total transfer function of kernel row c = [m, A_c(nodes)]"""
    A = np.interp(U, NODES, c[1:]); ainf = A[-1]
    return 1j * w * c[0] + ainf + 1j * w * np.trapz((A - ainf) * np.exp(-1j * w * U), U)

def wagner(u): return 2 * math.pi * (1 - 0.165 * np.exp(-0.0455 * 2 * u) - 0.335 * np.exp(-0.3 * 2 * u))
def theodorsen(k):
    h1, h0 = hankel2(1, k), hankel2(0, k); return h1 / (h1 + 1j * h0)

rep = []
def say(s=""): print(s); rep.append(s)

# --- 1. frequency response -------------------------------------------------------------------------------------
cw = np.r_[math.pi / 2, wagner(NODES)]                  # Wagner kernel in the same representation
say("Self-check: Wagner (Jones) kernel through the same integral vs Theodorsen C(k) from Hankel functions")
for k in (0.1, 0.5, 1, 2):
    w = 2 * k; Cw = (H(w, cw) - 1j * w * math.pi / 2) / (2 * math.pi)
    say(f"  k {k:4}:  from kernel {Cw.real:+.4f}{Cw.imag:+.4f}i   Theodorsen {theodorsen(k).real:+.4f}{theodorsen(k).imag:+.4f}i")

say("\nTotal lift per unit incidence, normalised by its own quasi-steady value: H(w)/A_inf (viscous) and")
say("[iw pi/2 + 2 pi C(k)]/2 pi (thin airfoil).  k = w/2.  Viscous spread = regularisation family.")
say("     k   |H|/A_inf viscous (spread)   phase deg (spread)  |  |H|/2pi thin   phase deg  | viscous |H| / thin |H|")
K = np.r_[0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5]
tab = []
for k in K:
    w = 2 * k; hv = np.array([H(w, c) for c in FAM]); ainf = FAM[ICH, -1]
    ht = 1j * w * math.pi / 2 + 2 * math.pi * theodorsen(k)
    mag = np.abs(hv) / ainf; ph = np.degrees(np.angle(hv))
    say(f"  {k:5}   {mag[ICH]:.4f} ({mag.min():.4f}-{mag.max():.4f})     {ph[ICH]:+7.2f} ({ph.min():+.2f}..{ph.max():+.2f})"
        f"   |  {abs(ht)/(2*math.pi):.4f}      {math.degrees(np.angle(ht)):+7.2f}   |  {abs(hv[ICH])/abs(ht):.4f}")
    tab.append([k, hv[ICH].real, hv[ICH].imag, mag.min(), mag.max(), ph.min(), ph.max(), ht.real, ht.imag])
np.savetxt(os.path.join(OUT, 'H_viscous.dat'), np.array(tab),
           header="k  ReH  ImH (chosen kernel, per rad)  |H|/Ainf min max  phase_deg min max  ReH_thin ImH_thin", fmt='%.6e')

# --- 2. time-domain blind prediction ---------------------------------------------------------------------------
k = float(sys.argv[1]) if len(sys.argv) > 1 else 0.5
w = 2 * k; Te = 2 * math.pi / w; DT = 2.5e-4; TMAX = 40.0
t = np.arange(0, TMAX + DT / 2, DT)
def s_sd(t):
    xe = np.clip((t - T0) / Te, 0, 1); e = xe**3 * (6*xe*xe - 15*xe + 10); ed = 30 * xe**2 * (1 - xe)**2 / Te
    ph = w * (t - T0); on = t >= T0
    return np.where(on, e * np.sin(ph), 0.0), np.where(on, ed * np.sin(ph) + e * w * np.cos(ph), 0.0)
s, sd = s_sd(t); xd = V * sd
P = []
for c in FAM:
    A = np.interp(t, NODES, c[1:], right=c[-1])         # A_c held at A_c(39.9) beyond the last node
    P.append(c[0] * xd + fftconvolve(A, xd)[:len(t)] * DT)
P = np.array(P); Lp = P[ICH]
# the run's lift is in instantaneous wind axes, where the linear response to incidence atan(V s) is what A predicts;
# atan(V s) - V s ~ (V s)^3/3 is 2.5e-5 relative: ignored
late = t >= TMAX - 2 * Te                               # check against H over the last two periods
M = np.column_stack([np.sin(w * (t[late] - T0)), np.cos(w * (t[late] - T0)), np.ones(late.sum())])
a, b, c0 = np.linalg.lstsq(M, Lp[late], rcond=None)[0]
hss = H(w, FAM[ICH]) * V
say(f"\nBLIND PREDICTION  k = {k} (w = {w}, period {Te:.4f}),  dA = {DA} deg,  onset envelope over one period from t0 = {T0}")
say(f"  steady state from the time series (last 2 periods): amplitude {math.hypot(a, b):.6f}, phase "
    f"{math.degrees(math.atan2(b, a)):+.3f} deg, mean {c0:+.2e}")
say(f"  steady state from H(w):                            amplitude {abs(hss):.6f}, phase {math.degrees(np.angle(hss)):+.3f} deg")
say(f"  quasi-steady (A_inf x amplitude, no lag):          amplitude {FAM[ICH, -1] * V:.6f}")
say(f"  peak |L| {np.abs(Lp).max():.6f};  family spread max|dL| {np.abs(P - Lp).max():.2e} "
    f"({np.abs(P - Lp).max() / np.abs(Lp).max():.1e} of peak)")
fn = os.path.join(OUT, f'prediction_k{k}.dat')
stamp = datetime.datetime.now().astimezone().isoformat(timespec='seconds')
np.savetxt(fn, np.column_stack([t, Lp, P.min(0), P.max(0), V * s])[::4],
           header=f"BLIND prediction, written {stamp}, before any CFD of this case.\n"
                  f"plate-frame plunge, s(t) = e(t) sin(w(t-t0)), w = {w}, t0 = {T0}, e = smootherstep over {Te:.6f};"
                  f" x = tan({DA} deg) s\nt  L_pred(wind axes)  L_min  L_max (lambda family)  x(t)", fmt='%.8e')
h = hashlib.sha256(open(fn, 'rb').read()).hexdigest()
say(f"  -> {fn}\n  sha256 {h}  ({stamp})")
open(os.path.join(OUT, f'report_k{k}.txt'), 'w').write("\n".join(rep) + "\n")
np.savez(os.path.join(OUT, f'prediction_k{k}.npz'), t=t, P=P, ich=ICH, s=s, K=K, tab=np.array(tab))
