#!/usr/bin/env python3
"""Re 1000 plunge ramps: parameter-free LTI (cross-convolution) test.  2026-12-14.

Same test as viscous-wagner/moving_airfoil/analysis/superposition_check.py (Re 500):
if C_L responds linearly and time-invariantly to the incidence input x(t) = dA*s((t-t0)/T_p), then
y_T = g * xdot_T for ONE response function g (added mass included: it is a distribution in g), so
    y_A * xdot_B  ==  y_B * xdot_A        for every pair of runs A, B,
with no deconvolution and no model.  xdot is analytic (smootherstep) and lives only on the ramp.
Lift is in INSTANTANEOUS relative-wind axes.  Same dA (0.5 deg) for all runs, so this tests time-invariance
and the linear superposition across ramp SHAPES/RATES; it does not test amplitude scaling.

Histories: restart directories are merged; a later restart directory overrides an earlier one from its own start
time on (HR0.1 was resumed on another machine from t = 14).  Partial (running) runs are used up to their last sample.
The quadrature floor is measured by repeating at half the grid step.
"""
import numpy as np, glob, math, os, sys
from scipy.signal import fftconvolve

HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, '..')
DA, T0, STEADY = 0.5, 0.1, 0.0453072
SRC = {0.05: 'results_cfdtest/HR0.05/postProcessing', 1.0: 'results_B/HR1/postProcessing',
       0.1: 'partial/HR0.1', 0.5: 'partial/HR0.5'}
for T, d in (('0.1', 'results_cfdtest/HR0.1/postProcessing'), ('0.5', 'results_B/HR0.5/postProcessing'),
             ('0.2', 'results_B/HR0.2/postProcessing')):
    if os.path.isdir(os.path.join(R, d)): SRC[float(T)] = d          # finished runs replace partial ones

def raw(src):
    fs = sorted(glob.glob(os.path.join(R, src, 'forceCoeffs/*/forceCoeffs.dat')), key=lambda f: float(f.split('/')[-2]))
    parts = [np.loadtxt(f, comments='#')[:, :4] for f in fs]
    starts = [float(f.split('/')[-2]) for f in fs]
    out = [p[p[:, 0] < (starts[i + 1] - 1e-9 if i + 1 < len(parts) else 1e99)] for i, p in enumerate(parts)]
    a = np.vstack(out); a = a[np.argsort(a[:, 0], kind='stable')]
    assert (np.diff(a[:, 0]) > 0).all()
    return a[:, 0], a[:, 2], a[:, 3]

def s_sd(t, Tp):
    x = np.clip((t - T0) / Tp, 0, 1)
    return x**3 * (6*x*x - 15*x + 10), 30 * x**2 * (1 - x)**2 / Tp

def lift(src, Tp, g):
    t, cd, cl = raw(src)
    th = np.arctan(np.tan(math.radians(DA)) * s_sd(t, Tp)[0])
    L = (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
    return np.interp(g, t, L, right=np.nan), t[-1]

def run(DT, verbose=True):
    g = np.arange(0, 40 + DT / 2, DT)
    Y, TEND = {}, {}
    for T, s in SRC.items(): Y[T], TEND[T] = lift(s, T, g)
    XD = {T: s_sd(g, T)[1] for T in SRC}
    def conv(y, xd):   # (y * xd)(t) on the grid g; xd supported on [t0, t0+T]: trapezoid in the kernel
        k = np.nonzero(xd)[0]; w = xd[k[0]:k[-1] + 1].copy()
        c = fftconvolve(np.nan_to_num(y), w)[:len(y)] * DT
        out = np.zeros_like(y); out[k[0]:] = c[:len(y) - k[0]]
        return out
    res = []
    Ts = sorted(SRC)
    for i, A in enumerate(Ts):
        for B in Ts[i + 1:]:
            L = conv(Y[A], XD[B]); Rr = conv(Y[B], XD[A])
            tmax = min(TEND[A], TEND[B])         # conv at t uses y up to t - t0 only
            for lo, hi in ((0, 0.5), (0.5, 2.5), (2.5, 10), (10, 40)):
                m = (g >= lo) & (g < min(hi, tmax))
                if not m.any(): continue
                d = np.abs(L[m] - Rr[m]).max(); s = np.abs(L[m]).max()
                res.append((A, B, lo, hi, min(hi, tmax), d, s))
    return res, TEND

if __name__ == '__main__':
    r1, TEND = run(1.25e-4); r2, _ = run(6.25e-5)
    print('available: ' + ', '.join(f'HR{T:g} to t={TEND[T]:.2f}' for T in sorted(TEND)))
    print(f"{'pair':10} {'window':14} {'max|L-R|':>9} {'max|L|':>9} {'rel':>8}   rel@DT/2 (quadrature floor check)")
    for a, b in zip(r1, r2):
        A, B, lo, hi, he, d, s = a
        print(f"HR{A:g}-HR{B:<5g} [{lo:4},{he:5.2f})  {d:9.2e} {s:9.2e} {d/s:8.1e}   {b[5]/b[6]:8.1e}")
