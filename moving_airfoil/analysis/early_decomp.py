#!/usr/bin/env python3
"""Plunge AND pitch early-time loading decomposition against inviscid theory and linearised Taha & Rezaei (2019), 2026-12-12.
Data: R10 (plunge rate step, w0' = q0 S(u/tau)) and P3 (mid-chord pitch rate step, same w0'), both E800, sampled per side by
system/sampleSides.  Pitch-specific = P3 - R10 (R10 linearly interpolated in u between its 0.05 writes; exact at u = 0.05, 0.2,
0.35, 0.5).  All per unit rate q0, lift units (C_L / q0).
Thin-airfoil basis on the outer region (x~ = 2x-1 = cos vt):  l = c_LE tan(vt/2) + c_TE cot(vt/2) + sum c_n sin(n vt);
lift parts: LE pi c_LE, TE pi c_TE (Kutta violation), sin (pi/2) c_1; windows 0.05-0.95 / 0.1-0.9 / 0.15-0.85.
T&R (their 3.8, 3.12; P = rho[a0/2 tan + sum a_n sin + (B_v cot + a0v tan)/2], C_L = -pi[a0 + a1 + B_v(1 + a0v)]), linearised,
with a0v B_v <-> (2C - 1)[B_v] and C[f] = int phi(2(u-s)) f'(s) ds:
   LE = -pi(a0 + (2C-1)[B_v]),  TE = -pi B_v,  sin = -pi a1,
   a0 = -2C[alpha34] + b q,  a1 = -b w0' - b q,  B_v = kappa S,  S = C[alpha34] + 2b w0' + (3b/2) q + b^2 q'.
   plunge (R10): alpha34 = w0, q = 0;   pitch-specific: alpha34 = (b/2) q, w0' = 0, q = q0 S(u/tau).
Run: cd moving_airfoil && PYTHONPATH=analysis python3 analysis/early_decomp.py  -> .out, analysis/figs/early_decomp.png
"""
import os, math, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import wagner_exact as we
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P3 = f'{R}/pitch/pitch_mid_rs_da0.5_tau0.01/postProcessing/sides'; R10 = f'{R}/ratestep/rs_da0.5_tau0.01/postProcessing/sides'
q0, t0, tau, b = math.radians(0.5) / 0.5, 0.1, 0.01, 0.5
def side(d, name):
    a = np.loadtxt(f'{d}/{name}.xy'); i = np.argsort(a[:, 0]); return a[i, 0], a[i, 3]
def loading(d, t):
    xu, pu = side(f'{d}/{t:g}', 'upper'); xl, pl = side(f'{d}/{t:g}', 'lower'); return xu, pu - pl   # lift = 2 int l dx (checked vs forces)
xg, l0P = loading(P3, 0.09); _, l0R = loading(R10, 0.1)
W = np.diff(np.r_[0.0, 0.5 * (xg[1:] + xg[:-1]), 1.0])
def onx(d, t, l0): x, l = loading(d, t); return np.interp(xg, x, l) - l0
RT = np.round(np.arange(0.15, 0.6001, 0.05), 4); LR = {t: onx(R10, t, l0R) / q0 for t in RT}
def lR(u):
    t = round(t0 + u, 6); j = np.searchsorted(RT, t - 1e-9)
    if abs(RT[min(j, len(RT) - 1)] - t) < 1e-9: return LR[RT[j]], False
    lo, hi = RT[j - 1], RT[j]; w = (t - lo) / (hi - lo); return (1 - w) * LR[lo] + w * LR[hi], True
def fit(l, xa, xb, nmax=4):
    m = (xg > xa) & (xg < xb); vt = np.arccos(2 * xg[m] - 1)
    X = np.column_stack([np.tan(vt / 2), 1 / np.tan(vt / 2)] + [np.sin(n * vt) for n in range(1, nmax + 1)])
    c = np.linalg.lstsq(X, l[m], rcond=None)[0]; return np.array([math.pi * c[0], math.pi * c[1], math.pi / 2 * c[2]])
WIN = ((0.05, 0.95), (0.1, 0.9), (0.15, 0.85))
def parts(l): v = np.array([fit(l, *w) for w in WIN]); return v[1], v.min(0), v.max(0), 2 * np.sum(l * W)
meas = {'plunge': [], 'pitch': []}
for t in RT:
    u = round(t - t0, 6); meas['plunge'].append((u, *parts(LR[t]), False))
for t in np.round(np.arange(0.15, 0.6001, 0.03), 4):
    u = round(t - t0, 6); lr, interp = lR(u); meas['pitch'].append((u, *parts(onx(P3, t, l0P) / q0 - lr), interp))
# ---------------- theory on a fine grid
du = 1e-4; u = np.arange(0, 0.5 + du / 2, du)
phi = np.array([float(we.phi(2 * x)) for x in u])
def S_(x): x = np.clip(x, 0, 1); return x**3 * (6 * x * x - 15 * x + 10)
def C(f):  # Theodorsen operator in time: step response phi(2u)
    return np.convolve(phi, np.gradient(f, du))[:len(u)] * du
def theory(kind, kap):
    s = S_(u / tau)                                            # normalised rate (per q0)
    if kind == 'plunge': w1, q = s, 0 * s; a34 = np.cumsum(s) * du
    else: w1, q = 0 * s, s; a34 = b / 2 * q
    q1 = np.gradient(q, du); Sv = C(a34) + 2 * b * w1 + 1.5 * b * q + b * b * q1; Bv = kap * Sv
    a0 = -2 * C(a34) + b * q; a1 = -b * w1 - b * q
    LE = -math.pi * (a0 + 2 * C(Bv) - Bv); TE = -math.pi * Bv; SN = -math.pi * a1
    return np.array([LE, TE, SN])                               # sign: T&R C_L = -pi[...]; positive = lift up (checked below)
KAP = {'inviscid': 0.0, 'T&R kappa_s=0.215': 0.2146, 'T&R kappa_D=0.134': 0.1345, 'T&R kappa_TR=0.409': 0.409}
TH = {(k, n): theory(k, kap) for k in ('plunge', 'pitch') for n, kap in KAP.items()}
out = []
for kind in ('plunge', 'pitch'):
    out.append(f"\n=== {kind}{' (P3 - R10)' if kind == 'pitch' else ' (R10)'}: lift parts per unit rate; measured [window range]; theory: inviscid | T&R kappa_s | kappa_D | kappa_TR")
    out.append(f"{'u':>5} | {'LE meas':>22} {'inv':>6} {'k_s':>6} {'k_D':>6} {'k_TR':>6} | {'TE meas':>22} {'k_s':>6} {'k_D':>6} {'k_TR':>6} | {'sin meas':>22} {'inv':>6} {'k_s':>6} | {'total':>7} {'inv':>6} {'k_s':>6}")
    for (uu, mid, lo, hi, tot, interp) in meas[kind]:
        i = int(round(uu / du)); T = {n: TH[(kind, n)][:, i] for n in KAP}; ks, kd, kt, iv = T['T&R kappa_s=0.215'], T['T&R kappa_D=0.134'], T['T&R kappa_TR=0.409'], T['inviscid']
        f = lambda j: f"{mid[j]:+.3f} [{lo[j]:+.2f},{hi[j]:+.2f}]"
        out.append(f"{uu:5.2f} | {f(0)} {iv[0]:+6.3f} {ks[0]:+6.3f} {kd[0]:+6.3f} {kt[0]:+6.3f} | {f(1)} {ks[1]:+6.3f} {kd[1]:+6.3f} {kt[1]:+6.3f} | "
                   f"{f(2)} {iv[2]:+6.3f} {ks[2]:+6.3f} | {tot:+7.3f} {iv.sum():+6.3f} {ks.sum():+6.3f}" + ('  (R10 interp.)' if interp else ''))
print('\n'.join(out))
# ---------------- figure
fig, ax = plt.subplots(2, 3, figsize=(12, 6), sharex=True)
names = ['leading-edge term (tan)', 'trailing-edge term (cot): Kutta violation', 'sin term (added mass / U q)']
sty = {'inviscid': ('k', '-'), 'T&R kappa_s=0.215': ('C1', '--'), 'T&R kappa_D=0.134': ('C2', ':'), 'T&R kappa_TR=0.409': ('C3', '-.')}
for r, kind in enumerate(('plunge', 'pitch')):
    M = meas[kind]; U_ = np.array([m[0] for m in M])
    for j in range(3):
        a = ax[r, j]; mid = np.array([m[1][j] for m in M]); lo = np.array([m[2][j] for m in M]); hi = np.array([m[3][j] for m in M])
        a.fill_between(U_, lo, hi, color='0.8'); a.plot(U_, mid, 'o-', c='C0', ms=3, lw=1, label='CFD (fit; band: window)')
        for n, (c, ls) in sty.items(): a.plot(u, TH[(kind, n)][j], ls, c=c, lw=1, label=n)
        a.axhline(0, c='0.6', lw=0.5); a.set_title(f"{kind}: {names[j]}", fontsize=8)
ax[0, 1].set_ylim(-1.7, 0.2); ax[1, 1].set_ylim(-1.3, 0.2); ax[1, 1].text(0.1, -1.2, 'T&R spike to -60 at u<0.01 (b$^2\\dot q$ term) clipped', fontsize=6)
ax[0, 0].legend(fontsize=6); [a.set_xlabel('u') for a in ax[1]]; ax[0, 0].set_ylabel('lift part / rate (plunge)'); ax[1, 0].set_ylabel('lift part / rate (pitch-specific)')
fig.tight_layout(); fig.savefig(f'{R}/analysis/figs/early_decomp.png', dpi=150)
