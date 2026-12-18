#!/usr/bin/env python3
"""Final Re 1000 kernels A = m delta + A_c (plunge) and B (pitch, mid-chord), 2026-12-17.  Same recipe as Re 500.

A_c : 5-ramp deconvolution (deconv_5run/fit.npz, m free) with the HS0.01 rate-step reading spliced in on
      u in [0.005, 0.1]  (Re 500: R10 on the same window, predict_P4.py / empirical_C.py).  HS0.005 and HS0.02
      readings are printed alongside as a consistency check.
B, u <= 1 : PS0.01-x50 (mid-chord pitch rate step, dA 0.5 deg, tau 0.01, Tr 0.5, t0 0.1) minus its plunge twin HS0.01:
      DeltaC_L = thetadot0 [B(u) - B(u - Tr)],  u = t - t0 - tau/2  ->  B(u) = DeltaC_L/thetadot0 (+ B(u - Tr) for u >= Tr).
B, u > 1  : deconvolved JOINTLY from PR1-x50 - HR1 and PR0.5-x50 - HR0.5 (t in [0.15, 40]), B fixed to the rate-step
      B on u <= 1, piecewise linear on geometric nodes 1 .. 39.9 (continuous at u = 1), 2nd-difference penalty.
      lambda: leave-one-ramp-out (fit on one ramp, predict the other), parsimony rule as for A
      (largest lambda within 10 % of the minimum held-out error).
Conventions: pitch C_L inertial = wind axes; plunge twins rotated to wind axes; first sample of each pitch restart dir
dropped (load_pitch).  Below u = 0.005 B is held at B(0.005) (Re 500).
Output: kernels_final/{kernels.npz, report.txt, kernels_final.png}
Run: cd re1000/analysis && python3 kernels_final_re1000.py
"""
import math, os, io, contextlib, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from crossconv_re1000 import raw
import importlib.util, sys

HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, '..'); OUT = os.path.join(HERE, 'kernels_final')
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.join(R, '..', 'analysis')); import wagner_exact as we
rep = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); rep.append(s)

DA = math.radians(0.5); V = math.tan(DA); T0, TR, b = 0.1, 0.5, 0.5

def load_pitch(d):
    import glob
    parts = []
    for f in sorted(glob.glob(f'{R}/{d}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2])):
        a = np.loadtxt(f, comments='#')[:, :4]; st = float(f.split('/')[-2]); parts.append((st, a if st == 0 else a[1:]))
    out = [p[p[:, 0] <= (parts[i + 1][0] + 1e-9 if i + 1 < len(parts) else 1e99)] for i, (_, p) in enumerate(parts)]
    a = np.vstack(out); assert (np.diff(a[:, 0]) > 0).all(); return a[:, 0], a[:, 3]

def Fint(u, tau):
    X = np.clip(u / tau, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= tau, u - 0.5 * tau, tau * X**4 * (X * X - 3 * X + 2.5)))

def rs_twin(src, tau):
    t, cd, cl = raw(src)
    th = np.arctan(V / TR * (Fint(t - T0, tau) - Fint(t - T0 - TR, tau)))
    return t, (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2

def S(x):
    x = np.clip(x, 0, 1); return x**3 * (6 * x**2 - 15 * x + 10)

def ramp_twin(src, Tp):
    t, cd, cl = raw(src); th = np.arctan(V * S((t - T0) / Tp))
    return t, (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2

med = lambda y, k=10: np.median(np.lib.stride_tricks.sliding_window_view(np.pad(y, k, mode='edge'), 2 * k + 1), axis=1)
fz = np.load(os.path.join(HERE, 'deconv_5run', 'fit.npz')); m = float(fz['m'])
Ac_dc = lambda u: np.interp(u, fz['nodes'], fz['Ac'])

# ================================================================ 1. rate steps: A_c reading, early B
TAU = 0.01; thd0 = DA / TR; vd0 = V / TR
tp, cp = load_pitch('results_B/PS0.01-x50')
tt, Lt = rs_twin('results_B/HS0.01/postProcessing', TAU)
P(f"PS0.01-x50: {len(tp)} samples to t = {tp[-1]:.5g} (dt {np.median(np.diff(tp)):.1e});  HS0.01 twin to {tt[-1]:.5g}")
g = tp; Lw = np.interp(g, tt, Lt); dL = cp - Lw; u = g - T0 - TAU / 2
P(f"pre-motion: max|DeltaC_L| (t < t0) = {np.abs(dL[g < T0]).max():.2e};  max|C_L,pitch| = {np.abs(cp[g < T0]).max():.2e}")
# mover switched off at t = 0.65 (u = 0.545): size of the step
i65 = np.searchsorted(g, 0.65); j = slice(i65 - 3, i65 + 5)
P("mover-off switch at t = 0.65, DeltaC_L around it:", ' '.join(f'{x:+.3e}' for x in dL[j]))
d2 = np.abs(np.diff(dL, 2)); P(f"  max |2nd difference| of DeltaC_L near the switch {d2[i65-5:i65+5].max():.2e}, elsewhere on t in [0.62, 1.1] median {np.median(d2[(g[1:-1] > 0.62) & (g[1:-1] < 1.1)]):.2e}")
Braw = dL / thd0
k = u - TR >= u[0]; B = Braw.copy()                  # whole record: the step-down is blurred over +-tau/2 like the start, B(<0) ~ 0
for _ in range(3):                                  # recursion B(u) = Braw(u) + B(u - Tr); u - Tr <= 0.505, so 2 passes converge
    Bn = Braw.copy(); Bn[k] = Braw[k] + np.interp(u[k] - TR, u, B); B = Bn
sel = (u >= 0.005)
uB_rs, B_rs = u[sel], B[sel]

# A_c readings from the three plunge rate steps (wind axes, slope / vdot0)
rd = {}
for name, src, tau in (('HS0.005', 'results_cfdtest/HS0.005/postProcessing', 0.005), ('HS0.01', 'results_B/HS0.01/postProcessing', 0.01),
                       ('HS0.02', 'HS0.02/postProcessing', 0.02)):
    t_, L_ = rs_twin(src, tau); rd[name] = (t_ - T0 - tau / 2, med(np.gradient(L_, t_) / vd0))
P("\nA_c readings (dC_L/dt / vdot0, 21-sample median) vs deconvolved A_c (5-ramp fit):")
P(f"{'u':>6} " + ' '.join(f'{n:>9}' for n in rd) + f" {'deconv':>9}")
for U in (0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45):
    P(f"{U:6.4f} " + ' '.join(f'{np.interp(U, *rd[n]):9.4f}' for n in rd) + f" {Ac_dc(U):9.4f}")

# ================================================================ 2. B tail: joint deconvolution of the two ramps
U1 = 1.0
B3f = lambda x: np.where(x <= U1, np.interp(x, uB_rs, B_rs, left=B_rs[0]) * (x > 0), 0.0)
nodes = np.r_[U1, np.geomspace(1.1, 39.9, 34)]
def hat(x, j):
    e = np.zeros(len(nodes)); e[j] = 1; return np.interp(x, nodes, e, left=0.0, right=e[-1])
RAMPS = {'PR1-x50': ('results_B/PR1-x50', 'results_B/HR1/postProcessing', 1.0),
         'PR0.5-x50': ('results_cfdtest/PR0.5-x50', 'results_B/HR0.5/postProcessing', 0.5)}
sys_ = {}
ds = 2.5e-4
for name, (pc, tw, Tp) in RAMPS.items():
    tq, cq = load_pitch(pc); tw_, Lw_ = ramp_twin(tw, Tp)
    ts = np.round(np.arange(0.15, min(tq[-1], tw_[-1]) - 1e-9, 0.01), 9)
    y = np.interp(ts, tq, cq) - np.interp(ts, tw_, Lw_)
    s = np.arange(T0, T0 + Tp + ds / 2, ds); x = (s - T0) / Tp
    w = DA * 60 * x * (1 - x) * (1 - 2 * x) / Tp**2 * ds; w[[0, -1]] *= 0.5
    age = ts[:, None] - s[None, :]
    y0 = (B3f(age) @ w)
    G = np.column_stack([(np.where(age > U1, hat(age, jj), 0.0)) @ w for jj in range(len(nodes))])
    held = (ts >= 39) & (ts <= 40)
    P(f"\n{name}: to t = {tq[-1]:g}, twin to {tw_[-1]:g}; {len(ts)} samples; max|DeltaC_L| {np.abs(y).max():.3e};"
      f" held-angle |DeltaC_L| on [39,40] {np.abs(y[held]).max():.1e}")
    m15 = ts <= 1.0 + T0 + 1e-9
    sys_[name] = dict(ts=ts, y=y, y0=y0, G=G)
    P(f"  zero-fit check, t in [0.15, {T0+U1:.2f}] (B from the rate step only): max|DeltaC_L - B_rs * thetaddot| = "
      f"{np.abs(y - y0)[m15].max():.2e}  (max|DeltaC_L| there {np.abs(y[m15]).max():.2e})")

D2 = np.diff(np.eye(len(nodes)), 2, axis=0); B1 = float(B3f(np.array(U1)))
def fit(names, lr):
    G = np.vstack([sys_[n]['G'] for n in names]); r = np.concatenate([sys_[n]['y'] - sys_[n]['y0'] for n in names])
    lam = lr * np.linalg.norm(G); C = np.zeros((1, len(nodes))); C[0, 0] = 1e3
    return np.linalg.lstsq(np.vstack([G, lam * D2, C]), np.r_[r, np.zeros(len(D2)), 1e3 * B1], rcond=None)[0]
def err(n, c):
    return sys_[n]['G'] @ c + sys_[n]['y0'] - sys_[n]['y']
P("\nleave-one-ramp-out (fit on one ramp, predict the other); rms / max of the held-out residual:")
LR = [1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1]; loo = []
for lr in LR:
    e = [err('PR0.5-x50', fit(['PR1-x50'], lr)), err('PR1-x50', fit(['PR0.5-x50'], lr))]
    rms = math.sqrt(np.mean(np.r_[e[0], e[1]]**2)); loo.append(rms)
    P(f"  lam_rel {lr:7.0e}: rms {rms:.3e}   (PR1->PR0.5 max {np.abs(e[0]).max():.2e}, PR0.5->PR1 max {np.abs(e[1]).max():.2e})")
loo = np.array(loo); okk = loo <= 1.1 * loo.min(); lr_ch = max(l for l, o in zip(LR, okk) if o)
P(f"  chosen lam_rel = {lr_ch:g} (largest within 10 % of the minimum {loo.min():.3e});  Re 500 used 3e-2 on P1 alone")
c = fit(list(RAMPS), lr_ch)
for n in RAMPS:
    e = err(n, c); ts_ = sys_[n]['ts']; P(f"joint fit residual {n}: rms {np.sqrt(np.mean(e**2)):.2e}, max {np.abs(e).max():.2e} at t = {ts_[np.abs(e).argmax()]:.2f};"
      f" max on t > {T0+U1+0.5:.1f}: {np.abs(e[ts_ > T0+U1+0.5]).max():.2e}")

# ================================================================ 3. assemble on a fine grid and save
du = 2.5e-4; UU = np.arange(0, 39.9 + du / 2, du)
Ac = Ac_dc(UU); ur, Ar = rd['HS0.01']; mm = (UU >= 0.005) & (UU <= 0.1); Ac[mm] = np.interp(UU[mm], ur, Ar)
P(f"\nA_c splice: jump at u = 0.005: deconv {Ac_dc(0.005):.4f} -> HS0.01 {np.interp(0.005, ur, Ar):.4f};"
  f"  at u = 0.1: HS0.01 {np.interp(0.1, ur, Ar):.4f} -> deconv {Ac_dc(0.1):.4f}")
Bf = np.where(UU <= U1, np.interp(UU, uB_rs, B_rs, left=B_rs[0]), np.interp(UU, nodes, c))
np.savez(os.path.join(OUT, 'kernels.npz'), u=UU, Ac=Ac, B=Bf, m=m, nodes=nodes, c=c, uB_rs=uB_rs, B_rs=B_rs, lam_rel=lr_ch,
         LR=LR, loo=loo)
phi = lambda x: np.array([float(we.phi(2 * v)) for v in np.atleast_1d(x)])
P(f"\nm = {m:.4f}   (pi/2 = {math.pi/2:.4f})")
P(f"{'u':>6} {'A_c':>8} {'B':>8} {'a0=B/bA':>8} {'B_inv':>8} {'A_W':>8}")
for U in (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5, 10, 20, 30, 39.9):
    i = int(round(U / du)); bi = (b / 2) * 2 * math.pi * phi(U)[0]
    P(f"{U:6.3f} {Ac[i]:8.4f} {Bf[i]:+8.4f} {Bf[i]/(b*Ac[i]):+8.4f} {bi:8.4f} {2*math.pi*phi(U)[0]:8.4f}")
v = np.linspace(0.1, 39.9, 4000); Av = Ac_dc(v); Bv = np.interp(v, UU, Bf); kk = (Av @ Bv) / (Av @ Av)
P(f"k* = argmin||B - k A_c|| on u in [0.1, 40]: {kk:.4f}  (a0 = {kk/b:.4f}; inviscid 0.25 / 0.5);  ||B-kA||/||B|| = "
  f"{np.linalg.norm(Bv-kk*Av)/np.linalg.norm(Bv)*100:.1f} %")

# figure
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
uw = np.geomspace(1e-3, 39.9, 400); aw = 2 * math.pi * phi(uw)
for a, lg in zip(ax[:2], (True, False)):
    a.plot(UU[1:], Ac[1:], color='#f47230', lw=2, label=r'$A_c$ (plunge)'); a.plot(UU[1:], Bf[1:], color='#257de0', lw=2, label=r'$B$ (pitch)')
    a.plot(uw, aw / 4, color='#8a8a8a', ls='--', lw=1.2, label=r'inviscid $B=(b/2)\,2\pi\Phi$')
    a.set_xlabel('u'); a.grid(color='#e6e6e6', lw=0.5)
    if lg: a.set_xscale('log'); a.set_xlim(2e-3, 40)
    else: a.set_xlim(0, 40)
ax[0].legend(frameon=False, fontsize=8); ax[0].set_title('(a) Re 1000 kernels, log u', loc='left', fontsize=10)
ax[1].set_title('(b) linear u', loc='left', fontsize=10)
uu2 = UU[UU >= 0.005]; ax[2].plot(uu2, np.interp(uu2, UU, Bf) / (b * np.interp(uu2, UU, Ac)), color='#257de0', lw=2)
ax[2].axhline(0.5, color='#8a8a8a', ls='--', lw=1); ax[2].text(20, 0.51, 'inviscid ½', color='#666', fontsize=8)
ax[2].set_xscale('log'); ax[2].set_xlabel('u'); ax[2].set_ylabel(r'$a_0(u)=B/(bA_c)$'); ax[2].grid(color='#e6e6e6', lw=0.5)
ax[2].axvline(1, color='#bbb', lw=0.8); ax[2].text(0.012, 0.05, 'rate step', fontsize=8, color='#666', transform=ax[2].get_xaxis_transform())
ax[2].text(0.3, 0.05, 'ramp deconvolution', fontsize=8, color='#666', transform=ax[2].transAxes)
ax[2].set_title('(c) rule point a₀(u)', loc='left', fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'kernels_final.png'), dpi=150)
open(os.path.join(OUT, 'report.txt'), 'w').write('\n'.join(rep) + '\n')
print('wrote', OUT)
