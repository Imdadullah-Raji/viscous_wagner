#!/usr/bin/env python3
"""Final Re 400 kernels A = m delta + A_c (plunge) and B (pitch, mid-chord), 2026-12-24 (copy of re100/analysis/kernels_final_re100.py).  Same recipe as Re 1000
(re1000/analysis/kernels_final_re1000.py):
A_c : 5-ramp deconvolution (deconv_5run/fit.npz, m free) with rate-step readings spliced in: HS0.005 on [0.005, 0.025],
      HS0.01 on (0.025, 0.15]  (pitch_B_rs_re400.npz; the HS0.01 tau^2 blur is ~2 % at u = 0.01 at Re 400).
B, u <= 1 : PS0.01-x50 - HS0.01 rate step (pitch_B_rs_re400.npz; mover-off switch window replaced by the mover-on run).
B, u > 1  : deconvolved JOINTLY from PR1-x50 - HR1 and PR0.5-x50 - HR0.5 (t in [0.15, 40]), B fixed to the rate-step B on
      u <= 1, piecewise linear on geometric nodes 1 .. 39.9, 2nd-difference penalty; lambda by leave-one-ramp-out,
      parsimony rule (largest lambda within 10 % of the minimum held-out error).
Mover-off switch at t = 2 in each pitch ramp: production keeps the mover-off record (as Re 1000).  <ramp>-monchk (same t = 2
state, mover ON) is compared; SPLICE=1 replaces (2, end of check] by it (sensitivity run -> kernels_final_splice/).
Output: kernels_final/{kernels.npz, report.txt}
Run: cd re400/analysis && python3 kernels_final_re400.py
"""
import math, os, glob, numpy as np
from crossconv_re400 import raw
import sys
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, '..'); OUT = os.path.join(HERE, 'kernels_final' + ('_splice' if os.environ.get('SPLICE') == '1' else ''))
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.join(R, '..', 'analysis')); import wagner_exact as we
rep = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); rep.append(s)
DA = math.radians(0.5); V = math.tan(DA); T0, TR, b = 0.1, 0.5, 0.5

def load_pitch(d):
    parts = []
    for f in sorted(glob.glob(f'{R}/{d}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2])):
        a = np.loadtxt(f, comments='#')[:, :4]; st = float(f.split('/')[-2]); parts.append((st, a if st == 0 else a[1:]))
    out = [p[p[:, 0] <= (parts[i + 1][0] + 1e-9 if i + 1 < len(parts) else 1e99)] for i, (_, p) in enumerate(parts)]
    a = np.vstack(out); assert (np.diff(a[:, 0]) > 0).all(); return a[:, 0], a[:, 3]
def S(x):
    x = np.clip(x, 0, 1); return x**3 * (6 * x**2 - 15 * x + 10)
def ramp_twin(src, Tp):
    t, cd, cl = raw(src); th = np.arctan(V * S((t - T0) / Tp))
    return t, (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2

fz = np.load(os.path.join(HERE, 'deconv_5run', 'fit.npz')); m = float(fz['m'])
Ac_dc = lambda u: np.interp(u, fz['nodes'], fz['Ac'])
zr = np.load(os.path.join(HERE, 'pitch_B_rs_re400.npz')); uB_rs, B_rs = zr['u'], zr['B']
U1 = 1.0
B3f = lambda x: np.where(x <= U1, np.interp(x, uB_rs, B_rs, left=B_rs[0]) * (x > 0), 0.0)
nodes = np.r_[U1, np.geomspace(1.1, 39.9, 34)]
def hat(x, j):
    e = np.zeros(len(nodes)); e[j] = 1; return np.interp(x, nodes, e, left=0.0, right=e[-1])
RAMPS = {'PR1-x50': ('results_B/PR1-x50', 'results_B/HR1/postProcessing', 1.0),
         'PR0.5-x50': ('results_cfdtest/PR0.5-x50', 'results_B/HR0.5/postProcessing', 0.5)}
sys_ = {}; ds = 2.5e-4
for name, (pc, tw, Tp) in RAMPS.items():
    tq, cq = load_pitch(pc)
    i2 = np.searchsorted(tq, 2.0); P(f"{name}: C_L around the mover-off switch t = 2:", ' '.join(f'{x:.7e}' for x in cq[i2-2:i2+4]))
    mcs = sorted(glob.glob(f'{R}/{name}-monchk/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
    mc = mcs[0] if mcs else ''
    if mcs:   # mover-on continuation from the t = 2 state (sensitivity only; production = mover off, as Re 1000)
        a_ = np.vstack([np.loadtxt(f, comments='#') for f in mcs]); a_ = a_[np.argsort(a_[:, 0], kind='stable')]; _, iu = np.unique(a_[:, 0], return_index=True); a_ = a_[iu]
        w_ = (tq > 2 + 1e-9) & (tq <= a_[-1, 0] + 1e-9); dd = cq[w_] - np.interp(tq[w_], a_[:, 0], a_[:, 3])
        P(f"  mover-on check to t = {a_[-1,0]:g}: off - on max {np.abs(dd).max():.2e}, on [2.5, end] {np.abs(dd[tq[w_] >= 2.5]).max():.2e}")
    if os.path.exists(mc) and os.environ.get('SPLICE') == '1':
        P("  SENSITIVITY RUN: mover-on forces spliced on (2, end of check]")
        cq = cq.copy(); cq[w_] = np.interp(tq[w_], a_[:, 0], a_[:, 3])
    tw_, Lw_ = ramp_twin(tw, Tp)
    ts = np.round(np.arange(0.15, min(tq[-1], tw_[-1]) - 1e-9, 0.01), 9)
    y = np.interp(ts, tq, cq) - np.interp(ts, tw_, Lw_)
    s = np.arange(T0, T0 + Tp + ds / 2, ds); x = (s - T0) / Tp
    w = DA * 60 * x * (1 - x) * (1 - 2 * x) / Tp**2 * ds; w[[0, -1]] *= 0.5
    age = ts[:, None] - s[None, :]
    y0 = (B3f(age) @ w)
    G = np.column_stack([(np.where(age > U1, hat(age, jj), 0.0)) @ w for jj in range(len(nodes))])
    held = (ts >= 39) & (ts <= 40); pre = tq < T0
    P(f"{name}: to t = {tq[-1]:g}, twin to {tw_[-1]:g}; {len(ts)} samples; max|DeltaC_L| {np.abs(y).max():.3e};"
      f" held-angle |DeltaC_L| on [39,40] {np.abs(y[held]).max():.1e}; pre-motion max|C_L| {np.abs(cq[pre]).max():.1e}; C_L(40) {cq[-1]:.7f}")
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
P(f"  chosen lam_rel = {lr_ch:g} (largest within 10 % of the minimum {loo.min():.3e});  Re 1000 chose 0.1")
c = fit(list(RAMPS), lr_ch)
for n in RAMPS:
    e = err(n, c); ts_ = sys_[n]['ts']; P(f"joint fit residual {n}: rms {np.sqrt(np.mean(e**2)):.2e}, max {np.abs(e).max():.2e} at t = {ts_[np.abs(e).argmax()]:.2f};"
      f" max on t > {T0+U1+0.5:.1f}: {np.abs(e[ts_ > T0+U1+0.5]).max():.2e}")
for lr in (lr_ch / 10, lr_ch * 3):
    c2 = fit(list(RAMPS), lr); P(f"  lambda x{lr/lr_ch:g}: max|dB| on nodes {np.abs(c2 - c).max():.4f}")

du = 2.5e-4; UU = np.arange(0, 39.9 + du / 2, du)
Ac = Ac_dc(UU)
for nm, lo, hi in (('A_HS0.01', 0.025, 0.15), ('A_HS0.005', 0.005, 0.025)):
    a_ = zr[nm]; mm = (UU >= lo) & (UU <= hi); Ac[mm] = np.interp(UU[mm], a_[:, 0], a_[:, 1])
Bf = np.where(UU <= U1, np.interp(UU, uB_rs, B_rs, left=B_rs[0]), np.interp(UU, nodes, c))
np.savez(os.path.join(OUT, 'kernels.npz'), u=UU, Ac=Ac, B=Bf, m=m, nodes=nodes, c=c, uB_rs=uB_rs, B_rs=B_rs, lam_rel=lr_ch, LR=LR, loo=loo)
phi = lambda x: float(we.phi(2 * x))
P(f"\nm = {m:.4f}   (pi/2 = {math.pi/2:.4f});  A_c(39.9) = {Ac[-1]:.4f};  B(39.9) = {Bf[-1]:.4f};  B/A_c(39.9) = {Bf[-1]/Ac[-1]:.4f} (inviscid 0.25)")
P(f"{'u':>6} {'A_c':>8} {'B':>8} {'B/(b/2 A_c)':>11} {'B_inv':>8}")
for U in (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5, 10, 20, 30, 39.9):
    i = int(round(U / du)); P(f"{U:6.3f} {Ac[i]:8.4f} {Bf[i]:+8.4f} {Bf[i]/(b/2*Ac[i]):+11.4f} {b/2*2*math.pi*phi(U):8.4f}")
open(os.path.join(OUT, 'report.txt'), 'w').write('\n'.join(rep) + '\n')
print('wrote', OUT)
