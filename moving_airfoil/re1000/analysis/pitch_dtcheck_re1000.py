#!/usr/bin/env python3
"""Re 1000 time-step check of the late pitch kernel B(u) (check T, RE1000_DESIGN.md), 2026-12-15.

base : PR0.5-x50       (cfd-test, partial/PR0.5-x50)  - HR0.5       (results_B/HR0.5)   hold dt 1.25e-3
half : PR0.5-x50-dt2   (local, from base's t = 2)      - HR0.5-dt2   (local, from HR0.5's t = 2) hold dt 6.25e-4
Both pitch runs: moving mesh to t = 2 (identical, same run), mover OFF after t = 2.  Both pairs are identical for
t <= 2, so the two B differ only through the hold-phase time step.

DeltaC_L(t) = pitch - twin = int B(t - s) thetaddot(s) ds  (Re 500 convention: pitch C_L is inertial = wind axes;
twin C_L rotated to wind axes; first sample of every restart directory dropped).  B is deconvolved on u in [0, 5.9]
(piecewise linear, 2nd-difference penalty, the SAME operator and lambda for both pairs), so dB is the regularised
deconvolution of the data difference, which is zero for t <= 2.
Pass rule (fixed before the run, as Re 500 §9): |dB| <= 0.01 and |da0| <= 0.01 on 1 < u <= 4.9, a0 = B/(b A_c(u)).
Run: cd re1000/analysis && python3 pitch_dtcheck_re1000.py
"""
import glob, math, os, numpy as np
from crossconv_re1000 import raw

HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, '..')
TH, TP, T0, b, TE = math.radians(0.5), 0.5, 0.1, 0.5, 6.0

def load_pitch(*dirs):
    """Merge forceCoeffs restart directories; drop the first sample of each restart dir; later dirs win."""
    parts = []
    for d in dirs:
        for f in sorted(glob.glob(f'{R}/{d}/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2])):
            a = np.loadtxt(f, comments='#')[:, :4]; st = float(f.split('/')[-2])
            parts.append((st, a if st == 0 else a[1:]))
    parts.sort(key=lambda p: p[0])
    out = [p[p[:, 0] <= (parts[i + 1][0] + 1e-9 if i + 1 < len(parts) else 1e99)] for i, (_, p) in enumerate(parts)]   # boundary sample from the earlier dir
    a = np.vstack(out); assert (np.diff(a[:, 0]) > 0).all(); return a[:, 0], a[:, 3]

def S(x):
    x = np.clip(x, 0, 1); return x**3 * (6 * x**2 - 15 * x + 10)

def twin(src_list):
    t, cd, cl = [], [], []
    for s in src_list:                       # (dir, tmin, tmax)
        tt, d, c = raw(s[0]); m = (tt > s[1]) & (tt <= s[2]); t += [tt[m]]; cd += [d[m]]; cl += [c[m]]
    t, cd, cl = map(np.concatenate, (t, cd, cl))
    th = np.arctan(np.tan(TH) * S((t - T0) / TP))
    return t, (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2

# ---- data
tpb, cpb = load_pitch('partial/PR0.5-x50/forceCoeffs')
tph_, cph_ = load_pitch('PR0.5-x50-dt2/postProcessing/forceCoeffs')
k = tpb <= 2 + 1e-9; tph, cph = np.r_[tpb[k], tph_], np.r_[cpb[k], cph_]
ttb, Ltb = twin([('results_B/HR0.5/postProcessing', -1, 99)])
tth, Lth = twin([('results_B/HR0.5/postProcessing', -1, 2 + 1e-9), ('HR0.5-dt2/postProcessing', 2 + 1e-9, 99)])
print(f"pitch base to t = {tpb[-1]:g}, half to {tph[-1]:g};  twin base to {ttb[-1]:g}, half to {tth[-1]:g}")

ts = np.round(np.arange(0.12, TE + 1e-9, 0.005), 9)
dL = {'base': np.interp(ts, tpb, cpb) - np.interp(ts, ttb, Ltb), 'half': np.interp(ts, tph, cph) - np.interp(ts, tth, Lth)}

# ---- operator: DeltaC_L(ts) = sum_j c_j int hat_j(ts - s) thetaddot(s) ds
ds = 2.5e-5; s = np.arange(T0, T0 + TP + ds / 2, ds); x = (s - T0) / TP
tdd = TH * 60 * x * (1 - x) * (1 - 2 * x) / TP**2; w = tdd * ds; w[[0, -1]] *= 0.5
nodes = np.round(np.arange(0, TE - T0 + 1e-9, 0.05), 9)
def hat(u, j):
    e = np.zeros(len(nodes)); e[j] = 1; return np.interp(u, nodes, e, left=0.0, right=0.0)
U = ts[:, None] - s[None, :]
G = np.column_stack([(hat(U, j) * w).sum(1) for j in range(len(nodes))])
D2 = np.diff(np.eye(len(nodes)), 2, axis=0)
fz = np.load(f'{HERE}/deconv_2run/fit.npz'); Ac = lambda u: np.interp(u, fz['nodes'], fz['Ac'])

def solve(lam_rel):
    lam = lam_rel * np.linalg.norm(G); out = {}
    for kk, y in dL.items():
        c = np.linalg.lstsq(np.vstack([G, lam * D2]), np.r_[y, np.zeros(len(D2))], rcond=None)[0]
        out[kk] = (c, np.sqrt(np.mean((G @ c - y)**2)))
    return out

print("\nDeltaC_L (pitch - twin):")
print(f"{'t':>5} {'base':>11} {'dt/2':>11} {'diff':>10}")
for T in (0.2, 0.4, 0.6, 1.0, 1.5, 2.0, 2.5, 3, 4, 5, 6):
    i = np.argmin(abs(ts - T)); print(f"{T:5.2f} {dL['base'][i]:+11.4e} {dL['half'][i]:+11.4e} {dL['half'][i]-dL['base'][i]:+10.2e}")
dd = np.abs(dL['half'] - dL['base']); thd_max = TH * 1.875 / TP
print(f"max|diff| t <= 2: {dd[ts <= 2].max():.1e};  max|diff| (2, 6]: {dd.max():.2e} at t = {ts[dd.argmax()]:.3f};"
      f"  as B scale (/theta_dot_max) {dd.max()/thd_max:.4f}")

uu = np.linspace(1.0, 4.9, 400); verdict = {}
for lam_rel in (1e-3, 3e-3, 1e-2, 3e-2):
    out = solve(lam_rel); cb, ch = out['base'][0], out['half'][0]
    dB = np.interp(uu, nodes, ch) - np.interp(uu, nodes, cb); da = dB / (b * Ac(uu))
    verdict[lam_rel] = (np.abs(dB).max(), np.abs(da).max())
    print(f"\nlambda_rel {lam_rel:g}: residual rms base {out['base'][1]:.1e}, half {out['half'][1]:.1e}"
          f"   (max|DeltaC_L| {np.abs(dL['base']).max():.2e})")
    print(f"{'u':>5} {'B base':>9} {'B dt/2':>9} {'dB':>9} {'a0 base':>9} {'a0 dt/2':>9} {'da0':>9}")
    for u in (0.25, 0.5, 1.0, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 4.9, 5.4):
        Bb, Bh = np.interp(u, nodes, cb), np.interp(u, nodes, ch); A = Ac(u)
        print(f"{u:5.2f} {Bb:+9.4f} {Bh:+9.4f} {Bh-Bb:+9.4f} {Bb/(b*A):+9.4f} {Bh/(b*A):+9.4f} {(Bh-Bb)/(b*A):+9.4f}")
    print(f"max|dB| on [1, 4.9] = {verdict[lam_rel][0]:.4f} (rule <= 0.01);  max|da0| = {verdict[lam_rel][1]:.4f} (rule <= 0.01)"
          f"  -> {'PASS' if max(verdict[lam_rel]) <= 0.01 else 'FAIL'}")
np.savez(f'{HERE}/pitch_dtcheck_re1000.npz', nodes=nodes, ts=ts, dL_base=dL['base'], dL_half=dL['half'],
         B_base=solve(3e-2)['base'][0], B_half=solve(3e-2)['half'][0])
