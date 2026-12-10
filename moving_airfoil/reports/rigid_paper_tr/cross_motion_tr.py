#!/usr/bin/env python3
"""[rigid_paper_tr copy, 2026-12-10: + Taha & Rezaei (2019) linearised rows, + held-out P4 quarter-chord column]
Cross-motion test of model STRUCTURES (paper Table: train on one class of motion, predict the others), 2026-12-10.

All models share the added mass m dw0/dt and the form C_L = m w0' + 2pi [Kv * w0' + Kth * theta''] (mid-chord reference).
They differ only in how Kth is tied to Kv, and in which records fix the kernels:
  two kernels        Kv from the plunge ramps/rate steps (paper), Kth from the pitch rate step P3 only (u <= 1)
  3/4 rule, plunge   Kth = (b/2) K,  K = Kv from plunge                     (= the pre-registered prediction's structure)
  3/4 rule, pitch    Kth = (b/2) K,  K deconvolved from P1 alone
  3/4 rule, joint    Kth = (b/2) K,  K deconvolved from 4 plunge ramps + P1 together (best single-kernel compromise)
  best constant a0   Kth = a0 b Kv,  Kv from plunge, a0 least-squares on P1 (a viscous rule with another reference point)
Any model with a single transfer function on the 3/4-chord downwash (Brunton & Rowley 2013, eq. 7; their ERA realisations
included) belongs to the 3/4-rule class, so these rows bound that class from below on these data.
Tests: plunge ramp T_p = 0.5 (never fitted), P1 mid-chord pitch ramp, P3 mid-chord pitch rate step.
Metric: max |C_L,model - C_L,CFD| over the window / max |C_L,CFD| over the window.
Run: cd moving_airfoil && PYTHONPATH=analysis nice python3 reports/rigid_paper_tr/cross_motion_tr.py
"""
import os; os.environ.setdefault("OMP_NUM_THREADS", "2"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import glob, math, numpy as np
from scipy.signal import fftconvolve
import plunge_data as pd
from plunge_data import raw, ROOT
AN = os.path.join(ROOT, 'analysis'); HERE = os.path.dirname(os.path.abspath(__file__))
b = 0.5; DT = 2.5e-4; TF = 10.0; g = np.arange(0, TF + DT / 2, DT); N = len(g)
def S(x): x = np.clip(x, 0, 1); return x**3 * (6 * x * x - 15 * x + 10)
def S1(x): return np.where((x > 0) & (x < 1), 30 * x**2 * (1 - x)**2, 0.0)
def S2(x): return np.where((x > 0) & (x < 1), 60 * x * (1 - x) * (1 - 2 * x), 0.0)
def med21(x): return np.median(np.lib.stride_tricks.sliding_window_view(np.pad(x, 10, mode='edge'), 21), axis=1)
conv = lambda K, f: fftconvolve(f, K)[:N] * DT

# ---------------- measured kernels on the grid (as empirical_C.py / make_figs.py)
f = np.load(os.path.join(AN, 'deconv', 'fit.npz')); rs = np.load(os.path.join(AN, 'pitch_B_P3.npz'))
m = float(f['m']); Ac = np.interp(g, f['nodes'], f['Ac'])
Ar = med21(rs['A_rs']); sel = (rs['u'] >= 0.005) & (rs['u'] <= 0.1); mm = (g >= 0.005) & (g <= 0.1)
Ac[mm] = np.interp(g[mm], rs['u'][sel], Ar[sel]); Kv = Ac / (2 * np.pi)
uP3 = rs['u'].max(); Kth_P3 = np.where(g <= uP3, np.interp(g, rs['u'], rs['B'], left=rs['B'][rs['u'] >= 0.005][0]), np.nan) / (2 * np.pi)

# ---------------- records: (CFD C_L on grid, w0', theta'', window)
def load_moving(case):
    fs = sorted(glob.glob(f'{ROOT}/{case}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda q: float(q.split('/')[-2]))
    a = np.vstack([np.loadtxt(q)[(0 if k == 0 else 1):, :4] for k, q in enumerate(fs)])
    a = a[np.argsort(a[:, 0], kind='stable')]; _, i = np.unique(a[::-1, 0], return_index=True); a = a[::-1][i]
    return a[:, 0], a[:, 3]
V = math.tan(math.radians(0.5)); thf = math.radians(0.5); REC = {}
for Tp in (0.05, 0.1, 0.2, 0.5, 1.0):
    if Tp not in pd.RUNS: continue
    gg, L = pd.lift(pd.RUNS[Tp], Tp); x = (g - 0.1) / Tp
    REC[f'plunge Tp={Tp:g}'] = dict(y=np.interp(g, gg, L), w=V * S1(x) / Tp, a=0 * g, win=g <= TF)
tp, cp = load_moving('pitch/pitch_mid_da0.5_Tp1'); x = g - 0.1
REC['P1'] = dict(y=np.interp(g, tp, cp), w=thf * S1(x), a=thf * S2(x), win=g <= TF)
t3, _, c3 = raw('pitch/pitch_mid_rs_da0.5_tau0.01/postProcessing'); tau, Tr, th0 = 0.01, 0.5, math.radians(0.5) / 0.5
x1, x2 = (g - 0.1) / tau, (g - 0.1 - Tr) / tau
REC['P3'] = dict(y=np.interp(g, t3, c3), w=th0 * (S(x1) - S(x2)), a=th0 * (S1(x1) - S1(x2)) / tau, win=g <= 0.6)
tq, cq = load_moving('pitch/pitch_qc_da0.5_Tp1'); x = g - 0.1     # P4: quarter-chord pivot, held out (blind test)
REC['P4'] = dict(y=np.interp(g, tq, cq), w=thf * S1(x) + (0.5 - 0.25) * thf * S2(x), a=thf * S2(x), win=g <= 5.0)
print('records:', list(REC), f' m = {m:.4f}')

MASS = {}   # name -> (added mass on w0', impulsive coefficient on theta'')  (default: measured m, 0)
def predict(r, kv, kth, name=None):
    R = REC[r]; mw, ma = MASS.get(name, (m, 0.0))
    return mw * R['w'] + ma * R['a'] + 2 * np.pi * (conv(kv, R['w']) + conv(np.nan_to_num(kth), R['a']))
def err(r, yhat, win=None):
    R = REC[r]; w = R['win'] if win is None else win
    return np.abs(yhat - R['y'])[w].max() / np.abs(R['y'][w]).max()

# ---------------- fit a single 3/4-rule kernel K by regularised least squares (hat basis, log-age curvature penalty)
nodes = np.r_[0, np.geomspace(2e-3, TF, 90)]
def hats():
    H = np.zeros((len(nodes), N))
    for j in range(len(nodes)):
        lo = nodes[j - 1] if j else nodes[0]; hi = nodes[j + 1] if j + 1 < len(nodes) else nodes[j]
        h = np.zeros(N)
        if j: s_ = (g >= lo) & (g <= nodes[j]); h[s_] = (g[s_] - lo) / (nodes[j] - lo)
        if j + 1 < len(nodes): s_ = (g >= nodes[j]) & (g <= hi); h[s_] = (hi - g[s_]) / (hi - nodes[j])
        else: h[g >= nodes[j]] = 1.0                      # last node held constant beyond TF
        if j == 0: h[0] = 1.0
        H[j] = h
    return H
H = hats()
def design(r):   # columns: lift from each hat as the 3/4-rule kernel; rhs: CFD minus added mass
    R = REC[r]; inp = R['w'] + b / 2 * R['a']
    G = np.column_stack([2 * np.pi * conv(H[j], inp) for j in range(len(nodes))])
    return G[R['win']][::4], (R['y'] - m * R['w'])[R['win']][::4]
xi = np.log(nodes + 0.01); D = np.zeros((len(nodes) - 2, len(nodes)))
for i in range(1, len(nodes) - 1):
    h1, h2 = xi[i] - xi[i - 1], xi[i + 1] - xi[i]
    D[i - 1, i - 1:i + 2] = np.array([2 / (h1 * (h1 + h2)), -2 / (h1 * h2), 2 / (h2 * (h1 + h2))]) * math.sqrt((h1 + h2) / 2)
DES = {}
def fit(records, tag, wt=None, pick='parsimony'):
    Gs, ys = zip(*[DES.setdefault(r, design(r)) for r in records])
    sc = [(wt or {}).get(r, 1.0) / np.abs(y).max() for r, y in zip(records, ys)]   # each record weighted by its own peak
    G = np.vstack([G_ * s for G_, s in zip(Gs, sc)]); y = np.concatenate([y_ * s for y_, s in zip(ys, sc)])
    nG = np.linalg.norm(G, 2); best = None; out = []
    for lam in 10.0 ** np.arange(-8, -1.5, 0.5):
        A = np.vstack([G, math.sqrt(lam) * nG * D]); c = np.linalg.lstsq(A, np.r_[y, np.zeros(len(D))], rcond=None)[0]
        out.append((lam, np.sqrt(np.mean((G @ c - y)**2)), c))
    rmin = min(o[1] for o in out)
    lam, rms, c = min(out, key=lambda o: o[1]) if pick == 'min' else [o for o in out if o[1] <= 1.1 * rmin][-1]
    print(f"fit {tag}: lambda {lam:.1e}, scaled train rms {rms:.2e}")
    return H.T @ c

# ---------------- the five models
MOD = {}
MOD['two kernels (K_v plunge, K_theta P3)'] = (Kv, Kth_P3)
MOD['3/4 rule, K from plunge'] = (Kv, b / 2 * Kv)
Kp = fit(['P1'], 'pitch'); MOD['3/4 rule, K fitted to pitch (P1)'] = (Kp, b / 2 * Kp)
ramps = [r for r in REC if r.startswith('plunge') and r != 'plunge Tp=0.5']
Kj = fit(ramps + ['P1'], 'joint', wt={'P1': math.sqrt(len(ramps))})   # pick='min' (least smoothing): P1 11.6 %, P3 92 %, i.e. no better   # the two motion classes weighted equally
for r in ramps + ['P1']: print(f'   joint fit, training error on {r}: {100*err(r, predict(r, Kj, b/2*Kj)):.2f}%'); MOD['3/4 rule, K fitted jointly (4 ramps + P1)'] = (Kj, b / 2 * Kj)
gP1 = REC['P1']; base = predict('P1', Kv, 0 * Kv); unit = 2 * np.pi * conv(b * Kv, gP1['a'])
a0 = float(np.sum((gP1['y'] - base) * unit) / np.sum(unit * unit))
MOD[f'constant a0 = {a0:.3f}, fitted to P1'] = (Kv, a0 * b * Kv)
# ---- Taha & Rezaei (2019), linearised (analysis/taha_rezaei_compare.py): regular kernels + delta parts
#  K_v = ... - b kappa delta  -> added mass pi b (1 - 2 kappa);  K_theta = (b/2) K_v - (3b/2) kappa phi -> theta'' impulse -pi b^2 kappa
TR = np.load(os.path.join(AN, 'taha_rezaei_compare.npz')); uT = TR['u']
P1h = np.load(os.path.join(AN, 'pitch_B_P1h.npz'))
def trk(kap):
    import wagner_exact as we
    du_ = uT[1] - uT[0]; phi = TR['phi']; w_ = np.gradient(phi, du_); w_[0] = w_[1]
    wphi = np.convolve(w_, phi)[:len(uT)] * du_
    kv = phi - kap * (0.5 * phi + wphi) - 2 * b * kap * w_; kt = b / 2 * kv - 1.5 * b * kap * phi
    return np.interp(g, uT, kv), np.interp(g, uT, kt)
kS, kTR = float(TR['kS']), float(TR['kTR']); kD = 0.1345
for lab, kap in ((f'T&R, kappa = {kTR:.3f} (their R = 500 value)', kTR), (f'T&R, kappa = {kS:.3f} (fitted to static slope)', kS),
                 (f'T&R, kappa = {kD:.4f} (fitted to D shape)', kD)):
    MOD[lab] = trk(kap); MASS[lab] = (math.pi * b * (1 - 2 * kap), -math.pi * b * b * kap)
for lab, kap in ((f'T&R circ. only, kappa = {kS:.3f}, measured m', kS), (f'T&R circ. only, kappa = {kD:.4f}, measured m', kD)):
    MOD[lab] = trk(kap)                              # regular kernels only; impulsive terms replaced by the measured added mass
# two-kernel model with the dt-checked tail of K_theta (P1-h deconvolution) for the long P4 record (as predict_P4.py)
Kth_full = np.where(g <= 1.0, np.nan_to_num(Kth_P3), np.interp(g, P1h['nodes'], P1h['B_half']) / (2 * np.pi))
TRAIN = {'two kernels (K_v plunge, K_theta P3)': ['P3'] + ramps, '3/4 rule, K from plunge': ramps,
         '3/4 rule, K fitted to pitch (P1)': ['P1'], '3/4 rule, K fitted jointly (4 ramps + P1)': ramps + ['P1'],
         f'constant a0 = {a0:.3f}, fitted to P1': ramps + ['P1']}
for k_ in MOD:
    if k_.startswith('T&R'): TRAIN[k_] = (ramps if 'static' in k_ else (['P1'] if 'D shape' in k_ else []))
w11 = g <= 1.1
cols = [('plunge Tp=0.5', None, 'plunge T_p=0.5'), ('P1', w11, 'P1, t<=1.1'), ('P1', None, 'P1, t<=10'), ('P3', None, 'P3, t<=0.6'), ('P4', None, 'P4, t<=5')]
print(f"\n{'model':45s}" + ''.join(f"{c[2]:>16s}" for c in cols))
rows = []
for name, (kv, kth) in MOD.items():
    cells = []
    for r, win, lab in cols:
        if name.startswith('two kernels') and r == 'P1' and win is None: cells.append('needs u>1'); continue
        kth_ = Kth_full if (name.startswith('two kernels') and r == 'P4') else kth
        e = err(r, predict(r, kv, kth_, name), win); cells.append(f"{100*e:.2f}%" + (' (train)' if r in TRAIN[name] else ''))
    rows.append((name, cells)); print(f"{name:45s}" + ''.join(f"{c:>16s}" for c in cells))
np.savez(os.path.join(HERE, 'cross_motion_tr.npz'), g=g, Kp=Kp, Kj=Kj, a0=a0)
