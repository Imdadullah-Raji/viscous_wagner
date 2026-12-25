#!/usr/bin/env python3
"""Mid-chord moment kernels from the existing plunge and mid-chord pitch runs (2026-12-24).

Model (moment about MID-CHORD, nose-up positive, C_m = M / (1/2 rho U^2 c^2)), same inputs as the lift model:
    C_m(t) = m_M (c/U^2) w0'(t) + (1/U) int M_h(u) w0'(t') dt'  +  n_M (c^2/U^2) theta''(t) + (c/U) int M_th(u) theta''(t') dt'
    u = U (t - t') / c,   w0 = U theta + h' + (c/2 - x_p) theta'   (mid-chord normal velocity)
Inviscid (Theodorsen, a = 0): m_M = 0, M_h = (pi/2) Phi(2u) = Wagner/4, n_M = -pi/64, M_th = -(pi/8) [1 - Phi(2u)].
Recipe = the lift recipe of kernels_final_re1000.py / deconv5_re1000.py, with C_m in place of C_L:
  M_h : five-ramp deconvolution (m_M free; same nodes, rows, weights, penalty, LOO lambda rule, HR0.5 held out),
        with the HS0.01 rate-step reading spliced in on [0.005, 0.1] (Re 100, 200: HS0.005 on [0.005, 0.025], HS0.01 to 0.15).
  M_th, u <= 1 : PS0.01-x50 minus its plunge twin HS0.01, recursion over the step-down; n_M from the switch-on impulse.
  M_th, u > 1  : joint deconvolution of PR1-x50 - HR1 (and PR0.5-x50 - HR0.5 where it exists), M_th fixed on u <= 1,
        n_M theta'' subtracted; lambda by leave-one-ramp-out (Re 500: one ramp, lam_rel 3e-2 as for B).
  Held-out checks: PR1-x25 (quarter-chord ramp, moment about mid-chord) and PK2-x50 (mid-chord sinusoid k = 2).
Run: cd analysis/moment && python3 moment_kernels.py 1000      -> re1000/{kernels_M.npz, report.txt, figs}
"""
import math, os, sys, numpy as np
from scipy.signal import fftconvolve
import momdata as D
sys.path.insert(0, os.path.join(D.MA, 'analysis')); import wagner_exact as we

RE = int(sys.argv[1]); RUN = D.RUNS[RE]
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, f're{RE}'); os.makedirs(OUT, exist_ok=True)
rep = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); rep.append(s)
DA, V, T0, TR = D.DA, D.V, D.T0, D.TR
thd0, vd0 = DA / TR, V / TR
med = lambda y, k=10: np.median(np.lib.stride_tricks.sliding_window_view(np.pad(y, k, mode='edge'), 2 * k + 1), axis=1)
phi = lambda x: np.array([float(we.phi(2 * v)) for v in np.atleast_1d(x)])
P(f"Re {RE}: mid-chord moment kernels (nose-up positive).  Inviscid: m_M = 0, n_M = -pi/64 = {-math.pi/64:.4f},"
  f" M_h(0+) = pi/4 = {math.pi/4:.4f} -> pi/2, M_th(0+) = -pi/16 = {-math.pi/16:.4f} -> 0")

# ======================================================================= 1. plunge rate steps
P("\n== 1. plunge rate steps: M_h reading = (dC_m/dt)/vdot0 (21-sample median);  lift reading A_c alongside")
rdM, rdL, jumpM = {}, {}, {}
for tau, case in sorted(RUN['HS'].items()):
    t, cm, cl = D.plunge_rs(case, tau); u = t - T0 - tau / 2
    rdM[tau] = (u, med(np.gradient(cm, t) / vd0)); rdL[tau] = (u, med(np.gradient(cl, t) / vd0))
    a, b = T0 - 0.005, T0 + tau + 0.002
    jumpM[tau] = (np.interp(b, t, cm) - np.interp(a, t, cm)) / vd0
    P(f"  HS{tau:g} ({case}): to t {t[-1]:.3f};  pre-motion max|C_m| {np.abs(cm[t < T0]).max():.1e};"
      f"  C_m jump over the rise / vdot0 = {jumpM[tau]:+.4f}  (contains m_M + int M_h over ~tau)")
P(f"{'u':>7} " + ' '.join(f'{"M_h HS"+format(k,"g"):>11}' for k in rdM) + '   ' + ' '.join(f'{"A_c HS"+format(k,"g"):>11}' for k in rdL)
  + f"  {'x_cp(HS.01)':>11}")
for U in (0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.3, 0.45):
    mh = [np.interp(U, *rdM[k]) for k in rdM]; al = [np.interp(U, *rdL[k]) for k in rdL]
    P(f"{U:7.4f} " + ' '.join(f'{x:11.4f}' for x in mh) + '   ' + ' '.join(f'{x:11.4f}' for x in al)
      + f"  {0.5 - np.interp(U, *rdM[0.01]) / np.interp(U, *rdL[0.01]):11.4f}")

# ======================================================================= 2. plunge ramps: deconvolution (deconv5 recipe)
P("\n== 2. five-ramp deconvolution of C_m (recipe of deconv5_re1000.py; m_M free)")
NODES = np.r_[np.arange(0, 0.2, 0.0025), 0.2 * 1.03 ** np.arange(0, 400)]; NODES = np.r_[NODES[NODES < 39.9], 39.9]
TROW = np.round(np.r_[np.arange(0, 2.5, 5e-4), np.arange(2.5, 10, 5e-3), np.arange(10, 40 + 1e-9, 0.05)], 9)
WROW = np.sqrt(np.gradient(TROW)); Q = 2000
def xdot(t, Tp):
    x = np.clip((t - T0) / Tp, 0, 1); return V * 30 * x**2 * (1 - x)**2 / Tp
def design(Tp):
    tau = T0 + Tp * (np.arange(Q) + 0.5) / Q; w = xdot(tau, Tp) * Tp / Q
    u = TROW[:, None] - tau[None, :]; ok = u >= 0; u = np.minimum(u, NODES[-1])
    j = np.clip(np.searchsorted(NODES, u, 'right') - 1, 0, len(NODES) - 2)
    f = (u - NODES[j]) / (NODES[j + 1] - NODES[j])
    ww = np.where(ok, w[None, :], 0.0); row = np.broadcast_to(np.arange(len(TROW))[:, None], u.shape)
    n = len(NODES); Mx = np.zeros(len(TROW) * n)
    np.add.at(Mx, (row * n + j).ravel(), (ww * (1 - f)).ravel()); np.add.at(Mx, (row * n + j + 1).ravel(), (ww * f).ravel())
    return np.column_stack([xdot(TROW, Tp), Mx.reshape(len(TROW), n)])
def penalty():
    x = np.log(NODES + 0.01); n = len(NODES); Dm = np.zeros((n - 2, n + 1))
    for i in range(n - 2):
        h0, h1 = x[i + 1] - x[i], x[i + 2] - x[i + 1]
        Dm[i, 1 + i:4 + i] = np.array([2 / (h0 * (h0 + h1)), -2 / (h0 * h1), 2 / (h1 * (h0 + h1))]) * math.sqrt((h0 + h1) / 2)
    return Dm
ALL = sorted(RUN['HR']); TRAIN = [T for T in ALL if T != 0.5]
G, YM, YL, W = {}, {}, {}, {}
for T in ALL:
    G[T] = design(T); t, cm, cl = D.plunge_ramp(RUN['HR'][T], T)
    YM[T] = np.interp(TROW, t, cm); YL[T] = np.interp(TROW, t, cl)
    gap = np.zeros(len(TROW), bool); dt = np.diff(t)                      # rows inside a hole of the force record get weight 0
    for i in np.nonzero(dt > 0.01)[0]: gap |= (TROW > t[i]) & (TROW < t[i + 1])
    W[T] = WROW * (~gap)
    P(f"  HR{T:g} ({RUN['HR'][T]}): to t {t[-1]:g}; rows dropped (hole in the record): {gap.sum()}"
      + (f" on t in ({TROW[gap].min():.4f}, {TROW[gap].max():.4f})" if gap.any() else ''))
Dp = penalty()
def fit(Y, runs, lam):
    A = np.vstack([W[T][:, None] * G[T] for T in runs] + [math.sqrt(lam) * Dp])
    b = np.concatenate([W[T] * Y[T] for T in runs] + [np.zeros(len(Dp))]); return np.linalg.lstsq(A, b, rcond=None)[0]
def err(Y, T, c):
    r = W[T] * (G[T] @ c - Y[T]); return math.sqrt((r @ r) / ((W[T] * Y[T]) @ (W[T] * Y[T])))
def choose(Y, label):
    loo = []
    for lam in 10.0 ** np.arange(-14, -1.9, 0.5):
        e = [err(Y, T, fit(Y, [U for U in TRAIN if U != T], lam)) for T in TRAIN]; loo.append((lam, np.mean(e)))
    emin = min(e for _, e in loo); lc = max(l for l, e in loo if e <= 1.1 * emin)
    P(f"  {label}: LOO minimum {emin:.3e} at lambda {min(loo, key=lambda p: p[1])[0]:.1e}; chosen {lc:.1e}")
    return lc, loo
LAM_M, looM = choose(YM, 'C_m')
c4 = fit(YM, TRAIN, LAM_M)
P(f"  held-out HR0.5 from the other four: rel rms {err(YM, 0.5, c4):.2e}")
cM = fit(YM, ALL, LAM_M); mM, Mh_dc = cM[0], cM[1:]
P(f"  FINAL (all five): rel rms per run " + '  '.join(f"HR{T:g} {err(YM, T, cM):.2e}" for T in ALL))
P(f"  m_M = {mM:+.4f}  (inviscid 0);   M_h(39.9) = {Mh_dc[-1]:.4f}")
# lift with the same loader, as a check against the campaign A_c
LAM_L, _ = choose(YL, 'C_L (check)'); cL = fit(YL, ALL, LAM_L); mL, Ac_dc = cL[0], cL[1:]
P(f"  lift check: m = {mL:.4f}, A_c(39.9) = {Ac_dc[-1]:.4f}")
fam = {k: (cM if k == 1 else fit(YM, ALL, LAM_M * k)) for k in (1e-2, 1e-1, 1, 10, 1e2, 1e3)}
UU0 = (0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 39.9)
P("  lambda sensitivity of the C_m fit:   lambda    m_M     " + ' '.join(f'M({u:g})'.rjust(8) for u in UU0))
for k, ck in fam.items():
    P(f"                                   {LAM_M*k:8.1e} {ck[0]:+.4f}  " + ' '.join(f'{np.interp(u, NODES, ck[1:]):8.4f}' for u in UU0)
      + ('   <- chosen' if k == 1 else ''))

# ======================================================================= 3. pitch rate step: M_th(u <= 1), n_M
P("\n== 3. mid-chord pitch rate step PS0.01-x50 minus twin HS0.01")
TAU = 0.01
tp, cmp_, clp = D.pitch_mid(RUN['PS'])
if RE in (100, 200, 300, 400):   # mover-off switch at t = 0.65: replace (0.65, 0.70] by the mover-ON continuation (as pitch_B_rs_re{RE}.py)
    _mc = 'PS0.01-x50-monchk' if RE in (100, 200) else 'results_B/PS0.01-x50-monchk'   # Re 300/400: run on $HOST_B
    a = np.loadtxt(f'{D.MA}/re{RE}/{_mc}/postProcessing/forceCoeffs/0.65/forceCoeffs.dat', comments='#')
    assert a[-1, 0] >= 0.70 - 1e-9, f're{RE} PS0.01-x50-monchk unfinished'
    w_ = (tp > 0.65 + 1e-9) & (tp <= 0.70 + 1e-9)
    off = cmp_[w_].copy(); cmp_ = cmp_.copy(); cmp_[w_] = np.interp(tp[w_], a[:, 0], 0.5 * a[:, 3] - a[:, 1])
    P(f"  Re {RE} mover-on splice (0.65, 0.70]: max|off - on| in C_m {np.abs(off - cmp_[w_]).max():.2e}")
tt, cmt, _ = D.plunge_rs(RUN['HS'][0.01], 0.01)
g = tp; dM = cmp_ - np.interp(g, tt, cmt); u = g - T0 - TAU / 2
P(f"  pre-motion max|DeltaC_m| {np.abs(dM[g < T0]).max():.2e}")
i65 = np.searchsorted(g, 0.65); d2 = np.abs(np.diff(dM, 2))
P(f"  mover-off switch t = 0.65: max|2nd diff| there {d2[i65-5:i65+5].max():.2e}, median on [0.62, 1.1] "
  f"{np.median(d2[(g[1:-1] > 0.62) & (g[1:-1] < 1.1)]):.2e}")
Mraw = dM / thd0; k = u - TR >= u[0]; Mth = Mraw.copy()
for _ in range(3):
    Mn = Mraw.copy(); Mn[k] = Mraw[k] + np.interp(u[k] - TR, u, Mth); Mth = Mn
# n_M: integral of the reading across the switch-on, minus the memory part (linear extrapolation of the reading)
lo, hi = -TAU / 2 - 0.004, TAU / 2 + 0.004
fitw = (u > hi) & (u < hi + 0.02); pl = np.polyfit(u[fitw], Mraw[fitw], 1)
Pu = np.clip((u + TAU / 2) / TAU, 0, 1); Pu = Pu**3 * (6 * Pu**2 - 15 * Pu + 10)            # theta' / thetadot0
win = (u >= lo) & (u <= hi)
nM = np.trapz(Mraw[win], u[win]) - np.trapz((np.polyval(pl, np.maximum(u[win], 0)) * Pu[win]), u[win])
P(f"  n_M (switch-on impulse of DeltaC_m / thetadot0 minus memory part) = {nM:+.4f}   (inviscid -pi/64 = {-math.pi/64:+.4f})")
# the step-down at u = Tr carries the (negative) n_M impulse; the recursion cancels it only up to the sampling of a
# 0.01-wide pulse (at Re 100 the early viscous part of it spreads further) -> bridge |u - Tr| < 0.02 linearly
bw = np.abs(u - TR) < 0.02; spike = np.abs(Mth[bw] - np.interp(u[bw], u[~bw], Mth[~bw])).max()
Mth = Mth.copy(); Mth[bw] = np.interp(u[bw], u[~bw], Mth[~bw])
P(f"  step-down window |u - Tr| < 0.02 bridged linearly (largest departure removed {spike:.2e})")
m_ = (u > 0.51) & (u < 0.62); dd = np.abs(np.diff(Mth[m_]))
P(f"  after the bridge: max |step| of M_th on u in (0.51, 0.62) {dd.max():.2e} at u {u[m_][np.argmax(dd)]:.4f} (median {np.median(dd):.1e})")
if RE == 1000:     # mover-off switch at t = 0.65 (u = 0.545): decaying transient, no mover-on check run exists -> bridge to t = 0.70
    sw = (u > 0.5445) & (u < 0.5955); Mth[sw] = np.interp(u[sw], u[~sw], Mth[~sw])
    m_ = (u > 0.51) & (u < 0.62); dd = np.abs(np.diff(Mth[m_]))
    P(f"  Re 1000 mover-off transient bridged on u in (0.545, 0.595]; max |step| now {dd.max():.2e} at u {u[m_][np.argmax(dd)]:.4f}")
selr = u >= 0.005; uMth, Mth_rs = u[selr], Mth[selr]
# same for the plunge moment feedthrough, from HS0.005 / HS0.01 / HS0.02
for tau, case in sorted(RUN['HS'].items()):
    t_, cm_, _ = D.plunge_rs(case, tau); u_ = t_ - T0 - tau / 2; r_ = np.gradient(cm_, t_) / vd0
    lo_, hi_ = -tau / 2 - 0.004, tau / 2 + 0.004; fw = (u_ > hi_) & (u_ < hi_ + 0.02); p_ = np.polyfit(u_[fw], r_[fw], 1)
    Pu_ = np.clip((u_ + tau / 2) / tau, 0, 1); Pu_ = Pu_**3 * (6 * Pu_**2 - 15 * Pu_ + 10); wn = (u_ >= lo_) & (u_ <= hi_)
    P(f"  m_M from HS{tau:g} switch-on: {np.trapz(r_[wn], u_[wn]) - np.trapz(np.polyval(p_, np.maximum(u_[wn], 0)) * Pu_[wn], u_[wn]):+.4f}")

# ======================================================================= 4. pitch ramps: M_th tail
P("\n== 4. M_th tail from the mid-chord pitch ramps minus their twins")
U1 = 0.97     # rate-step M_th used to 0.97: its last 0.03 carries the bridged step-down window via the recursion
Mfix = lambda x: np.where(x <= U1, np.interp(x, uMth, Mth_rs, left=Mth_rs[0]) * (x > 0), 0.0)
nodes = np.r_[U1, np.geomspace(1.1, 39.9, 34)]
def hat(x, j):
    e = np.zeros(len(nodes)); e[j] = 1; return np.interp(x, nodes, e, left=0.0, right=e[-1])
sysP = {}; ds = 2.5e-4
for Tp, case in sorted(RUN['PR'].items()):
    tq, cq, _ = D.pitch_mid(case); tw, cw, _ = D.plunge_ramp(RUN['HR'][Tp], Tp)
    ts = np.round(np.arange(0.15, min(tq[-1], tw[-1], 40) - 1e-9, 0.01), 9)
    s = np.arange(T0, T0 + Tp + ds / 2, ds); x = (s - T0) / Tp
    thdd = lambda tt_: DA * 60 * np.clip((tt_ - T0) / Tp, 0, 1) * (1 - np.clip((tt_ - T0) / Tp, 0, 1)) * (1 - 2 * np.clip((tt_ - T0) / Tp, 0, 1)) / Tp**2
    y = np.interp(ts, tq, cq) - np.interp(ts, tw, cw) - nM * thdd(ts)
    w = DA * 60 * x * (1 - x) * (1 - 2 * x) / Tp**2 * ds; w[[0, -1]] *= 0.5
    age = ts[:, None] - s[None, :]; y0 = Mfix(age) @ w
    Gm = np.column_stack([np.where(age > U1, hat(age, jj), 0.0) @ w for jj in range(len(nodes))])
    m15 = ts <= 1.0 + T0 + 1e-9
    P(f"  PR{Tp:g}-x50 ({case}) minus HR{Tp:g}: {len(ts)} rows to t {ts[-1]:.2f}; max|DeltaC_m| {np.abs(y).max():.3e};"
      f"  zero-fit check t <= {T0+U1:.2f} (rate-step M_th only): max|res| {np.abs(y - y0)[m15].max():.2e}")
    sysP[Tp] = dict(ts=ts, y=y, y0=y0, G=Gm)
D2 = np.diff(np.eye(len(nodes)), 2, axis=0); M1 = float(Mfix(np.array(U1)))
def fitP(names, lr):
    Gm = np.vstack([sysP[n]['G'] for n in names]); r = np.concatenate([sysP[n]['y'] - sysP[n]['y0'] for n in names])
    lam = lr * np.linalg.norm(Gm); C = np.zeros((1, len(nodes))); C[0, 0] = 1e3
    return np.linalg.lstsq(np.vstack([Gm, lam * D2, C]), np.r_[r, np.zeros(len(D2)), 1e3 * M1], rcond=None)[0]
errP = lambda n, c: sysP[n]['G'] @ c + sysP[n]['y0'] - sysP[n]['y']
if len(sysP) == 2:
    LR = [1e-5, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1]; loo = []
    for lr in LR:
        e = [errP(0.5, fitP([1.0], lr)), errP(1.0, fitP([0.5], lr))]; loo.append(math.sqrt(np.mean(np.r_[e[0], e[1]]**2)))
        P(f"  lam_rel {lr:7.0e}: held-out rms {loo[-1]:.3e}")
    loo = np.array(loo); lr_ch = max(l for l, o in zip(LR, loo <= 1.1 * loo.min()) if o)
else:
    lr_ch = 3e-2
P(f"  chosen lam_rel = {lr_ch:g}")
cP = fitP(list(sysP), lr_ch)
for n in sysP:
    e = errP(n, cP); P(f"  joint fit residual PR{n:g}: rms {np.sqrt(np.mean(e**2)):.2e}, max {np.abs(e).max():.2e}")

# ======================================================================= 5. assemble, compare
du = 2.5e-4; UU = np.arange(0, 39.9 + du / 2, du)
Mh = np.interp(UU, NODES, Mh_dc)
spl = [(0.005, 0.025, 0.005), (0.025, 0.15, 0.01)] if RE in (100, 200, 300, 400) else [(0.005, 0.1, 0.01)]
for a, b, tau in spl:
    mm = (UU >= a) & (UU <= b); Mh[mm] = np.interp(UU[mm], *rdM[tau])
    P(f"\n  M_h splice HS{tau:g} on [{a}, {b}]: jumps at ends {np.interp(a, *rdM[tau]) - np.interp(a, NODES, Mh_dc):+.4f},"
      f" {np.interp(b, *rdM[tau]) - np.interp(b, NODES, Mh_dc):+.4f}")
Mt = np.where(UU <= U1, np.interp(UU, uMth, Mth_rs, left=Mth_rs[0]), np.interp(UU, nodes, cP))
zK = np.load(os.path.join(D.MA, 'analysis', 'cross_re', 'cross_re_kernels.npz'))
if f'Ac_{RE}' in zK.files: Kh = np.interp(UU, zK['U'], zK[f'Ac_{RE}']); Kt = np.interp(UU, zK['U'], zK[f'B_{RE}'])
else:   # Re not yet in the cross-Re set: same kernels from re{RE}/analysis/kernels_final (identical to cross_re for Re 100)
    zf = np.load(os.path.join(D.MA, f're{RE}', 'analysis', 'kernels_final', 'kernels.npz'))
    Kh = np.interp(UU, zf['u'], zf['Ac']); Kt = np.interp(UU, zf['u'], zf['B'])
np.savez(os.path.join(OUT, 'kernels_M.npz'), u=UU, Mh=Mh, Mth=Mt, mM=mM, nM=nM, Kh=Kh, Kth=Kt, nodes=NODES, cM=cM,
         lam_M=LAM_M, pnodes=nodes, cP=cP, lr=lr_ch, uMth=uMth, Mth_rs=Mth_rs)
P(f"\n== 5. kernels (campaign K_h, K_th from cross_re_kernels.npz):  m_M = {mM:+.4f}, n_M = {nM:+.4f}")
P(f"{'u':>6} {'M_h':>8} {'M_h,inv':>8} {'K_h':>8} {'x_cp,h':>7} | {'M_th':>8} {'M_th,inv':>8} {'K_th':>8} {'M_th/K_th':>9}")
for U in (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 39.9):
    i = int(round(U / du)); ph = phi(U)[0]
    P(f"{U:6.3f} {Mh[i]:8.4f} {math.pi/2*ph:8.4f} {Kh[i]:8.4f} {0.5 - Mh[i]/Kh[i]:7.4f} | {Mt[i]:+8.4f} {-math.pi/8*(1-ph):+8.4f} {Kt[i]:+8.4f} {Mt[i]/Kt[i]:+9.3f}")

# ======================================================================= 6. held-out runs: PR1-x25, PK2-x50 (moment about mid-chord)
if 'PQ' not in RUN:
    P("\n== 6. held-out predictions: none at this Re (no PR1-x25 / PK2-x50 runs)")
    open(os.path.join(OUT, 'report.txt'), 'w').write('\n'.join(rep) + '\n'); print('wrote', OUT); sys.exit(0)
P("\n== 6. held-out predictions of C_m about mid-chord (kernels from sections 2-4 only)")
def predict(t, th, xp):
    """t uniform grid (du), th(t) nose-up; returns C_m prediction"""
    thd = np.gradient(th, t); thdd = np.gradient(thd, t); w0 = th + (0.5 - xp) * thd; w0d = np.gradient(w0, t)
    n = len(t); conv = lambda K, f: fftconvolve(f, K[:n])[:n] * du
    return mM * w0d + conv(Mh, w0d) + nM * thdd + conv(Mt, thdd)
tg = np.arange(0, 5.2 + du / 2, du); E25 = tg <= 5 + 1e-9       # grid past the record end: no one-sided derivatives inside
thR = DA * D.S((tg - T0) / 1.0)
t25, c25, _ = D.pitch_qc(RUN['PQ'], lambda t: DA * D.S((t - T0) / 1.0))
pr25 = predict(tg, thR, 0.25); y25 = np.interp(tg, t25, c25)
pr25n = predict(tg, thR, 0.5)                                        # no pivot shift (plunge part dropped)
pr25, pr25n, y25, tg = pr25[E25], pr25n[E25], y25[E25], tg[E25]; pk = np.abs(y25).max()
P(f"  PR1-x25: CFD peak |C_m| {pk:.4e};  max|pred - CFD| {np.abs(pr25 - y25).max():.3e} = {100*np.abs(pr25 - y25).max()/pk:.2f} % of peak;"
  f"  at t = 5: CFD {y25[-1]:+.4e} pred {pr25[-1]:+.4e};  without the pivot-shift plunge term: max err {100*np.abs(pr25n - y25).max()/pk:.1f} %")
kk = 2.0; w = 2 * kk; T = 2 * np.pi / w; tg2 = np.arange(0, 10.2 + du / 2, du); s_ = tg2 - T0
X = np.clip(s_ / T, 0, 1); thK = np.where(s_ > 0, DA * X**3 * (6 * X**2 - 15 * X + 10) * np.sin(w * s_), 0.0)
tk, ck, _ = D.pitch_mid(RUN['PK']); prk = predict(tg2, thK, 0.5); EK = tg2 <= 10 + 1e-9
tg2, s_, prk = tg2[EK], s_[EK], prk[EK]; yk = np.interp(tg2, tk, ck)
late = tg2 >= T0 + 2 * T
def harm(y):
    m_ = late; A = np.column_stack([np.sin(w * s_[m_]), np.cos(w * s_[m_]), np.ones(m_.sum())]); c = np.linalg.lstsq(A, y[m_], rcond=None)[0]
    return math.hypot(c[0], c[1]), math.degrees(math.atan2(c[1], c[0]))
(aC, pC), (aP, pP) = harm(yk), harm(prk)
P(f"  PK2-x50: first harmonic of C_m (t >= t0 + 2T): CFD |C_m| {aC:.4e} phase {pC:+.1f} deg;  pred {aP:.4e} phase {pP:+.1f} deg;"
  f"  amplitude error {100*(aP/aC-1):+.2f} %, phase error {pP-pC:+.2f} deg;  max|pred-CFD|/peak {100*np.abs(prk-yk).max()/np.abs(yk).max():.2f} %")
# Theodorsen reference for the sinusoid (moment about mid-chord): -pi/64 c^2 thdd/U^2 + (1/4) C(k) 2pi w34/U - pi/8 c thd/U
from scipy.special import hankel2
Ck = hankel2(1, kk) / (hankel2(1, kk) + 1j * hankel2(0, kk)); iw = 1j * w
Mth_hat = -math.pi / 64 * iw**2 + 0.25 * Ck * 2 * math.pi * (1 + 0.25 * iw) - math.pi / 8 * iw
P(f"  Theodorsen (inviscid) |C_m|/theta_A at k = 2: {abs(Mth_hat):.4f}, phase {math.degrees(np.angle(Mth_hat)):+.1f} deg;"
  f"  CFD {aC/DA:.4f}, {pC:+.1f} deg (phase relative to sin)")
np.savez(os.path.join(OUT, 'heldout.npz'), t25=tg, y25=y25, p25=pr25, p25n=pr25n, tk=tg2, yk=yk, pk=prk)
open(os.path.join(OUT, 'report.txt'), 'w').write('\n'.join(rep) + '\n')
print('wrote', OUT)
