#!/usr/bin/env python3
"""Early-time indicial kernel from the RATE-STEP plunges (2026-12-05; PITCHUP_DESIGN.md §13).

Rate-step input:  xdot(t) = (V/Tr)[s((t-t0)/tau) - s((t-t0-Tr)/tau)],  V = tan(dA),  s = smootherstep.
During the hold xdot = xdot0 is constant, the added-mass lift m*xdot0 is a constant, and
    dL/dt = xdot0 * (A_c * bump_tau)(t - t0 - tau/2),
so the slope of the lift IS the kernel, blurred over tau (quick look, part 1).

Part 2 is the proper fit: the five smootherstep ramps (their wind-axis records on TROW, from deconv/fit.npz) and all
completed rate-step runs, stacked, with nodes refined to 5e-4 below u = 0.02, and m either free or FIXED at the
potential-flow added mass of the same mesh (ratestep/added_mass_E800: m_mesh = 1.56727).
Separate from deconvolve.py on purpose: the published kernel (deconv/A.dat) stays reproducible.
Output: analysis/early/ (report.txt, A_early.dat, figures).
"""
import numpy as np, math, os, sys, glob
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from plunge_data import raw, ROOT

DA, T0 = 0.5, 0.1
V = math.tan(math.radians(DA))
M_MESH = 1.56727                      # potential added mass on E800 (2 * 0.783633), pi/2 = 1.570796
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'early'); os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- runs
def ss(X):
    X = np.clip(X, 0, 1); return X**3 * (6*X*X - 15*X + 10)
def F(u, tau):
    X = np.clip(u / tau, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= tau, u - 0.5*tau, tau * X**4 * (X*X - 3*X + 2.5)))
def rs_x(t, da, tau, Tr=0.5):
    v = math.tan(math.radians(da)); return v / Tr * (F(t - T0, tau) - F(t - T0 - Tr, tau))
def rs_xdot(t, da, tau, Tr=0.5):
    v = math.tan(math.radians(da)); return v / Tr * (ss((t - T0) / tau) - ss((t - T0 - Tr) / tau))

# id -> (case dir relative to moving_airfoil, dA, tau, ramp dt)
RS_ALL = {'R20': ('ratestep/rs_da0.5_tau0.02', 0.5, 0.02, 1e-4),
          'R10': ('ratestep/rs_da0.5_tau0.01', 0.5, 0.01, 5e-5),
          'R5': ('ratestep_cfdtest/rs_da0.5_tau0.005', 0.5, 0.005, 2.5e-5),
          'R10L': ('ratestep_cfdtest/rs_da1_tau0.01', 1.0, 0.01, 5e-5),
          'R5dt': ('ratestep_B/rs_da0.5_tau0.005_dtcheck', 0.5, 0.005, 1.25e-5)}
def complete(case):
    p = os.path.join(ROOT, case)
    return os.path.exists(p + '/DONE') or any('COMPLETE' in open(f).read() for f in glob.glob(p + '*.run.log'))
RS = {k: v for k, v in RS_ALL.items() if os.path.isdir(os.path.join(ROOT, v[0], 'postProcessing')) and
      (complete(v[0]) or '--partial' in sys.argv)}

def rs_lift(case, da, tau):
    """wind-axis lift per radian-scaled input: L = (C_L cos th - C_D sin th) cos^2 th, th = atan(x(t))"""
    t, cd, cl = raw(case + '/postProcessing')
    th = np.arctan(rs_x(t, da, tau))
    return t, (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2

rep = []
def say(s=""): print(s); rep.append(s)
say(f"rate-step runs found: {list(RS)}   (m_mesh = {M_MESH}, pi/2 = {math.pi/2:.6f})")

# ---------------------------------------------------------------- part 1: quick look, A_c ~ (dL/dt)/xdot0
fit0 = np.load(os.path.join(HERE, 'deconv', 'fit.npz'))
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
for k, (case, da, tau, dt) in RS.items():
    t, L = rs_lift(case, da, tau); xd0 = math.tan(math.radians(da)) / 0.5
    h = max(dt, tau / 20)                                  # derivative step: >= tau/20, records are 12-digit
    g = np.arange(T0 + tau, T0 + 0.5, h / 4); Lg = np.interp(g, t, L)
    dLdt = (np.interp(g + h, t, L) - np.interp(g - h, t, L)) / (2 * h)
    u = g - T0 - tau / 2
    ax[0].semilogx(u, dLdt / xd0, label=f'{k} (tau {tau}, dA {da})')
    jump = np.interp(T0 + tau, t, L) / xd0              # = m + int_0^tau A_c (approximately; bump-weighted)
    say(f"{k}: L(t0+tau)/xdot0 = {jump:.4f}  (m + early impulse over ~tau);  "
        + "  ".join(f"A^({uu})={np.interp(uu, u, dLdt / xd0):.3f}" for uu in (0.01, 0.02, 0.05, 0.1, 0.2, 0.4) if uu > tau))
ax[0].semilogx(fit0['nodes'], fit0['Ac'], 'k--', lw=1, label='ramp fit (A.dat)')
ax[0].fill_between(fit0['nodes'], np.minimum(fit0['Ac_lo'], fit0['Ac_hi']), np.maximum(fit0['Ac_lo'], fit0['Ac_hi']),
                   color='grey', alpha=0.25, label='ramp fit, lambda x1e-2..1e5')
ax[0].axhline(math.pi, color='C7', lw=0.6, ls=':'); ax[0].set_xlim(1e-3, 0.5); ax[0].set_ylim(0, 6)
ax[0].set_xlabel('u'); ax[0].set_ylabel(r'$\hat A_c(u) = \dot L/\dot x_0$'); ax[0].legend(fontsize=8)
ax[0].set_title('quick look: lift slope during the hold')

# ---------------------------------------------------------------- part 2: stacked fit
NODES = np.r_[np.arange(0, 0.02, 5e-4), np.arange(0.02, 0.2, 0.0025), 0.2 * 1.03 ** np.arange(0, 400)]
NODES = np.r_[NODES[NODES < 39.9], 39.9]; NN = len(NODES)
EPS = float(next((a.split('=')[1] for a in sys.argv if a.startswith('--eps=')), 0.002))

def design(trow, tq, wq, xdot_row):
    """[m, A_c(nodes)] columns; quadrature (tq, wq = xdot(tq) dtq) over the input's support; rows chunked."""
    M = np.zeros((len(trow), NN))
    for a in range(0, len(trow), 400):
        tr = trow[a:a + 400]; u = tr[:, None] - tq[None, :]; ok = u >= 0; u = np.clip(u, 0, NODES[-1])
        j = np.clip(np.searchsorted(NODES, u, 'right') - 1, 0, NN - 2); f = (u - NODES[j]) / (NODES[j + 1] - NODES[j])
        ww = np.where(ok, wq[None, :], 0.0); r = np.broadcast_to(np.arange(len(tr))[:, None], u.shape)
        B = np.zeros(len(tr) * NN)
        np.add.at(B, (r * NN + j).ravel(), (ww * (1 - f)).ravel()); np.add.at(B, (r * NN + j + 1).ravel(), (ww * f).ravel())
        M[a:a + 400] = B.reshape(len(tr), NN)
    return np.column_stack([xdot_row, M])

def midpts(a, b, n):
    e = np.linspace(a, b, n + 1); return 0.5 * (e[1:] + e[:-1]), np.diff(e)

G, Y, W = {}, {}, {}
TROW = fit0['trow']; keep = TROW <= 3.0                    # early kernel: ramps only to t = 3 (late part is settled)
for Tp in (0.05, 0.1, 0.2, 0.5, 1.0):
    tq, dq = midpts(T0, T0 + Tp, 2000); xd = lambda t: V * 30 * np.clip((t-T0)/Tp, 0, 1)**2 * (1-np.clip((t-T0)/Tp, 0, 1))**2 / Tp
    tr = TROW[keep]; G[f'ramp{Tp}'] = design(tr, tq, xd(tq) * dq, xd(tr)); Y[f'ramp{Tp}'] = fit0[f'y_{Tp}'][keep]
    W[f'ramp{Tp}'] = np.sqrt(np.gradient(tr))
print("ramp designs built", file=sys.stderr)
for k, (case, da, tau, dt) in RS.items():
    t, L = rs_lift(case, da, tau); tend = min(t[-1], T0 + 0.5 + tau + 0.5)
    tr = np.arange(0, tend, 1e-4)
    seg = [midpts(T0, T0 + tau, 400), midpts(T0 + tau, T0 + 0.5, int(round((0.5 - tau) / 5e-5))),
           midpts(T0 + 0.5, T0 + 0.5 + tau, 400)]
    tq = np.concatenate([s[0] for s in seg]); dq = np.concatenate([s[1] for s in seg])
    G[k] = design(tr, tq, rs_xdot(tq, da, tau) * dq, rs_xdot(tr, da, tau)); Y[k] = np.interp(tr, t, L)
    W[k] = np.sqrt(np.gradient(tr)) * V / math.tan(math.radians(da))   # sqrt(dt), scaled to the 0.5 deg amplitude
    print(f"{k} design built", file=sys.stderr)

def penalty():
    x = np.log(NODES + EPS); D = np.zeros((NN - 2, NN + 1))
    for i in range(NN - 2):
        h0, h1 = x[i + 1] - x[i], x[i + 2] - x[i + 1]
        D[i, 1 + i:4 + i] = np.array([2 / (h0 * (h0 + h1)), -2 / (h0 * h1), 2 / (h1 * (h0 + h1))]) * math.sqrt((h0 + h1) / 2)
    return D
D = penalty()

def fit(runs, lam, m=None):
    A = np.vstack([W[r][:, None] * G[r] for r in runs] + [math.sqrt(lam) * D])
    b = np.concatenate([W[r] * Y[r] for r in runs] + [np.zeros(len(D))])
    if m is None: return np.linalg.lstsq(A, b, rcond=None)[0]
    c = np.linalg.lstsq(A[:, 1:], b - m * A[:, 0], rcond=None)[0]; return np.r_[m, c]

def err(r, c):
    e = W[r] * (G[r] @ c - Y[r]); return math.sqrt((e @ e) / ((W[r] * Y[r]) @ (W[r] * Y[r])))
def impulse(c, u0):
    uu = np.linspace(0, u0, 4001); return c[0] + np.trapz(np.interp(uu, NODES, c[1:]), uu)

ALL = list(G)
say(f"\nstacked fit: runs {ALL}; nodes {NN} (5e-4 below 0.02); penalty in ln(u + {EPS})")
say("lambda scan (m fixed at m_mesh | m free):  mean rel rms over runs, and leave-T_p=0.05-out blind error on ramp0.05")
TR = [r for r in ALL if r != 'ramp0.05']
scan = []
for lam in 10.0 ** np.arange(-12, -4.9, 1.0):
    cf = fit(ALL, lam, M_MESH); cb = fit(TR, lam, M_MESH); cfree = fit(ALL, lam)
    scan.append((lam, err('ramp0.05', cb)))
    say(f"  {lam:7.0e}  fixed: mean {np.mean([err(r, cf) for r in ALL]):.2e}  blind0.05 {err('ramp0.05', cb):.2e}"
        f"  I(.02) {impulse(cf, .02):.4f} | free: m {cfree[0]:.4f}  I(.02) {impulse(cfree, .02):.4f}")
lam = min(scan, key=lambda s: s[1])[0]
say(f"chosen lambda {lam:.0e} (best blind prediction of the T_p = 0.05 ramp, m fixed)")
c = fit(ALL, lam, M_MESH); cfree = fit(ALL, lam)
U = (0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0)
say("\n   fit           m      " + " ".join(f"A({u})".rjust(8) for u in U))
for name, cc in (('m = m_mesh', c), ('m free', cfree), ('ramps only*', np.r_[float(fit0['m']), np.interp(NODES, fit0['nodes'], fit0['Ac'])])):
    say(f"  {name:12} {cc[0]:.4f} " + " ".join(f"{np.interp(u, NODES, cc[1:]):8.4f}" for u in U))
say("  * deconv/A.dat, interpolated (not resolved below ~0.05)")
for name, cc in (('m = m_mesh', c), ('m free', cfree)):
    say(f"  {name:12} impulses I(.005) {impulse(cc,.005):.4f}  I(.01) {impulse(cc,.01):.4f}  I(.02) {impulse(cc,.02):.4f}  "
        f"I(.1) {impulse(cc,.1):.4f};  per-run rel rms " + " ".join(f"{r}:{err(r, cc):.1e}" for r in ALL))
np.savetxt(os.path.join(OUT, 'A_early.dat'), np.column_stack([NODES, c[1:]]), fmt='%.6e',
           header=f"A_c(u), m fixed at m_mesh = {M_MESH}; runs {ALL}; lambda {lam:.0e}; penalty ln(u+{EPS})\nu  A_c")

ax[1].semilogx(NODES, c[1:], label='stacked, m = m_mesh'); ax[1].semilogx(NODES, cfree[1:], label=f'stacked, m free ({cfree[0]:.3f})')
ax[1].semilogx(fit0['nodes'], fit0['Ac'], 'k--', lw=1, label='ramps only (A.dat)')
ax[1].set_xlim(1e-3, 1); ax[1].set_ylim(0, 6); ax[1].set_xlabel('u'); ax[1].set_ylabel('$A_c(u)$'); ax[1].legend(fontsize=8)
ax[1].set_title('stacked fit: ramps + rate-steps')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'early_kernel.png'), dpi=130)
open(os.path.join(OUT, 'report.txt'), 'w').write("\n".join(rep) + "\n")
