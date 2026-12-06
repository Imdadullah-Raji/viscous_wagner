#!/usr/bin/env python3
"""Figures for the rate-step report (early_kernel.tex).  Run from anywhere:  python3 make_figs.py
Reads the rate-step force records through analysis/early_kernel.py's loaders (its run table and wind-axis rotation),
the ramp records and the ramp-only kernel from analysis/deconv/fit.npz, and the stacked-fit variants from
analysis/early/fit_variants.npz (written by analysis/early_fit_variants.py).  Writes figs/*.pdf and prints every
number the report quotes, so nothing in the .tex is typed from memory."""
import os, sys, math
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
AN = os.path.abspath(os.path.join(HERE, '..', '..', 'analysis'))
FIG = os.environ.get('FIG_OUT') or os.path.join(HERE, 'figs'); os.makedirs(FIG, exist_ok=True)
sys.path.insert(0, AN); os.chdir(AN); sys.argv = [sys.argv[0]]
src = open('early_kernel.py').read().split('# ---------------------------------------------------------------- part 1')[0]
g = {'__file__': os.path.join(AN, 'early_kernel.py'), '__name__': 'ek'}; exec(src, g)
RS, rs_lift, rs_x, rs_xdot, T0, M_MESH = g['RS'], g['rs_lift'], g['rs_x'], g['rs_xdot'], g['T0'], g['M_MESH']
fit0 = np.load(os.path.join(AN, 'deconv', 'fit.npz'))

plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'legend.fontsize': 7.5, 'lines.linewidth': 1.2,
                     'savefig.bbox': 'tight', 'axes.grid': True, 'grid.alpha': 0.25})
COL = {'R20': 'C0', 'R10': 'C1', 'R5': 'C2', 'R5dt': 'C3'}
V = math.tan(math.radians(0.5)); XD0 = V / 0.5
def save(fig, name): fig.savefig(os.path.join(FIG, name)); plt.close(fig); print('wrote', name)

# ---------------------------------------------------------------- data
D = {}
for k, (case, da, tau, dt) in RS.items():
    t, L = rs_lift(case, da, tau); D[k] = dict(t=t, L=L, da=da, tau=tau, dt=dt, xd0=math.tan(math.radians(da)) / 0.5)
def slope(k, u):
    """direct reading: A^(u) = (dL/dt)/xdot0 at t = t0 + tau/2 + u, central difference, step max(dt, tau/20)"""
    d = D[k]; h = max(d['dt'], d['tau'] / 20); tc = np.asarray(u) + T0 + d['tau'] / 2
    return (np.interp(tc + h, d['t'], d['L']) - np.interp(tc - h, d['t'], d['L'])) / (2 * h) / d['xd0']
def wagner_c(u): return 2 * math.pi * (1 - 0.165 * np.exp(-0.0455 * 2 * u) - 0.335 * np.exp(-0.3 * 2 * u))
def ramp_xdot(t, Tp):
    x = np.clip((t - T0) / Tp, 0, 1); return V * 30 * x**2 * (1 - x)**2 / Tp
def ramp_x(t, Tp):
    x = np.clip((t - T0) / Tp, 0, 1); return V * x**3 * (6 * x * x - 15 * x + 10)

# ---------------------------------------------------------------- fig 1: the two inputs
t = np.linspace(0, 0.75, 20001)
fig, ax = plt.subplots(1, 3, figsize=(10, 2.9))
ax[0].plot(t, ramp_x(t, 0.05) / V, 'k', label='ramp, $T_p=0.05$')
for k, tau in (('R20', 0.02), ('R5', 0.005)):
    ax[0].plot(t, rs_x(t, 0.5, tau) / V, color=COL[k], label=f'rate step, $\\tau={tau}$')
ax[0].set_xlabel('$t$'); ax[0].set_ylabel(r'plunge velocity $v(t)\,/\,V$'); ax[0].legend(); ax[0].set_title('(a) incidence')
ax[1].semilogy(t, np.maximum(ramp_xdot(t, 0.05), 1e-9), 'k')
for k, tau in (('R20', 0.02), ('R5', 0.005)):
    ax[1].semilogy(t, np.maximum(rs_xdot(t, 0.5, tau), 1e-9), color=COL[k])
ax[1].set_ylim(1e-3, 1); ax[1].set_xlabel('$t$'); ax[1].set_ylabel(r'plunge acceleration $\dot v(t)$')
ax[1].set_title('(b) rate (log scale)')
tz = np.linspace(0.095, 0.13, 4001)
for k, tau in (('R20', 0.02), ('R10', 0.01), ('R5', 0.005)):
    ax[2].plot(tz, rs_xdot(tz, 0.5, tau) / XD0, color=COL[k], label=f'$\\tau={tau}$')
ax[2].axvline(T0, color='grey', lw=0.6, ls=':'); ax[2].set_xlabel('$t$'); ax[2].set_ylabel(r'$\dot v/\dot v_0$')
ax[2].set_title(r'(c) the rise of the rate, zoomed'); ax[2].legend()
fig.tight_layout(); save(fig, 'fig_inputs.pdf')
print(f"peak xdot ramp 0.05: {ramp_xdot(np.array([T0+0.025]),0.05)[0]:.4f};  xdot0 = {XD0:.6f};  ratio {ramp_xdot(np.array([T0+0.025]),0.05)[0]/XD0:.1f}")
for tau in (0.02, 0.01, 0.005): print(f"peak xddot tau {tau}: {1.875*XD0/tau:.3f}")
print(f"peak xddot ramp 0.05: {np.abs(np.gradient(ramp_xdot(t,0.05),t)).max():.2f}")

# ---------------------------------------------------------------- fig 2: what the lift looks like for each input
tr, y05 = fit0['trow'], fit0['y_0.05']
fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
m = (tr > 0.05) & (tr < 0.7)
ax[0].plot(tr[m], y05[m], 'k', label='CFD lift')
ax[0].plot(tr[m], M_MESH * ramp_xdot(tr[m], 0.05), 'k--', lw=0.9, label=r'added-mass part $m\dot v$')
ax[0].plot(tr[m], y05[m] - M_MESH * ramp_xdot(tr[m], 0.05), color='C4', label='the rest (circulatory)')
ax[0].set_xlabel('$t$'); ax[0].set_ylabel('lift $L$'); ax[0].set_title('(a) ramp, $T_p=0.05$'); ax[0].legend()
d = D['R5']; m = (d['t'] > 0.05) & (d['t'] < 0.7)
ax[1].plot(d['t'][m], d['L'][m], color=COL['R5'], label='CFD lift')
ax[1].plot(d['t'][m], M_MESH * rs_xdot(d['t'][m], 0.5, 0.005), 'k--', lw=0.9, label=r'added-mass part $m\dot v$')
ax[1].plot(d['t'][m], d['L'][m] - M_MESH * rs_xdot(d['t'][m], 0.5, 0.005), color='C4', label='the rest (circulatory)')
ax[1].set_xlabel('$t$'); ax[1].set_title(r'(b) rate step, $\tau=0.005$'); ax[1].legend()
fig.tight_layout(); save(fig, 'fig_lift_two_inputs.pdf')
i = np.argmax(y05); print(f"ramp0.05: peak L {y05[i]:.4f} at t {tr[i]:.4f}; m*xdot there {M_MESH*ramp_xdot(np.array([tr[i]]),0.05)[0]:.4f}")
for tt in (0.11, 0.2, 0.4, 0.6):
    print(f"R5 at t={tt}: L {np.interp(tt, d['t'], d['L']):.6f}  m xdot0 {M_MESH*rs_xdot(np.array([tt]),0.5,0.005)[0]:.6f}")

# ---------------------------------------------------------------- fig 3: the rate-step records
fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
for k in ('R20', 'R10', 'R5'):
    d = D[k]; ax[0].plot(d['t'], d['L'], color=COL[k], label=f"{k}, $\\tau={d['tau']}$")
    m = (d['t'] > 0.095) & (d['t'] < 0.16); ax[1].plot(d['t'][m], d['L'][m], color=COL[k], label=k)
ax[1].axhline(M_MESH * XD0, color='k', ls='--', lw=0.8, label=r'$m_{\rm mesh}\dot v_0$')
ax[0].set_xlabel('$t$'); ax[0].set_ylabel('lift $L$'); ax[0].set_title('(a) whole records'); ax[0].legend()
ax[1].set_xlabel('$t$'); ax[1].set_title(r'(b) zoom on the start of the hold'); ax[1].legend()
fig.tight_layout(); save(fig, 'fig_records.pdf')
for k in ('R20', 'R10', 'R5', 'R5dt'):
    d = D[k]; print(f"{k}: L(t0+tau)/xdot0 = {np.interp(T0 + d['tau'], d['t'], d['L']) / d['xd0']:.4f};  "
                    f"L(0.6)={np.interp(0.6, d['t'], d['L']):.6f};  L(end)={d['L'][-1]:.6f} at t={d['t'][-1]:.3f}")

# ---------------------------------------------------------------- fig 4: blur (why a run is good only for u > ~1.5 tau)
u = np.linspace(-0.012, 0.05, 3000)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.0))
for k, tau in (('R20', 0.02), ('R10', 0.01), ('R5', 0.005)):
    s = u + tau / 2; X = np.clip(s / tau, 0, 1); w = 30 * X**2 * (1 - X)**2 / tau * ((s > 0) & (s < tau))
    ax[0].plot(u, w, color=COL[k], label=f'$\\tau={tau}$')
ax[0].set_xlabel(r'$u$ (time after the middle of the rise)'); ax[0].set_ylabel(r'$\ddot v/\dot v_0$')
ax[0].set_title('(a) the window each run averages over'); ax[0].legend()
uu = np.linspace(0.006, 0.06, 400)
ax[1].plot(uu, slope('R5', uu), color=COL['R5'], label=r'R5 reading (finest)')
for k in ('R10', 'R20'):
    tau = D[k]['tau']; uk = np.linspace(tau * 0.6, 0.06, 400); ax[1].plot(uk, slope(k, uk), color=COL[k], label=f'{k} reading')
    ax[1].axvline(1.5 * tau, color=COL[k], ls=':', lw=0.8)
ax[1].set_xlabel('$u$'); ax[1].set_ylabel(r'$\hat A_c(u)$'); ax[1].set_ylim(1.5, 6)
ax[1].set_title(r'(b) readings near each run\'s own rise (dotted: $u=1.5\tau$)'); ax[1].legend()
ax[1].annotate('R20: brief odd-even\noscillation in its record', (0.027, 2.6), xytext=(0.035, 3.6), fontsize=7, arrowprops=dict(arrowstyle='->', lw=0.6))
fig.tight_layout(); save(fig, 'fig_blur.pdf')

# ---------------------------------------------------------------- fig 5: THE result
fig, ax = plt.subplots(figsize=(7.2, 4.2))
nod, Ac = fit0['nodes'], fit0['Ac']
lo, hi = np.minimum(fit0['Ac_lo'], fit0['Ac_hi']), np.maximum(fit0['Ac_lo'], fit0['Ac_hi'])
ax.fill_between(nod, lo, hi, color='grey', alpha=0.25, label=r'ramps only: spread over $\lambda$')
ax.semilogx(nod, Ac, 'k--', lw=1, label='ramps only (previous kernel)')
for k in ('R20', 'R10', 'R5', 'R5dt'):
    tau = D[k]['tau']; ug = np.geomspace(1.5 * tau, 0.48, 500)
    ax.semilogx(ug, slope(k, ug), color=COL[k], lw=1.6 if k != 'R5dt' else 1.0, ls='-' if k != 'R5dt' else (0, (4, 3)),
                label=f"{k}" + (" (half dt)" if k == 'R5dt' else f", $\\tau={tau}$"))
ug = np.geomspace(1e-3, 1, 300); ax.semilogx(ug, wagner_c(ug), color='C7', ls=':', label=r'Wagner (inviscid), circulatory part')
ax.set_xlim(2e-3, 1); ax.set_ylim(0, 6); ax.set_xlabel('$u$  (convective times after the step)'); ax.set_ylabel(r'$A_c(u)$ per radian')
ax.legend(loc='upper right'); fig.tight_layout(); save(fig, 'fig_kernel.pdf')

U = (0.0075, 0.01, 0.0125, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05, 0.07, 0.1, 0.2, 0.4)
print("\nTABLE direct readings  u | " + " ".join(D) + " | ramps-only fit | Wagner")
for uu in U:
    print(f"{uu:7.4f} | " + " ".join(f"{slope(k, uu):6.3f}" if uu >= 1.5 * D[k]['tau'] else "   -  " for k in D)
          + f" | {np.interp(uu, nod, Ac):6.3f} [{np.interp(uu, nod, lo):5.2f},{np.interp(uu, nod, hi):5.2f}] | {wagner_c(uu):6.3f}")

# ---------------------------------------------------------------- fig 6: checks (dt, collapse)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.2))
gt = np.arange(0, 1.105, 2.5e-5); a = np.interp(gt, D['R5']['t'], D['R5']['L']); b = np.interp(gt, D['R5dt']['t'], D['R5dt']['L'])
pk = np.abs(a).max(); ax[0].semilogy(gt, np.abs(a - b) / pk + 1e-9, color='C3', lw=0.7)
for tt in (T0, T0 + 0.5): ax[0].axvspan(tt, tt + 0.005, color='orange', alpha=0.3)
ax[0].set_ylim(1e-7, 1e-2); ax[0].set_xlabel('$t$'); ax[0].set_ylabel(r'$|L_{\rm R5}-L_{\rm R5dt}|$ / peak')
ax[0].set_title(r'(a) halving the time step (orange: the two rises of width $\tau$)')
for lo_, hi_ in ((0, 0.001), (0.001, T0), (T0, T0 + 0.005), (T0 + 0.005, 0.4856), (0.4856, 0.4858), (0.4858, 0.6),
                 (0.6, 0.605), (0.605, 0.62), (0.62, 1.105)):
    mm = (gt >= lo_) & (gt < hi_); print(f"dt check [{lo_:.3f},{hi_:.3f}): max {np.abs(a[mm]-b[mm]).max()/pk:.2e}")
for k in ('R20', 'R10'):
    tau = D[k]['tau']; ug = np.geomspace(0.8 * tau, 0.4, 400)
    ax[1].semilogx(ug, (slope(k, ug) - slope('R5', ug)) / slope('R5', ug) * 100, color=COL[k], label=f'{k} vs R5')
    ax[1].axvline(1.5 * tau, color=COL[k], ls=':', lw=0.8)
ax[1].axhline(0, color='k', lw=0.6); ax[1].set_ylim(-10, 10); ax[1].set_xlabel('$u$'); ax[1].set_ylabel('difference (%)')
ax[1].set_title(r'(b) slower rises against the fastest; dotted: $u=1.5\tau$'); ax[1].legend()
ax[1].annotate('R20 odd-even\noscillation', (0.027, 6), xytext=(0.05, 6.5), fontsize=7, arrowprops=dict(arrowstyle='->', lw=0.6))
ax[1].annotate('R5 blip, t = 0.4857', (0.384, 1.7), xytext=(0.12, 4), fontsize=7, arrowprops=dict(arrowstyle='->', lw=0.6))
fig.tight_layout(); save(fig, 'fig_checks.pdf')
for k in ('R20', 'R10'):
    tau = D[k]['tau']; ug = np.geomspace(1.5 * tau, 0.4, 400); r = np.abs(slope(k, ug) / slope('R5', ug) - 1)
    ug2 = np.geomspace(2 * tau, 0.4, 400); r2 = np.abs(slope(k, ug2) / slope('R5', ug2) - 1)
    print(f"{k} vs R5: max rel diff for u >= 1.5 tau: {r.max()*100:.2f}%   for u >= 2 tau: {r2.max()*100:.2f}%")
ug = np.geomspace(0.0075, 0.4, 400); print(f"R5dt vs R5 slope: max rel diff u>=0.0075: {np.abs(slope('R5dt',ug)/slope('R5',ug)-1).max()*100:.3f}%")

# ---------------------------------------------------------------- fig 7: the 1/sqrt(u) look
fig, ax = plt.subplots(figsize=(5.2, 3.4))
ug = np.geomspace(0.0075, 0.1, 300); q = ug ** -0.5
ax.plot(q, slope('R5', ug), color=COL['R5'], label='R5 reading')
ug10 = np.geomspace(0.015, 0.1, 200); ax.plot(ug10 ** -0.5, slope('R10', ug10), color=COL['R10'], ls='--', label='R10 reading')
mfit = (ug <= 0.02); p = np.polyfit(q[mfit], slope('R5', ug)[mfit], 1)
ax.plot(q, np.polyval(p, q), 'k:', label=f'straight line through $0.0075\\leq u\\leq0.02$:\n$A_c\\approx{p[0]:.3f}/\\sqrt{{u}}{p[1]:+.3f}$')
for uu in (0.0075, 0.01, 0.02, 0.05, 0.1):
    ax.annotate(f'u={uu}', (uu ** -0.5, slope('R5', uu)), textcoords='offset points', xytext=(-5, 8), fontsize=7)
ax.set_xlim(2.5, 13); ax.set_xlabel(r'$1/\sqrt{u}$'); ax.set_ylabel(r'$\hat A_c$'); ax.legend(loc='upper left'); fig.tight_layout(); save(fig, 'fig_sqrt.pdf')
res = slope('R5', ug)[mfit] - np.polyval(p, q[mfit]); print(f"1/sqrt fit: a={p[0]:.4f}, b={p[1]:.4f}; max rel residual {np.abs(res/slope('R5',ug)[mfit]).max()*100:.2f}%")
for uu in (0.03, 0.05): print(f"  line at u={uu}: {np.polyval(p, uu**-0.5):.3f} vs reading {slope('R5',uu):.3f}")

# ---------------------------------------------------------------- fig 8: the stacked fits against the direct readings
fv = os.path.join(AN, 'early', 'fit_variants.npz')
if os.path.exists(fv):
    F = np.load(fv); nodes = F['nodes']
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    ug = np.geomspace(0.0075, 0.48, 400); ax.semilogx(ug, slope('R5', ug), color=COL['R5'], lw=2.2, alpha=0.6, label='direct reading, R5')
    sel = [(k, lab) for k, lab in (('all9|1e-10|fixed', 'fit: all 5 ramps + 4 rate steps'),
                                   ('no0.05,0.1|1e-10|fixed', r'fit: without the $T_p=0.05, 0.1$ ramps'),
                                   ('ratesteps+1.0|1e-10|fixed', r'fit: rate steps + $T_p=1$ ramp only')) if k in F.files]
    for (k, lab), ls in zip(sel, ('-', '--', '-.')):
        ax.semilogx(nodes, F[k][1:], 'k', ls=ls, lw=1, label=lab + r', $m=m_{\rm mesh}$')
    ax.set_xlim(4e-3, 0.6); ax.set_ylim(1, 7); ax.set_xlabel('$u$'); ax.set_ylabel('$A_c(u)$'); ax.legend()
    fig.tight_layout(); save(fig, 'fig_fit.pdf')
    print("\nTABLE stacked fits (m fixed, lambda 1e-10) vs direct R5 reading")
    for uu in (0.0075, 0.01, 0.015, 0.02, 0.03, 0.05, 0.1, 0.2):
        print(f"{uu:7.4f} R5 {slope('R5', uu):6.3f} | " + " ".join(f"{k.split('|')[0]}:{np.interp(uu, nodes, F[k][1:]):6.3f}" for k, _ in sel))
else:
    print("no fit_variants.npz: run analysis/early_fit_variants.py")
