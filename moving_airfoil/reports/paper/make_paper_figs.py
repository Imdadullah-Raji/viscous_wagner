#!/usr/bin/env python3
"""Figures and numbers for paper.tex that are NOT already produced by analysis/report_figs.py, method_figs.py or
reports/early_kernel/make_figs.py:  the mesh, the early-time linearity and mesh checks (R10L, W2, E1120), the test of
the inviscid self-similar law (Eldredge, Pullin & Sader 2026), and the late-time tail / domain-size analysis.
Run from this directory:  python3 make_paper_figs.py > make_paper_figs.out"""
import os, sys, math, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
HERE = os.path.dirname(os.path.abspath(__file__)); MA = os.path.join(HERE, '..', '..'); AN = os.path.join(MA, 'analysis')
ZTP = os.path.join(MA, '..', 'static_airfoil', 'zero_thickness_plate')
sys.path.insert(0, AN); sys.path.insert(0, ZTP); sys.path.insert(0, os.path.join(ZTP, '..', 'meshing'))
from matplotlib.ticker import NullFormatter, ScalarFormatter
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'legend.fontsize': 7.5, 'lines.linewidth': 1.2})
FIG = os.path.join(HERE, 'figs')

# ---------------------------------------------------------------- loaders (reuse the analysis code verbatim)
cwd = os.getcwd(); os.chdir(AN); argv = sys.argv; sys.argv = ['x']
src = open('early_kernel.py').read(); src = src[:src.index('rep = []')]
g = {'__file__': os.path.join(AN, 'early_kernel.py'), '__name__': 'ek'}; exec(src, g)
sys.argv = argv; os.chdir(cwd)
rs_lift, T0 = g['rs_lift'], g['T0']
from plunge_data import raw, s_sd
from wagner_exact import phi as wphi, wagner_c as wagner_exact

# ================================================================ 1. mesh
import ell_mesher as em
h1 = 0.05 / math.sqrt(500)
X, Y, info = em.grid(1.0, 30.0, 800, 210, h1)
print(f"MESH E800: mu_max {info['mu_max']:.4f} dmu0 {info['dmu0']:.4e} ratio {info['r_mu']:.5f}")
Xb, Yb, ib = em.grid(1.0, 100.0, 800, 227, h1, (30, 210))
print(f"MESH R100: inner rings identical: {np.array_equal(Xb[:211], X[:211]) and np.array_equal(Yb[:211], Y[:211])}")
fig, ax = plt.subplots(1, 3, figsize=(11, 3.6))
def draw(a, Xg, Yg, si, sj, lw=0.25):
    for i in range(0, Xg.shape[0], si): a.plot(np.r_[Xg[i], Xg[i, 0]], np.r_[Yg[i], Yg[i, 0]], 'k', lw=lw)
    for j in range(0, Xg.shape[1], sj): a.plot(Xg[:, j], Yg[:, j], 'k', lw=lw)
    a.plot([0, 1], [0, 0], color='C3', lw=1.6); a.set_aspect('equal')
draw(ax[0], X, Y, 6, 16); ax[0].set_title('(a) whole domain (every 6th ring, 16th ray)')
ax[0].set_xlim(-31, 32); ax[0].set_ylim(-31, 31)
draw(ax[1], X, Y, 2, 8); ax[1].set_xlim(-0.3, 1.3); ax[1].set_ylim(-0.55, 0.55)
ax[1].set_title('(b) around the plate (every 2nd ring, 8th ray)')
draw(ax[2], X, Y, 1, 1, 0.2); ax[2].set_xlim(0.985, 1.015); ax[2].set_ylim(-0.012, 0.012)
ax[2].set_title('(c) trailing edge (every line)')
for a in ax: a.set_xlabel('$x/c$')
ax[0].set_ylabel('$y/c$'); fig.tight_layout(); fig.savefig(os.path.join(FIG, 'mesh.pdf')); plt.close(fig)

# ================================================================ 2. early-time linearity and mesh checks
RUNS = {'R10': ('ratestep/rs_da0.5_tau0.01', 0.5), 'R10L': ('ratestep_cfdtest/rs_da1_tau0.01', 1.0),
        'W2': ('ratestep/rs_da0.5_tau0.01_W2', 0.5), 'E1120': ('ratestep_B/rs_da0.5_tau0.01_E1120_partial', 0.5),
        'R5': ('ratestep_cfdtest/rs_da0.5_tau0.005', 0.5)}
D = {}
for k, (c, da) in RUNS.items():
    tau = 0.005 if k == 'R5' else 0.01; dt = 2.5e-5 if k == 'R5' else 5e-5
    t, L = rs_lift(c, da, tau); D[k] = dict(t=t, L=L, xd0=math.tan(math.radians(da)) / 0.5, tau=tau, dt=dt)
def sl(k, u):
    d = D[k]; h = max(d['dt'], d['tau'] / 20); tc = np.asarray(u) + T0 + d['tau'] / 2
    return (np.interp(tc + h, d['t'], d['L']) - np.interp(tc - h, d['t'], d['L'])) / (2 * h) / d['xd0']
print("\nEARLY CHECKS: A_c readings and relative differences from R10 (percent)")
print(f"{'u':>6} {'R10':>7} {'R10L':>7} {'W2':>7} {'E1120':>7} {'L%':>7} {'W2%':>7} {'E1120%':>7}")
for u in (0.015, 0.02, 0.025, 0.03, 0.04, 0.05, 0.07, 0.1, 0.2, 0.3, 0.4):
    a = sl('R10', u); r = {k: sl(k, u) for k in ('R10L', 'W2', 'E1120')}
    print(f"{u:6.3f} {a:7.4f} {r['R10L']:7.4f} {r['W2']:7.4f} {r['E1120']:7.4f} " +
          " ".join(f"{100*(r[k]-a)/a:7.3f}" for k in ('R10L', 'W2', 'E1120')))
uu = np.linspace(0.015, 0.45, 3000)
for k in ('R10L', 'W2', 'E1120'):
    r = 100 * (sl(k, uu) - sl('R10', uu)) / sl('R10', uu)
    print(f"  {k}: median|d| {np.median(abs(r)):.3f}%  99th pct {np.percentile(abs(r), 99):.3f}%  max {abs(r).max():.3f}%")
for tt in (0.11, 0.12, 0.15, 0.3, 0.6):
    v = {k: np.interp(tt, D[k]['t'], D[k]['L']) / D[k]['xd0'] for k in ('R10', 'R10L', 'W2', 'E1120')}
    print(f"  level L/xd0 at t={tt}: R10 {v['R10']:.5f}  " + "  ".join(f"{k} {100*(v[k]-v['R10'])/v['R10']:+.3f}%" for k in ('R10L', 'W2', 'E1120')))
fig, ax = plt.subplots(1, 2, figsize=(10, 3.3))
uu = np.geomspace(0.015, 0.45, 600)
ax[0].semilogx(uu, 100 * (sl('R10L', uu) - sl('R10', uu)) / sl('R10', uu), color='C2')
ax[0].axhline(0, color='k', lw=0.6); ax[0].set_ylim(-0.6, 0.6)
ax[0].set_title(r'(a) linearity: $\hat A_c$ at $\Delta\alpha=1^\circ$ vs $0.5^\circ$ (R10L vs R10)')
ax[0].set_ylabel(r'relative difference (%)'); ax[0].set_xlabel('$u$')
for k, cc, lab in (('W2', 'C0', 'W2: wall cells halved'), ('E1120', 'C1', r'E1120: all cells refined by $\sqrt{2}$')):
    ax[1].semilogx(uu, 100 * (sl(k, uu) - sl('R10', uu)) / sl('R10', uu), color=cc, label=lab)
ax[1].axhline(0, color='k', lw=0.6); ax[1].set_ylim(-2.5, 0.5); ax[1].legend()
ax[1].set_title(r'(b) mesh: $\hat A_c$ on finer meshes vs E800'); ax[1].set_xlabel('$u$')
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'early_checks.pdf')); plt.close(fig)

# ================================================================ 3. inviscid self-similar law (Eldredge et al. 2026)
print("\nSELF-SIMILAR TEST")
for adeg in (0.5, 1.0):
    a = math.radians(adeg); Ls = a * a / 4; td = 0.019 * a * a
    print(f"  alpha {adeg}: L_s {Ls:.3e}  t_d {td:.3e}  1000 t_d {1000*td:.3e}  sqrt(nu t_d)/L_s {math.sqrt(td/500)/Ls:.2f}"
          f"  u=0.0075 -> {0.0075/td:.0f} t_d   u=0.07 -> {0.07/td:.0f} t_d")
    for u in (0.0075, 0.01, 0.02):
        A8 = (math.pi / 3) * (2 * math.sin(a)**5 / u)**(1 / 3) / a + (math.pi / 7) * math.sin(2 * a) / a
        print(f"     A8 C_L/alpha at u={u}: {A8:.3f}")
print(f"  alpha at which sqrt(nu t_d) = L_s: {math.degrees(math.sqrt(4*0.076/500)):.2f} deg")
for u in (0.015, 0.02, 0.03):
    print(f"  R10L/R10 at u={u}: {sl('R10L', u)/sl('R10', u):.5f}  (self-similar would give 2^(2/3)={2**(2/3):.3f} on the excess)")
u5 = np.linspace(0.0075, 0.03, 200); y5 = sl('R5', u5)
f = lambda x, a, b, p: a * x**(-p) + b; fits = {}
for p in (1/3, 0.5):
    P, _ = curve_fit(lambda x, a, b: f(x, a, b, p), u5, y5); r = (f(u5, *P, p) - y5) / y5; fits[p] = P
    print(f"  fixed p={p:.3f}: a={P[0]:.4f} b={P[1]:.4f}  max err {100*abs(r).max():.2f}%  rms {100*np.sqrt((r**2).mean()):.2f}%")
P, _ = curve_fit(f, u5, y5, p0=(0.4, 0, 0.5)); r = (f(u5, *P) - y5) / y5
print(f"  free p: a={P[0]:.4f} b={P[1]:.4f} p={P[2]:.3f}  max err {100*abs(r).max():.2f}%")
for lo, hi in ((0.0075, 0.015), (0.01, 0.02), (0.015, 0.03)):
    w = np.linspace(lo, hi, 100); Q, _ = curve_fit(f, w, sl('R5', w), p0=(0.4, 0, 0.5)); print(f"   free p on [{lo},{hi}]: {Q[2]:.3f}")
for u in (0.0075, 0.01, 0.015, 0.02):
    e = 1.02; s = -(math.log(sl('R5', u * e)) - math.log(sl('R5', u / e))) / (2 * math.log(e)); print(f"  -dlnA/dlnu at {u}: {s:.3f}")
fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.3))
w = np.geomspace(0.0075, 0.05, 300)
ax[0].loglog(w, sl('R5', w), 'k', lw=2, label='R5 reading')
for p, cc in ((1/3, 'C3'), (0.5, 'C0')):
    ax[0].loglog(w, f(w, *fits[p], p), '--', color=cc, label=(r'best $a\,u^{-1/3}+b$' if p < 0.4 else r'best $a\,u^{-1/2}+b$') + ' on [0.0075, 0.03]')
ax[0].set_xlabel('$u$'); ax[0].set_ylabel(r'$\hat A_c$'); ax[0].legend(); ax[0].set_title('(a) early rise')
w = np.geomspace(0.008, 0.045, 200); e = 1.02
ls = [-(math.log(sl('R5', x * e)) - math.log(sl('R5', x / e))) / (2 * math.log(e)) for x in w]
ax[1].semilogx(w, ls, 'k', lw=1.5, label='R5'); ax[1].axhline(1/3, color='C3', ls='--', label='1/3 (inviscid self-similar)')
ax[1].axhline(0.5, color='C0', ls='--', label='1/2 (diffusive)'); ax[1].set_ylim(0, 0.8); ax[1].legend()
ax[1].set_xlabel('$u$'); ax[1].set_ylabel(r'$-d\ln\hat A_c/d\ln u$'); ax[1].set_title('(b) local exponent')
a5 = math.radians(0.5); td = 0.019 * a5**2
bars = [(r'self-similar stage, $t<t_d$', 1e-9, td, 'C3'), (r'transition, $t_d$ to $10^3t_d$', td, 1000 * td, 'C1'),
        (r'one time step of R5', 2.5e-5, 5e-5, 'k'), ('our clean readings', 0.0075, 0.5, 'C0')]
for i, (lab, a, b, cc) in enumerate(bars):
    ax[2].barh(i, b - a, left=a, color=cc, height=0.5)
    if i == 3: ax[2].text(a / 1.4, i, lab, va='center', ha='right', fontsize=7.5)
    else: ax[2].text(b * 1.6, i, lab, va='center', fontsize=7.5)
ax[2].axvline(0.07, color='C0', ls=':', lw=1); ax[2].text(0.08, -0.45, r'$A_c$ minimum', fontsize=7, color='C0')
ax[2].set_xscale('log'); ax[2].set_xlim(1e-8, 10); ax[2].set_yticks([]); ax[2].set_xlabel(r'time after the step, $tU/c$')
ax[2].set_title(r'(c) time scales at $\Delta\alpha=0.5^\circ$')
for a in ax[:2]: a.xaxis.set_minor_formatter(NullFormatter())
ax[0].yaxis.set_minor_formatter(NullFormatter()); ax[0].set_yticks([2, 3, 4]); ax[0].yaxis.set_major_formatter(ScalarFormatter())
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'selfsimilar.pdf')); plt.close(fig)

# ================================================================ 4. late tail, Garrick, domain size
print("\nLATE TAIL")
LS = 0.0430567
REC = {0.5: 'matrix/plunge_da0.5_Tp0.5/postProcessing', 0.05: 'matrix_B/plunge_da0.5_Tp0.05_dtcheck/postProcessing'}
TL = {}
for Tp, s in REC.items():
    t, cd, cl = raw(s); th = np.arctan(np.tan(math.radians(0.5)) * s_sd(t, Tp)[0])
    L = (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2; Linf = L[t >= 90].mean()
    TL[Tp] = dict(u=t - T0 - Tp / 2, L=L, Linf=Linf)
    print(f"  Tp={Tp}: plateau(90-100) {Linf:.8f}  vs SIMPLE {LS}: {(Linf-LS)/LS:+.3e}")
def Dd(Tp): d = TL[Tp]; return d['u'], 1 - d['L'] / d['Linf']
wag = lambda u: 0.165 * np.exp(-0.0455 * 2 * u) + 0.335 * np.exp(-0.3 * 2 * u)
print(f"  {'u':>4} {'D(0.5)':>10} {'D(0.05)':>10} {'Garrick':>9} {'Jones':>9} {'D/Garr':>7} {'D*u':>6} {'exp':>6} {'Dexact':>10} {'u*Dex':>6} {'D/Dex':>6} {'expEx':>6}")
u, Dv = Dd(0.5); u2, Dv2 = Dd(0.05)
def lexp(x, uu=u, dd=Dv, e=1.1):
    a, b = np.interp(x / e, uu, dd), np.interp(x * e, uu, dd)
    return -(math.log(b) - math.log(a)) / (2 * math.log(e)) if a > 0 and b > 0 else float('nan')
for x in (1, 2, 3, 5, 7, 10, 15, 20, 25, 30, 40, 50, 60):
    d = np.interp(x, u, Dv)
    de = 1 - float(wphi(2 * x)); ww = np.geomspace(0.3, 80, 800)
    print(f"  {x:4.0f} {d:10.3e} {np.interp(x, u2, Dv2):10.3e} {1/(x+2):9.3e} {wag(x):9.3e} {d*(x+2):7.3f} {d*x:6.3f} {lexp(x):6.2f}"
          f" {de:10.3e} {x*de:6.3f} {d/de:6.3f} {lexp(x, ww, 1 - wphi(2 * ww)):6.2f}")
img = lambda x, k, t1, R: k * (1 / (x + t1) - (x + t1) / R**2); IMG = {}
for lo, hi in ((3, 25), (5, 30), (3, 35)):
    m = (u >= lo) & (u <= hi); P, _ = curve_fit(img, u[m], Dv[m], p0=(1, 2, 30), maxfev=20000); IMG[(lo, hi)] = P
    print(f"  image fit u {lo}-{hi}: k={P[0]:.3f} t1={P[1]:.2f} R={P[2]:.1f}  max|misfit| {abs(img(u[m], *P)-Dv[m]).max():.1e}")
fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.3))
w = np.geomspace(0.3, 80, 400)
ax[0].loglog(w, np.interp(w, u, Dv), 'k', lw=2, label=r'CFD, $T_p=0.5$')
ax[0].loglog(w, np.interp(w, u2, Dv2), 'C7', ls='--', label=r'CFD, $T_p=0.05$')
ax[0].loglog(w, 1 - wphi(2 * w), 'C3', label='Wagner, exact')
ax[0].loglog(w, 1 / (w + 2), 'C3', ls='--', lw=0.8, label="Garrick approx. $1/(u+2)$"); ax[0].loglog(w, wag(w), 'C1', ls=':', lw=0.8, label='Jones approx.')
ax[0].set_ylim(1e-5, 1); ax[0].set_xlabel('$u$'); ax[0].set_ylabel(r'$D(u)=1-C_L/C_{L,\infty}$'); ax[0].legend()
ax[0].set_title('(a) lift deficit')
w2 = np.geomspace(0.8, 45, 200)
ax[1].semilogx(w2, [lexp(x) for x in w2], 'k', lw=1.5, label='CFD')
ww = np.geomspace(0.5, 60, 400); ax[1].semilogx(w2, [lexp(x, ww, 1 - wphi(2 * ww)) for x in w2], 'C3', label='Wagner, exact')
ax[1].axhline(1, color='grey', lw=0.6, ls=':'); ax[1].set_ylim(0, 8); ax[1].legend()
ax[1].set_xlabel('$u$'); ax[1].set_ylabel(r'$-d\ln D/d\ln u$'); ax[1].set_title('(b) local decay exponent')
w3 = np.linspace(0.5, 45, 400); P = IMG[(5, 30)]
ax[2].plot(w3, np.interp(w3, u, Dv) * w3, 'k', lw=2, label=r'CFD: $u\,D(u)$')
ax[2].plot(w3, w3 * (1 - wphi(2 * w3)), 'C3', label=r'Wagner, exact: $u\,D$')
ax[2].axhline(0.5, color='C3', lw=0.6, ls=':'); ax[2].text(1, 0.52, r'exact asymptote $u\,D\to1/2$', color='C3', fontsize=7)
w4 = np.linspace(3, 45, 300)
ax[2].plot(w4, img(w4, *P) * w4, 'C0', ls='--', label=f'image model, fitted $R$={P[2]:.0f}')
ax[2].plot(w4, P[0] * w4 / (w4 + P[1]), 'C0', ls=':', label='same $k$, unbounded domain')
ax[2].set_ylim(-0.05, 0.75); ax[2].set_xlabel('$u$'); ax[2].legend(loc='center right'); ax[2].set_title(r'(c) $u\,D(u)$: a $1/u$ tail levels off')
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'tail.pdf')); plt.close(fig)

# ================================================================ 5. exact-Wagner numbers and the two Wagner figures
print("\nEXACT WAGNER")
fz = np.load(os.path.join(AN, 'deconv', 'fit.npz')); nod, Ac = fz['nodes'], fz['Ac']; ainf = Ac[-1]
uq = np.linspace(0, 0.1, 20001)
for u0 in (0.02, 0.1):
    w_ = uq[uq <= u0]; print(f"  inviscid impulse I({u0}) = pi/2 + int 2pi phi = {math.pi/2 + np.trapz(wagner_exact(w_), w_):.4f}")
print("  t | A_c viscous | Wagner exact | ratio | Jones (old)")
for t_ in (0.1, 0.25, 0.5, 1, 2, 5, 20, 40):
    a_ = np.interp(t_, nod, Ac); we = float(wagner_exact(t_)); print(f"  {t_:5g} | {a_:.3f} | {we:.3f} | {a_/we:.3f} | {(1-wag(t_))*2*math.pi:.3f}")
from scipy.optimize import brentq
for fr in (0.5, 0.75, 0.9, 0.95, 0.99):
    tw = brentq(lambda x: float(wphi(2 * x)) - fr, 1e-6, 1e4) if fr > 0.5 else 0.0
    tv = brentq(lambda x: np.interp(x, nod, Ac) / ainf - fr, 0.05, 39.8)
    print(f"  fraction {fr}: viscous t = {tv:.2f}   Wagner exact t = {tw:.2f}")
g_ = np.geomspace(0.1, 30, 4000); dd = np.interp(g_, nod, Ac) / ainf - wphi(2 * g_)
print(f"  normalised viscous overtakes Wagner at t = {g_[np.argmax(dd > 0)]:.3f}")
g_ = np.geomspace(0.0075, 0.05, 4000); cr = g_[np.argmax(sl('R5', g_) < wagner_exact(g_))]
print(f"  R5 reading crosses exact Wagner at u = {cr:.4f}  (mesh-corrected ~ -2%: crossing where 0.98*R5 = Wagner: "
      f"{g_[np.argmax(0.98*sl('R5', g_) < wagner_exact(g_))]:.4f})")
for uu_ in (0.0075, 0.01, 0.0125, 0.015, 0.02, 0.025, 0.03, 0.04, 0.05, 0.07, 0.1, 0.2, 0.4):
    print(f"  table Wagner exact u={uu_}: {float(wagner_exact(uu_)):.3f}   R5/Wagner {sl('R5', uu_)/float(wagner_exact(uu_)):.3f}")
gg = np.geomspace(0.05, 39.8, 3000); rr = np.interp(gg, nod, Ac) / wagner_exact(gg)
print(f"  ratio viscous/Wagner over 0.05..40: min {rr.min():.3f} at {gg[rr.argmin()]:.3f}, max {rr.max():.3f} at {gg[rr.argmax()]:.2f}")
gg = np.geomspace(0.1, 39.8, 3000); rr = np.interp(gg, nod, Ac) / wagner_exact(gg)
print(f"  ratio over 0.1..40: min {rr.min():.3f}, max {rr.max():.3f}  -> deficit {100*(1-rr.max()):.0f}-{100*(1-rr.min()):.0f}%")

def run_variant(path, subs, globs):
    src_ = open(path).read()
    for a_, b_ in subs:
        assert a_ in src_, (path, a_[:60]); src_ = src_.replace(a_, b_)
    cw = os.getcwd(); os.chdir(os.path.dirname(path)); argv_ = sys.argv; sys.argv = ['x']
    try: exec(compile(src_, path, 'exec'), dict(globs, __file__=path, __name__='variant'))
    finally: os.chdir(cw); sys.argv = argv_
# (a) the ramp-kernel figure, exact Wagner, written to paper/figs
I02w = math.pi / 2 + np.trapz(wagner_exact(uq[uq <= 0.02]), uq[uq <= 0.02])
run_variant(os.path.join(AN, 'plot_deconv.py'),
    [("f['wagner'][k] / (2 * math.pi)", "WPHI(2 * u[k])"),
     ("(thin airfoil 1.634)", "(thin airfoil %.3f)" % I02w),
     ("Wagner, thin airfoil  (A$_\\\\infty$ = 2$\\\\pi$)", "Wagner (exact), thin airfoil  (A$_\\\\infty$ = 2$\\\\pi$)"),
     ("out = os.path.join(H, 'figs', 'deconv_indicial.png')", "out = OUTPNG")],
    {'WPHI': wphi, 'OUTPNG': os.path.join(FIG, 'deconv_indicial_exact.png')})
# (b) the early-kernel figure, exact Wagner (all other early figures unchanged; only fig_kernel is kept)
import tempfile, shutil
tmp = tempfile.mkdtemp()
run_variant(os.path.join(MA, 'reports', 'early_kernel', 'make_figs.py'),
    [("def wagner_c(u): return 2 * math.pi * (1 - 0.165 * np.exp(-0.0455 * 2 * u) - 0.335 * np.exp(-0.3 * 2 * u))",
      "def wagner_c(u): return WEX(u)"),
     ("FIG = os.environ.get('FIG_OUT') or os.path.join(HERE, 'figs')", "FIG = TMPFIG"),
     ("label=r'Wagner (inviscid), circulatory part'", "label=r'Wagner (exact, inviscid), circulatory part'")],
    {'WEX': wagner_exact, 'TMPFIG': tmp})
shutil.copy(os.path.join(tmp, 'fig_kernel.pdf'), os.path.join(FIG, 'fig_kernel_exact.pdf')); shutil.rmtree(tmp)
print("wrote deconv_indicial_exact.png, fig_kernel_exact.pdf")
print("\nDONE")
