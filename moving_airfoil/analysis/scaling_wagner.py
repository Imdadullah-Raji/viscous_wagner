#!/usr/bin/env python3
"""Early- and late-time scaling of the viscous indicial response against the exact Wagner function (2026-12-07).

EARLY  (u <~ 1): the circulatory kernel A_c(u) from the R5 rate-step readings (u < 0.05) and the ramp kernel
       deconv/A.dat (u >= 0.05), normalised by the unbounded-domain lift slope a1_inf (1/R extrapolation of the
       R = 30, 100, 300 steady solutions).  Wagner: phi(s) = 1/2 + s/8 + O(s^2), s = 2u.
LATE   (u >~ 1): lift deficit D(u) = 1 - C_L/C_L,steady after the T_p = 0.5 ramp on E800 (R = 30), R100 and R300,
       each against the steady lift of ITS OWN domain; u from the middle of the ramp.  Wagner: 1 - phi -> 1/s.
       Domain correction is first order in u/R; D extrapolated to R = inf by Richardson in 1/R (R100, R300), checked
       against a joint fit of the correction and a 3-point 1/R, 1/R^2 fit (2026-12-07).
Prints every number quoted in sec_late.tex (subsections R100 + scaling); writes reports/paper/figs/scaling.pdf.
"""
import numpy as np, math, os, sys
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import plunge_data as P
from wagner_exact import phi
HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.environ.get('FIG_OUT') or os.path.join(HERE, '..', 'reports', 'paper', 'figs')

A1 = {30: 4.9349, 100: 4.9772, 300: 4.9894}; A1INF = 4.9955          # steady lift slope by domain radius, per rad
CLS = {30: 0.0430566706, 100: 0.0434261437, 300: 0.0435320953}                           # steady C_L at 0.5 deg
REC = {30: 'matrix/plunge_da0.5_Tp0.5/postProcessing', 100: 'domain/plunge_da0.5_Tp0.5_R100/postProcessing',
       300: 'domain/plunge_da0.5_Tp0.5_R300/postProcessing'}
TP, T0 = 0.5, 0.1
DW = lambda u: 1 - phi(2 * np.asarray(u, float))

# ------------------------------------------------------------------ early: rate-step readings + ramp kernel
sys.argv = [sys.argv[0]]
src = open(os.path.join(HERE, 'early_kernel.py')).read().split('# ---------------------------------------------------------------- part 1')[0]
g = {'__file__': os.path.join(HERE, 'early_kernel.py'), '__name__': 'ek'}; cwd = os.getcwd(); os.chdir(HERE); exec(src, g); os.chdir(cwd)
case, da, tau, dt = g['RS']['R5']; t5, L5 = g['rs_lift'](case, da, tau); xd0 = math.tan(math.radians(da)) / 0.5
def reading(u):
    h = max(dt, tau / 20); tc = np.asarray(u) + T0 + tau / 2
    return (np.interp(tc + h, t5, L5) - np.interp(tc - h, t5, L5)) / (2 * h) / xd0
Ad = np.loadtxt(os.path.join(HERE, 'deconv', 'A.dat'))
def Ac(u):
    u = np.asarray(u, float); return np.where(u < 0.05, reading(u), np.interp(u, Ad[:, 0], Ad[:, 1]))

print("EARLY TIME")
ue = np.geomspace(0.0075, 0.02, 60); M = np.column_stack([ue**-0.5, np.ones_like(ue)])
(a, b), *_ = np.linalg.lstsq(M, reading(ue), rcond=None)
print(f"  viscous fit on [0.0075, 0.02]: A_c = {a:.3f}/sqrt(u) {b:+.3f}   max rel misfit {np.abs(M@[a,b]/reading(ue)-1).max()*100:.1f}%")
for s in (1e-3, 1e-2, 0.1): print(f"  Wagner (phi(s)-1/2)/s at s={s}: {(float(phi(s))-0.5)/s:.5f}   (1/8 = 0.125)")
uu = np.geomspace(0.0075, 3, 4000); r = Ac(uu) / A1INF - phi(2 * uu)
cr = [float(uu[i] - r[i] * (uu[i+1] - uu[i]) / (r[i+1] - r[i])) for i in np.where(np.sign(r[:-1]) != np.sign(r[1:]))[0]]
print(f"  normalised (A_c/a1_inf vs phi(2u)) crossings at u = {', '.join(f'{c:.3f}' for c in cr)}")
for x in (0.0075, 0.01, 0.02, 0.05, 0.07, 0.1, 0.2, 0.36, 0.5, 1.0):
    v = float(Ac(x)) / A1INF; w = float(phi(2 * x)); print(f"  u={x:<6} A_c/a1inf={v:.3f}  phi(2u)={w:.3f}  ratio {v/w:.3f}")
from scipy.optimize import curve_fit as _cf
print("  early-rise forms on [0.0075, 0.02] (R5 readings; E800, boundary layer 1.7-2.8 wall cells):")
FORMS = {'a/sqrt(u)+b (singular)': (lambda u, a, b: a / np.sqrt(u) + b, (0.4, 0)),
         'a u^-p + b (singular)': (lambda u, a, p, b: a * u**-p + b, (0.4, 0.5, 0)),
         'b + c/(1+u/u0) (finite)': (lambda u, b, c, u0: b + c / (1 + u / u0), (1.5, 5, 0.01)),
         'b + c exp(-u/u0) (finite)': (lambda u, b, c, u0: b + c * np.exp(-u / u0), (1.9, 4, 0.01))}
FP = {}
for nm, (f, p0) in FORMS.items():
    pp, _ = _cf(f, ue, reading(ue), p0=p0, maxfev=50000); FP[nm] = pp
    print(f"    {nm:28s} max err {np.abs(f(ue, *pp) / reading(ue) - 1).max()*100:.2f}%  params {np.round(pp, 4)}  A_c(1e-9) = {f(np.array([1e-9]), *pp)[0]:.3g}")
imin = np.argmin(Ac(np.geomspace(0.03, 0.2, 400))); umin = np.geomspace(0.03, 0.2, 400)[imin]
print(f"  minimum A_c = {float(Ac(umin)):.3f} at u = {umin:.3f}: normalised {float(Ac(umin))/A1INF:.3f} vs Wagner {float(phi(2*umin)):.3f}")

# ------------------------------------------------------------------ late: deficit on two domains
print("\nLATE TIME")
D = {}
for R, s in REC.items():
    t, cd, cl = P.raw(s); th = np.arctan(math.tan(math.radians(0.5)) * P.s_sd(t, TP)[0])
    L = (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2; u = t - T0 - TP / 2
    D[R] = (u, 1 - L / CLS[R])
    print(f"  R={R}: runs to t={t[-1]:.1f}; mean C_L over t=90-100 vs own steady: {L[t>=90].mean()/CLS[R]-1:+.2e}")
uq = D[300][0]; DI = (uq, 1.5 * D[300][1] - 0.5 * np.interp(uq, *D[100]))   # Richardson in 1/R (R100, R300)
print("  domain correction: kappa in D_R = D_inf (1 - kappa u/R), from R100/R300 (image model (1-u^2/R^2) would need ~0):")
print("   " + " ".join(f"u={x}:{(1-q)/(x/100-q*x/300):.2f}" for x in (5, 10, 15, 20, 30, 45, 60)
                     for q in [np.interp(x, *D[100]) / np.interp(x, *D[300])]))
Fq = lambda z: 1 - 0.5975 * z - 0.2814 * z * z      # joint fit over the pairs (30,300), (100,300), (30,100); tail_R300.py
def lexp(x, u, d, e=1.1):
    lo, hi = np.interp(x / e, u, d), np.interp(x * e, u, d)
    return -math.log(hi / lo) / (2 * math.log(e)) if lo > 0 and hi > 0 else float('nan')
ww = np.geomspace(0.3, 300, 3000); dw = DW(ww)
print(f"  {'u':>4} {'D R30':>9} {'D R100':>9} {'D R300':>9} {'D inf':>9} {'D_W':>8} {'uD inf':>7} {'uD_W':>6} {'p R300':>7} {'p W':>5} {'Dinf/DW':>8} {'spread':>7}")
for x in (1, 2, 3, 5, 10, 20, 30, 40, 60, 80, 90):
    d30, d100, d300, di, w = np.interp(x, *D[30]), np.interp(x, *D[100]), np.interp(x, *D[300]), np.interp(x, *DI), float(DW(x))
    M3 = np.array([[1, 1 / R, 1 / R**2] for R in (30, 100, 300)]); alt = [d300 / Fq(x / 300), np.linalg.solve(M3, [d30, d100, d300])[0]]
    sp = (max(alt + [di]) - min(alt + [di])) / di
    print(f"  {x:4} {d30:9.2e} {d100:9.2e} {d300:9.2e} {di:9.2e} {w:8.4f} {x*di:7.3f} {x*w:6.3f} {lexp(x,*D[300]):7.2f} {lexp(x,ww,dw):5.2f} {di/w:8.3f} {sp*100:6.1f}%")
print("  power-law fits D = c u^-p (least squares in log):")
for lo, hi in ((1, 3), (3, 10), (10, 30), (30, 60)):
    out = []
    for name, (u, d) in (('R100', D[100]), ('R300', D[300]), ('R=inf', DI), ('Wagner', (ww, dw))):
        m = (u >= lo) & (u <= hi) & (d > 0); p, c = np.polyfit(np.log(u[m]), np.log(d[m]), 1)
        out.append(f"{name}: p={-p:.2f} c={math.exp(c):.3f}")
    print(f"    u {lo}-{hi}: " + "   ".join(out))
print(f"  quasi-steady tail D -> (a1/2pi) * 1/(2u): a1/2pi = {A1[100]/(2*math.pi):.3f} (R100), {A1INF/(2*math.pi):.3f} (unbounded)")
u1 = np.array([5, 10, 20, 30, 40, 50, 60, 70, 90]); bb = [np.interp(x, *DI) / float(DW(x)) for x in u1]
print(f"  extrapolated ratio D_inf/D_W: " + " ".join(f"{x}:{v:.3f}" for x, v in zip(u1, bb)))
m = (DI[0] >= 5) & (DI[0] <= 40); print(f"  mean D_inf/D_W over u=5-40: {np.mean(DI[1][m] / DW(DI[0][m])):.3f}")

from scipy.optimize import curve_fit
img = lambda x, k, t1, R: k * (1 / (x + t1) - (x + t1) / R**2)
print("  free-R image fits (R100 CFD vs boundary-free exact Wagner = control):")
for lo, hi in ((3, 25), (5, 30), (3, 40), (5, 60), (3, 80)):
    out = []
    for name, (u, d) in (('R100', D[100]), ('Wagner', (ww, dw))):
        m = (u >= lo) & (u <= hi); p, _ = curve_fit(img, u[m], d[m], p0=(0.5, 1, 100), maxfev=50000)
        out.append(f"{name}: R={abs(p[2]):.0f} k={p[0]:.3f}")
    print(f"    u {lo}-{hi}: " + "   ".join(out))

# ------------------------------------------------------------------ figure
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'legend.fontsize': 7, 'lines.linewidth': 1.3,
                     'savefig.bbox': 'tight', 'axes.grid': True, 'grid.alpha': 0.25})
fig, ax = plt.subplots(1, 3, figsize=(12, 3.5))
w = np.geomspace(0.0075, 3, 600)
ax[0].semilogx(w, Ac(w) / A1INF, 'k', lw=2, label=r'viscous $A_c/a_{1,\infty}$')
ax[0].semilogx(w, phi(2 * w), 'C3', label=r'Wagner $\phi(2u)$')
we = np.geomspace(0.0075, 0.05, 100); ax[0].semilogx(we, (a / np.sqrt(we) + b) / A1INF, 'C0--', label=fr'${a:.3f}/\sqrt{{u}}{b:+.3f}$ (fit, singular)')
fb, fc, fu = FP['b + c/(1+u/u0) (finite)']; ax[0].semilogx(we, (fb + fc / (1 + we / fu)) / A1INF, 'C2-.', label=r'$b+c/(1+u/u_0)$ (fit, finite)')
ws = np.geomspace(0.0075, 0.6, 100); ax[0].semilogx(ws, 0.5 + ws / 4, 'C3:', label=r'$1/2+s/8$, $s=2u$')
for c in cr: ax[0].axvline(c, color='grey', lw=0.6, ls=':')
ax[0].set_ylim(0.3, 1.0); ax[0].set_xlabel('$u$'); ax[0].legend(loc='upper center'); ax[0].set_title('(a) early time: normalised kernel')
w = np.geomspace(0.5, 90, 500)
for R, col, lw in ((30, 'C7', 1.0), (100, 'C0', 1.0), (300, 'k', 1.6)):
    ax[1].loglog(w, np.interp(w, *D[R]), col, lw=lw, label=f'CFD, $R={R}$')
wi = w[w <= 60]; ax[1].loglog(wi, np.interp(wi, *DI), 'C2', ls='--', lw=1.6, label=r'CFD, $R\to\infty$ (extrap.)')
ax[1].loglog(w, DW(w), 'C3', label='Wagner, exact'); ax[1].loglog(w, 1 / (2 * w), 'C3', ls=':', lw=0.8, label=r'$1/(2u)$')
ax[1].set_ylim(1e-3, 0.6); ax[1].set_xlabel('$u$'); ax[1].set_ylabel(r'$D(u)$'); ax[1].legend(); ax[1].set_title('(b) late time: lift deficit')
for R, col, lw in ((30, 'C7', 1.0), (100, 'C0', 1.0), (300, 'k', 1.6)):
    w = np.geomspace(0.7, min(90, 0.8 * R), 400); ax[2].plot(w, np.interp(w, *D[R]) / DW(w), col, lw=lw, label=f'$R={R}$')
w = np.geomspace(0.7, 60, 400); ax[2].plot(w, np.interp(w, *DI) / DW(w), 'C2', ls='--', lw=1.6, label=r'$R\to\infty$ (extrap.)')
ax[2].axhline(A1INF / (2 * math.pi), color='C1', ls='-.', lw=0.9, label=r'$a_{1,\infty}/2\pi$ (quasi-steady)')
ax[2].axhline(1, color='C3', lw=0.8, label='Wagner'); ax[2].set_ylim(0.3, 1.05); ax[2].set_xscale('log')
ax[2].set_xlabel('$u$'); ax[2].set_ylabel(r'$D\,/\,D_W$'); ax[2].legend(loc='lower left'); ax[2].set_title('(c) deficit relative to Wagner')
fig.tight_layout(); fig.savefig(os.path.join(FIG, 'scaling.pdf')); plt.close(fig); print("\nwrote", os.path.join(FIG, 'scaling.pdf'))
