#!/usr/bin/env python3
"""Linear-range test, phase 1 (LINEAR_RANGE_DESIGN.md), 2026-12-07.

Run: ramps at 2, 4, 8 deg for T_p = 0.1 and 1 (E800, t0 = 0.1, to t = 40) + the 1 deg T_p = 0.1 homogeneity run.
Model (frozen): L_lin = k L_0.5(t) + A * r,  k = da/0.5,  r = alpha_dot_da - k alpha_dot_0.5,  alpha = atan(tan(da) S).
  A = m delta + A_c from analysis/deconv/A.dat (per radian).  The atan correction A*r integrates to zero at t -> inf.
Output: C_L in wind axes (plunge_data.lift convention), metrics e_peak / e_trans / e_final, the e ~ da^2 ladder,
da_max(eps), the L3 shape test (Hammerstein vs Wiener), and figs/linear_range.pdf.
"""
import numpy as np, math, os, glob
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import plunge_data as P
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, '..')
FIG = os.environ.get('FIG_OUT') or os.path.join(HERE, 'figs')
T0, DT, TMAX = 0.1, 2.5e-4, 40.0
g = np.arange(0, TMAX + DT / 2, DT)

# kernel
hdr = open(os.path.join(HERE, 'deconv', 'A.dat')).read().split('\n')[1]
M = float(hdr.split('m =')[1].split()[0])
Ad = np.loadtxt(os.path.join(HERE, 'deconv', 'A.dat')); Acg = np.interp(g, Ad[:, 0], Ad[:, 1])

def S(t, Tp): return P.s_sd(t, Tp)
def alpha(da, Tp):
    V = math.tan(math.radians(da)); s, sd = S(g, Tp)
    return np.arctan(V * s), V * sd / (1 + (V * s)**2)        # alpha, alpha_dot
from scipy.signal import fftconvolve
def conv(f): return M * f + fftconvolve(Acg, f)[:len(g)] * DT  # A * f

def lift(src, da, Tp):
    t, cd, cl = P.raw(src); th = np.arctan(math.tan(math.radians(da)) * S(t, Tp)[0])
    L = (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
    assert t[-1] >= TMAX - 1e-9, (src, t[-1])
    return np.interp(g, np.r_[0, t], np.r_[L[0], L])

REF = {0.1: P.RUNS[0.1], 1.0: P.RUNS[1.0]}
RUNS = {(1, 0.1): 'matrix_cfdtest/plunge_da1_Tp0.1/postProcessing'}
for tp in (0.1, 1):
    for da in (2, 4, 8): RUNS[(da, float(tp))] = f'linrange/plunge_da{da}_Tp{tp}/postProcessing'

out = {}
print(f"kernel: m = {M:.4f}, A_c(inf) = {Acg[-1]:.4f}\n")
print("e_peak: at the ramp peak, rel. to peak.  e_end: max|E| for u in [-Tp/2, 0.2] (added-mass decay window); e_build: max E for")
print("u in [0.2, 5] (circulatory build-up); e_trans: max|E| after the ramp (design def.); e_final: t = 39-40.  All but e_peak rel. to final lift.")
print("u50/u90: age at which E first reaches 50/90 % of its final value.  static: steady sweep ell_re500 (6000 it) vs k * steady(0.5).")
print(f"{'Tp':>4} {'da':>3} | {'e_peak%':>8} {'e_end%':>7} {'e_build%':>9} {'at u':>5} {'e_trans%':>9} {'e_final%':>9} {'static%':>8} | {'u50':>5} {'u90':>5} | {'atan corr %':>11}")
for (da, tp), src in sorted(RUNS.items(), key=lambda kv: (kv[0][1], kv[0][0])):
    k = da / 0.5; L05 = lift(REF[tp], 0.5, tp); L = lift(src, da, tp)
    _, ad = alpha(da, tp); _, a05 = alpha(0.5, tp); corr = conv(ad - k * a05)
    Ll = k * L05 + corr; E = L - Ll
    fin = Ll[g >= 39].mean(); ramp = (g >= T0) & (g <= T0 + tp); ip = np.where(ramp)[0][np.argmax(Ll[ramp])]
    e_peak = E[ip] / Ll[ip]
    post = g > T0 + tp; it = np.where(post)[0][np.argmax(np.abs(E[post]))]; e_trans = E[it] / fin
    e_final = E[g >= 39].mean() / fin
    uu = g - T0 - tp / 2; wb = (uu >= 0.2) & (uu <= 5); ib = np.where(wb)[0][np.argmax(E[wb])]; e_build = E[ib] / fin
    we = (uu >= -tp / 2) & (uu <= 0.2); e_end = E[we][np.argmax(np.abs(E[we]))] / fin
    rel = E / e_final / fin; u50 = uu[np.where((uu > 1) & (rel >= 0.5))[0][0]]; u90 = uu[np.where((uu > 1) & (rel >= 0.9))[0][0]]
    out[(da, tp)] = dict(E=E, Ll=Ll, L=L, fin=fin, e_peak=e_peak, e_trans=e_trans, u_trans=g[it] - T0 - tp / 2,
                         e_final=e_final, e_build=e_build, u_build=uu[ib], e_end=e_end, u50=u50, u90=u90, corr=np.abs(corr).max() / fin)
    st = ''
    f = glob.glob(os.path.join(ROOT, '..', 'static_airfoil/zero_thickness_plate/ell_re500', f'steady_aoa{da}/postProcessing/forceCoeffs/0/forceCoeffs.dat'))
    if f:
        cl = np.loadtxt(f[0])[-1, 3]; cl05 = 0.0430566706; st = f"{(cl / (k * cl05) - 1) * 100:+8.2f}"
    print(f"{tp:4} {da:3} | {e_peak*100:+8.3f} {e_end*100:+7.3f} {e_build*100:+9.3f} {uu[ib]:5.2f} {e_trans*100:+9.3f} {e_final*100:+9.3f} {st:>8} | {u50:5.2f} {u90:5.2f} | {out[(da,tp)]['corr']*100:11.3f}")

print("\ndoubling ratios (2->4, 4->8); pure cubic = 4:")
for tp in (0.1, 1.0):
    for key in ('e_peak', 'e_end', 'e_build', 'e_final'):
        v = [out[(d, tp)][key] for d in (2, 4, 8)]
        print(f"  Tp={tp:3} {key:8s} {v[1]/v[0]:6.2f} {v[2]/v[1]:6.2f}")

print("\nda_max(eps), log-log interpolation of |e| between 2, 4, 8 deg (below 2 deg: |e| = c da^2 from the 2 deg point):")
EPS = (0.01, 0.02, 0.05); DAX = {}
def damax(v, eps):
    d = np.array([2., 4, 8]); a = np.abs(np.array(v))
    if a[0] >= eps: return 2 * math.sqrt(eps / a[0])
    for i in range(2):
        if a[i] < eps <= a[i + 1]:
            return math.exp(np.interp(math.log(eps), np.log(a[i:i + 2]), np.log(d[i:i + 2])))
    return float('inf')
for tp in (0.1, 1.0):
    for key in ('e_peak', 'e_end', 'e_build', 'e_final'):
        v = [out[(d, tp)][key] for d in (2, 4, 8)]; DAX[(tp, key)] = [damax(v, e) for e in EPS]
        print(f"  Tp={tp:3} {key:8s} " + "  ".join(f"{int(e*100)}%: {'>8' if x == float('inf') else f'{x:.1f}'}" for e, x in zip(EPS, DAX[(tp, key)])))

# ---- L3 shape: measured E(t) vs Hammerstein (static map on alpha, then A) and Wiener (A, then static map)
print("\nshape of the nonlinear residual E(t)/E(40): rms misfit after t0+Tp (Hammerstein vs Wiener)")
SH = {}
for (da, tp) in ((4, 0.1), (8, 0.1), (4, 1.0), (8, 1.0)):
    o = out[(da, tp)]; al, ad = alpha(da, tp)
    H = conv(3 * al**2 * ad); W = o['Ll']**3
    H = H / H[g >= 39].mean(); W = W / W[g >= 39].mean(); e = o['E'] / o['E'][g >= 39].mean()
    m = g > T0 + tp; SH[(da, tp)] = (e, H, W)
    print(f"  Tp={tp:3} da={da}: Hammerstein {np.sqrt(np.mean((e[m]-H[m])**2)):.3f}   Wiener {np.sqrt(np.mean((e[m]-W[m])**2)):.3f}"
          f"   E(peak of ramp)/E(40) meas {e[(g>=T0)&(g<=T0+tp)].max():.2f} H {H[(g>=T0)&(g<=T0+tp)].max():.2f} W {W[(g>=T0)&(g<=T0+tp)].max():.2f}")
print("\n  E/da^3 collapse (cubic dominance), value at t = 40 and at u = 1, per rad^3:")
for tp in (0.1, 1.0):
    for d in (2, 4, 8):
        E = out[(d, tp)]['E']; r3 = math.radians(d)**3
        print(f"    Tp={tp:3} da={d}: E(40)/a^3 = {E[g>=39].mean()/r3:8.2f}   E(u=1)/a^3 = {np.interp(1+T0+tp/2, g, E)/r3:8.2f}")

# ---- figure
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 9, 'legend.fontsize': 7, 'lines.linewidth': 1.3,
                     'savefig.bbox': 'tight', 'axes.grid': True, 'grid.alpha': 0.25})
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
d = np.array([2, 4, 8])
for tp, mk in ((0.1, 'o'), (1.0, 's')):
    for key, col in (('e_peak', 'C0'), ('e_end', 'C2'), ('e_build', 'C1'), ('e_final', 'C3')):
        if tp == 1.0 and key in ('e_peak', 'e_end'): continue
        ax[0].loglog(d, [abs(out[(x, tp)][key]) * 100 for x in d], marker=mk, color=col, ls='-' if tp == 0.1 else '--',
                     label=f"{dict(e_peak='ramp peak', e_end='ramp end', e_build='build-up', e_final='final')[key]}, $T_p={tp:g}$")
dd = np.linspace(1, 9, 50); ax[0].loglog(dd, 100 * 12.8 / 4.935 * np.radians(dd)**2, 'k:', lw=0.9, label=r'static $|a_3/a_1|\alpha^2$')
for e in (1, 2, 5): ax[0].axhline(e, color='grey', lw=0.5)
ax[0].axhspan(0.01, abs(out[(1, 0.1)]['e_end']) * 100, color='grey', alpha=0.15, lw=0, label='1° run: repeatability floor of $e_{end}$')
ax[0].set_xlabel(r'$\Delta\alpha$ (deg)'); ax[0].set_ylabel('|error| (%)'); ax[0].legend(); ax[0].set_title('(a) error against amplitude')
ax[0].set_xticks([2, 4, 8]); ax[0].set_xticklabels(['2', '4', '8'])
for i, tp in enumerate((0.1, 1.0)):
    a = ax[1 + i]
    for x, col in ((2, 'C2'), (4, 'C0'), (8, 'C3')):
        o = out[(x, tp)]; a.plot(g - T0 - tp / 2, o['E'] / o['fin'] * 100, col, label=fr'$\Delta\alpha={x}^\circ$')
    a.set_ylim(-12, 5)
    a.set_xscale('symlog', linthresh=0.1); a.set_xlim(-tp / 2, 40); a.set_xlabel('$u$')
    a.set_ylabel(r'$(C_L - C_{L,\mathrm{lin}})/C_{L,\mathrm{lin}}(\infty)$ (%)'); a.legend(); a.set_title(f'({"bc"[i]}) nonlinear residual, $T_p={tp:g}$')
fig.tight_layout(); os.makedirs(FIG, exist_ok=True); fig.savefig(os.path.join(FIG, 'linear_range.pdf')); plt.close(fig)
print("\nwrote", os.path.join(FIG, 'linear_range.pdf'))
