#!/usr/bin/env python3
"""All numbers quoted in FINDINGS.tex, at Re 100, 200, 300, 400, 500, 1000 (2026-12-26).  Needs cross_re_kernels.py run first.
Run: cd moving_airfoil/analysis/cross_re && python3 findings_numbers.py > findings_numbers.txt
"""
import os, sys, glob, math, re as _re, numpy as np
from scipy.special import hankel2
H = os.path.dirname(os.path.abspath(__file__)); MA = os.path.normpath(os.path.join(H, '..', '..')); TH = os.path.join(MA, '..')
ZT = f'{TH}/static_airfoil/zero_thickness_plate'
sys.path.insert(0, os.path.join(MA, 'analysis')); import wagner_exact as we
RES = (100, 200, 300, 400, 500, 1000)
z = np.load(os.path.join(H, 'cross_re_kernels.npz')); U = z['U']; k = z['k']
Ac = {r: z[f'Ac_{r}'] for r in RES}; B = {r: z[f'B_{r}'] for r in RES}; m = {r: float(z[f'm_{r}']) for r in RES}
Ai = {r: Ac[r][-1] for r in RES}; Bi = {r: B[r][-1] for r in RES}; b = 0.5
I = lambda f, x: np.interp(x, U, f)
def row(name, vals, fmt): print(f"{name:34s}" + ' '.join(fmt.format(v) if v is not None and not (isinstance(v, float) and math.isnan(v)) else '   -   ' for v in vals))
print('Re'.ljust(34) + ' '.join(f'{r:>8d}' for r in RES))

print('\n== 1 linearity: cross-convolution max rel mismatch by window; blind HR0.5 rel rms')
CC = {100: f'{MA}/re100/analysis/crossconv_re100*.txt', 200: f'{MA}/re200/analysis/crossconv_re200*.txt',
      300: f'{MA}/re300/analysis/crossconv_re300*.txt', 400: f'{MA}/re400/analysis/crossconv_re400*.txt',
      1000: f'{MA}/re1000/analysis/crossconv_re1000*final*.txt'}
win = {r: [np.nan] * 3 for r in RES}
for r, pat in CC.items():
    fs = sorted(glob.glob(pat))
    if not fs: continue
    w3 = [0, 0, 0]
    for l in open(fs[-1]):
        mm = _re.match(r'(HR\S+)\s+\[\s*([\d.]+),\s*([\d.]+)\)\s+(\S+)\s+(\S+)\s+(\S+)', l)
        if mm:
            lo = float(mm.group(2)); rel = float(mm.group(6)); j = 0 if lo < 2.5 else (1 if lo < 10 else 2); w3[j] = max(w3[j], rel)
    win[r] = w3; print(f'  Re {r}: {fs[-1].split("/")[-1]}')
for j, n in enumerate(('t < 2.5', '2.5 <= t < 10', 't >= 10')): row('  crossconv ' + n, [win[r][j] for r in RES], '{:8.1e}')
BL = {}
for r in (100, 200, 300, 400, 1000):
    t = open(f'{MA}/re{r}/analysis/deconv_5run/report.txt').read(); BL[r] = float(_re.search(r'BLIND prediction of HR0.5 from the four:\s+rel rms ([\d.e+-]+)', t).group(1))
row('  blind HR0.5 rel rms', [BL.get(r) for r in RES], '{:8.2e}')

print('\n== 2 static lift')
ST = {}
for r in (100, 200, 300, 400, 1000):
    ST[r] = np.loadtxt(f'{ZT}/ell_re_scaling/steady_re{r}/lift_coeffs_re{r}.csv', comments='#')[:, :3]
a = np.genfromtxt(f'{ZT}/a3_re500_ell/lift_curve.csv', delimiter=',', skip_header=1); ST[500] = a[:, :3]
sl = {r: ST[r][np.argmin(abs(ST[r][:, 0] - 0.5)), 1] / math.radians(0.5) for r in RES}
row('  slope at 0.5 deg (per rad)', [sl[r] for r in RES], '{:8.3f}')
row('  % of 2 pi', [100 * sl[r] / (2 * math.pi) for r in RES], '{:8.1f}')
s6 = {r: ST[r][np.argmin(abs(ST[r][:, 0] - 6)), 1] / math.radians(6) for r in RES}
row('  secant fall 0.5 -> 6 deg (%)', [100 * (1 - s6[r] / sl[r]) for r in RES], '{:8.2f}')
row('  C_D0', [ST[r][np.argmin(abs(ST[r][:, 0])), 2] for r in RES], '{:8.4f}')
row('  C_D0/4', [ST[r][np.argmin(abs(ST[r][:, 0])), 2] / 4 for r in RES], '{:8.4f}')
row('  C_D0 / A_inf (%)', [100 * ST[r][np.argmin(abs(ST[r][:, 0])), 2] / Ai[r] for r in RES], '{:8.2f}')
# ramp end vs static
import importlib.util
def ramp_end(r):
    if r == 500: return None
    sys.path.insert(0, f'{MA}/re{r}/analysis'); spec = importlib.util.spec_from_file_location(f'cc{r}', f'{MA}/re{r}/analysis/crossconv_re{r}.py')
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    ends = []
    for T, src in mod.SRC.items():
        y, te = mod.lift(src, T, np.array([39.9999])); ends.append(y[0] / mod.STEADY - 1)
    return 100 * np.mean(ends), 100 * (max(ends) - min(ends))
RE_ = {r: ramp_end(r) for r in RES}
row('  ramp C_L(40)/static - 1 (%)', [RE_[r][0] if RE_[r] else None for r in RES], '{:+8.3f}')

print('\n== 3 plunge kernel A_c at u')
for u in (0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 5, 39.9): row(f'  A_c({u})', [I(Ac[r], u) for r in RES], '{:8.3f}')
Aw = we.wagner_c(U); row('  inviscid', [I(Aw, u) for u in (0.01, 0.05, 0.1, 0.25, 0.5, 1, 2, 5, 39.9)], '{:8.3f}')
row('  A_c(39.9)/static slope - 1 (%)', [100 * (Ai[r] / sl[r] - 1) for r in RES], '{:+8.3f}')
uu = np.linspace(0, 0.02, 4001)
I02 = {r: m[r] + np.trapz(np.interp(uu, U, Ac[r]), uu) for r in RES}
Iinv = math.pi / 2 + np.trapz(we.wagner_c(np.linspace(1e-9, 0.02, 4001)), np.linspace(1e-9, 0.02, 4001))
row('  I(0.02) spliced kernel', [I02[r] for r in RES], '{:8.4f}'); print(f'  I_inv(0.02) = {Iinv:.4f}')
DREP = {r: f'{MA}/re{r}/analysis/deconv_5run/report.txt' for r in (100, 200, 300, 400, 1000)}; DREP[500] = f'{MA}/analysis/deconv/report.txt'
for r in RES:   # the report's I(0.02): deconvolved fit at the chosen lambda (stable over lambda)
    l = [x for x in open(DREP[r]) if '<- chosen' in x][0].split(); I02[r] = float(l[3])
row('  I(0.02) deconv fit (report)', [I02[r] for r in RES], '{:8.4f}')
row('  I(0.02) - I_inv', [I02[r] - Iinv for r in RES], '{:8.4f}')
row('  m', [m[r] for r in RES], '{:8.4f}')

print('\n== 4 minimum (from cross_re_numbers.txt) and recovery')
MIN = {}
for l in open(os.path.join(H, 'cross_re_numbers.txt')):
    mm = _re.match(r'Re\s+(\d+): u_min ([\d.]+)\s+A_min ([\d.]+)\s+A_min/A_inf ([\d.]+).*?/A_min ([\d.]+), /A_inf ([\d.]+);\s+1.05 A_min band u/u_min ([\d.]+)-([\d.]+)', l)
    if mm: MIN[int(mm.group(1))] = [float(mm.group(i)) for i in range(2, 9)]
for j, n in enumerate(('u_min', 'A_min', 'A_min/A_inf', 'curv/A_min', 'curv/A_inf', 'band lo', 'band hi')): row('  ' + n, [MIN[r][j] for r in RES], '{:8.4f}')
um = np.array([MIN[r][0] for r in RES]); p = np.polyfit(np.log(RES), np.log(um), 1)
print(f'  u_min fit exponent (6 Re) {p[0]:+.4f}, prefactor {math.exp(p[1]):.3f};  max |fit/data - 1| {np.abs(np.exp(np.polyval(p, np.log(RES)))/um - 1).max()*100:.2f} %')
for a_, b_ in zip(RES[:-1], RES[1:]): print(f'    exponent {a_}->{b_}: {math.log(MIN[b_][0]/MIN[a_][0])/math.log(b_/a_):+.3f}')
p3 = np.polyfit(np.log([100, 500, 1000]), np.log([MIN[r][0] for r in (100, 500, 1000)]), 1)
print(f'  3-point (100/500/1000) law {math.exp(p3[1]):.3f} Re^{p3[0]:.4f} predicts Re 200/300/400: ' + ', '.join(f'{math.exp(np.polyval(p3, math.log(r))):.4f} (data {MIN[r][0]:.4f}, {100*(math.exp(np.polyval(p3, math.log(r)))/MIN[r][0]-1):+.1f} %)' for r in (200, 300, 400)))
X = (0.2, 0.3, 0.5, 1, 2, 3)
sh = np.array([[I(Ac[r], x * MIN[r][0]) / MIN[r][1] for x in X] for r in RES])
print('  collapse A_c/A_min on 0.2 <= u/u_min <= 3: max spread across Re (%):', f'{100*np.max(sh.max(0)/sh.min(0)-1):.2f}')
row('  A_c/A_inf at u = 1', [I(Ac[r], 1) / Ai[r] for r in RES], '{:8.3f}')
row('  A_c/A_inf at u = 5', [I(Ac[r], 5) / Ai[r] for r in RES], '{:8.3f}')

print('\n== 5 pitch kernel')
zc = {}
for r in RES:
    i0 = np.searchsorted(U, 0.005); zc[r] = U[i0:][np.argmax(B[r][i0:] > 0)]
for n, f in (('B(0.005)', lambda r: I(B[r], 0.005)), ('B(0.1)', lambda r: I(B[r], 0.1)), ('B(1)', lambda r: I(B[r], 1)),
             ('zero crossing u', lambda r: zc[r]), ('B_inf', lambda r: Bi[r]), ('B_inf/A_inf', lambda r: Bi[r] / Ai[r]),
             ('B/(3/4 rule) at 39.9', lambda r: Bi[r] / (b / 2 * Ai[r]))):
    row('  ' + n, [f(r) for r in RES], '{:+8.4f}')
print('  B inviscid at 0.005, 0.1, 1:', ' '.join(f'{b/2*I(Aw,u):.3f}' for u in (0.005, 0.1, 1)))
for nm, d in (('zero crossing', zc), ('-B(0.005)', {r: -I(B[r], 0.005) for r in RES}), ('I(0.02)-I_inv', {r: I02[r] - Iinv for r in RES})):
    v = np.array([d[r] for r in RES]); pf = np.polyfit(np.log(RES), np.log(v), 1)
    print(f'  {nm}: local exponents ' + ' '.join(f'{math.log(d[b_]/d[a_])/math.log(b_/a_):+.2f}' for a_, b_ in zip(RES[:-1], RES[1:])) + f';  6-pt fit {pf[0]:+.3f}, max dev {np.abs(np.exp(np.polyval(pf, np.log(RES)))/v-1).max()*100:.1f} %')
LR = {}
for r in (200, 300, 400):
    t = open(f'{MA}/re{r}/analysis/kernels_final/report.txt').read()
    LR[r] = (_re.search(r'chosen lam_rel = ([\d.e+-]+)', t).group(1),
             [float(x) for x in _re.findall(r'joint fit residual \S+: rms ([\d.e+-]+), max ([\d.e+-]+)', t)[0]])
print('  pitch ramp deconvolution Re 200/300/400 (lam_rel, PR1 joint residual rms/max):', LR)

print('\n== 6 frequency response')
CT = (lambda h1, h0: h1 / (h1 + 1j * h0))(hankel2(1, k), hankel2(0, k))
Tpl = 1j * np.pi * k + 2 * np.pi * CT; Tpi = 1j * np.pi * k + 2 * np.pi * CT * (1 + 1j * k / 2)
ph = lambda q: np.degrees(np.angle(q))
def at(q, kk): i = np.argmin(abs(k - kk)); return q[i]
row('  |C^| plunge at k = 0.1', [abs(at(z[f'Ch_pl_{r}'], 0.1)) for r in RES], '{:8.3f}')
sel = k <= 15
kmin = {r: k[sel][np.argmin(abs(z[f'Ch_pl_{r}'][sel]))] for r in RES}
row('  k of min |C^| plunge', [kmin[r] for r in RES], '{:8.2f}'); row('    k u_min', [kmin[r] * MIN[r][0] for r in RES], '{:8.3f}')
kpl = {}
for r in RES:
    p_ = ph(z[f'Ch_pl_{r}']); s = (k > 0.3) & (k < 15); i = np.argmax(s & (p_ > 0))
    kpl[r] = np.interp(0, [p_[i - 1], p_[i]], [k[i - 1], k[i]]) if s[i] and p_[i] > 0 else np.nan
row('  k phase lag -> lead', [kpl[r] for r in RES], '{:8.2f}'); row('    k u_min', [kpl[r] * MIN[r][0] for r in RES], '{:8.3f}')
row('  min|C^| / (A_min/A_inf)', [abs(z[f'Ch_pl_{r}'][sel]).min() / MIN[r][2] for r in RES], '{:8.3f}')
for kk in (0.1, 0.5, 1, 2, 5):
    row(f'  k={kk}: |C_L/w0|/Theod', [abs(at(z[f'Hpl_{r}'], kk)) / abs(at(Tpl, kk)) for r in RES], '{:8.2f}')
    row(f'  k={kk}: |C^ pl|', [abs(at(z[f'Ch_pl_{r}'], kk)) for r in RES], '{:8.2f}')
    row(f'  k={kk}: phase C^ pl', [ph(at(z[f'Ch_pl_{r}'], kk)) for r in RES], '{:+8.0f}')
    row(f'  k={kk}: |C_L/th|/Theod', [abs(at(z[f'Hpi_{r}'], kk)) / abs(at(Tpi, kk)) for r in RES], '{:8.2f}')
    row(f'  k={kk}: |C^ pi|', [abs(at(z[f'Ch_pi_{r}'], kk)) for r in RES], '{:8.2f}')
    row(f'  k={kk}: phase C^ pi', [ph(at(z[f'Ch_pi_{r}'], kk)) for r in RES], '{:+8.0f}')
    row(f'  k={kk}: pitch lag behind plunge', [ph(at(z[f'Ch_pl_{r}'], kk)) - ph(at(z[f'Ch_pi_{r}'], kk)) for r in RES], '{:+8.0f}')
print('  Theodorsen C(k):', ' '.join(f'k={kk}: {abs(at(CT,kk)):.2f}, {ph(at(CT,kk)):+.0f}' for kk in (0.1, 0.5, 1, 2, 5)))
# k at which the plunge lift exceeds Theodorsen
for r in RES:
    q = abs(z[f'Hpl_{r}']) / abs(Tpl); s = (k > 0.5) & (k < 20); i = np.argmax(s & (q > 1))
    print(f'  Re {r}: plunge |C_L/w0| exceeds Theodorsen from k = ' + (f'{k[i]:.2f}' if s[i] and q[i] > 1 else 'never (k < 20)'))

print('\n== 7 moment kernels')
MK = {r: np.load(f'{MA}/analysis/moment/re{r}/kernels_M.npz') for r in RES}
print('  keys:', list(MK[100].keys()))
rep = {r: open(f'{MA}/analysis/moment/re{r}/report.txt').read() for r in RES}
def grab(r, pat, cast=float):
    mm = _re.search(pat, rep[r]); return cast(mm.group(1)) if mm else None
row('  m_M', [grab(r, r'm_M = ([+-]?[\d.]+)\s+\(inviscid') for r in RES], '{:+8.4f}')
row('  n_M', [grab(r, r'n_M = ([+-]?[\d.]+)') for r in RES], '{:+8.4f}')
row('  n_M / (-pi/64) - 1 (%)', [100 * (grab(r, r'n_M = ([+-]?[\d.]+)') / (-math.pi / 64) - 1) for r in RES], '{:+8.1f}')
row('  C_m held-out HR0.5 rel rms', [grab(r, r'held-out HR0.5 from the other four: rel rms ([\d.e+-]+)') for r in RES], '{:8.2e}')
Mh = {r: MK[r]['Mh'] for r in RES}; Mt = {r: MK[r]['Mth'] for r in RES}; uM = {r: MK[r]['u'] for r in RES}
IM = lambda r, f, x: np.interp(x, uM[r], f)
row('  M_h(39.9)', [Mh[r][-1] for r in RES], '{:8.4f}')
# static dC_m/dalpha about mid-chord at 0.5 deg: Cm_mid = 0.5 C_y - Cm_O (CofR = LE, plate fixed, inflow rotated)
def stat_cm(r):
    if r == 500:
        return None
    d = f'{ZT}/ell_re_scaling/steady_re{r}/steady_aoa0.5'
    rows = {}
    for f in sorted(glob.glob(d + '/postProcessing/forceCoeffs/*/forceCoeffs*.dat'), key=lambda f: float(f.split('/')[-2])):
        for x in np.loadtxt(f, comments='#', ndmin=2): rows[int(round(x[0]))] = x
    x = rows[max(rows)]; al = math.radians(0.5); cy = x[3] * math.cos(al) + x[2] * math.sin(al)
    return (0.5 * cy - x[1]) / al
SC = {r: stat_cm(r) for r in RES}
row('  static dC_m/dalpha (0.5 deg)', [SC[r] for r in RES], '{:8.4f}')
row('  x_cp steady = 1/2 - M_h/A_c (39.9)', [0.5 - Mh[r][-1] / Ai[r] for r in RES], '{:8.4f}')
row('  M_th(39.9)', [Mt[r][-1] for r in RES], '{:+8.4f}')
row('  M_th change 20 -> 39.9 (%)', [100 * (Mt[r][-1] / IM(r, Mt[r], 20) - 1) for r in RES], '{:+8.1f}')
row('  M_h(0.005)', [IM(r, Mh[r], 0.005) for r in RES], '{:8.3f}')
row('  A_c(0.005)', [I(Ac[r], 0.005) for r in RES], '{:8.3f}')
row('  x_cp(0.005)', [0.5 - IM(r, Mh[r], 0.005) / I(Ac[r], 0.005) for r in RES], '{:8.3f}')
row('  M_th(0.005)', [IM(r, Mt[r], 0.005) for r in RES], '{:+8.3f}')
for r in RES:
    u_ = uM[r]; s = (u_ >= 0.005) & (u_ <= 2); xc = 0.5 - Mh[r][s] / np.interp(u_[s], U, Ac[r]); i = np.argmin(xc)
    ss = (u_ >= 0.005) & (u_ <= 0.6); imax = np.argmax(Mh[r][ss]); sm = (u_ >= u_[ss][imax]) & (u_ <= 3); imin = np.argmin(Mh[r][sm])
    print(f'  Re {r}: min x_cp {xc[i]:+.3f} at u = {u_[s][i]:.3f} (u_min {MIN[r][0]:.3f});  M_h max at u = {u_[ss][imax]:.3f}, min at u = {u_[sm][imin]:.3f};'
          f'  M_h/M_h(39.9): start {IM(r, Mh[r], 0.005)/Mh[r][-1]:.2f}, dip {Mh[r][sm][imin]/Mh[r][-1]:.2f}')
