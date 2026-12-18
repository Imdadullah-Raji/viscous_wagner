#!/usr/bin/env python3
"""Added-mass weight m: free fit vs m held fixed, Re 500 and Re 1000 side by side (2026-12-16).

Repeats the Re 500 test of DECONVOLUTION_REPORT.md §10 (report_figs.py `fitm`) on both Reynolds numbers with each
one's own deconvolution machinery (Re 500: analysis/deconvolve.py; Re 1000: re1000/analysis/deconv5_re1000.py),
its own chosen lambda, and the same rows/weights/penalty.  With m fixed, only A_c is fitted:
    min  sum_runs |W (Y - m G0 - G1 A_c)|^2 + lam |D1 A_c|^2.
Reported per m: rel rms misfit of each run (fit to all five), the blind T_p = 0.5 score (fit to the other four at the
same fixed m), the early impulse I(0.02) = m + int_0^0.02 A_c, and A_c at a few u.  Also each run's preferred m
(minimum of its own misfit curve, all-five fit) and the m that minimises the total weighted misfit.
Run: cd re1000/analysis && python3 m_fixed_compare.py
"""
import io, contextlib, math, os, sys, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); A500 = os.path.normpath(os.path.join(HERE, '../../analysis'))

def load(path, extra_path):
    sys.path[:0] = extra_path; sys.argv = ['x']
    src = open(path).read().split('rep = []')[0]
    g = {'__file__': path, '__name__': 'imp'}
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        exec(src, g)
    return g

def machinery(g, runs, lam):
    G, Y, W, D, NODES = g['G'], g['Y'], g['WROW'], g['D'], g['NODES']
    def fitm(rr, mf):
        A = np.vstack([W[:, None] * G[T][:, 1:] for T in rr] + [math.sqrt(lam) * D[:, 1:]])
        b = np.concatenate([W * (Y[T] - mf * G[T][:, 0]) for T in rr] + [np.zeros(len(D))])
        return np.r_[mf, np.linalg.lstsq(A, b, rcond=None)[0]]
    def fitfree(rr):
        A = np.vstack([W[:, None] * G[T] for T in rr] + [math.sqrt(lam) * D])
        b = np.concatenate([W * Y[T] for T in rr] + [np.zeros(len(D))])
        return np.linalg.lstsq(A, b, rcond=None)[0]
    def err(T, c):
        r = W * (G[T] @ c - Y[T]); return math.sqrt((r @ r) / ((W * Y[T]) @ (W * Y[T])))
    def tot(c, rr):
        return sum(((W * (G[T] @ c - Y[T])) ** 2).sum() for T in rr)
    def I(c, u0):
        uu = np.linspace(0, u0, 4001); return c[0] + np.trapz(np.interp(uu, NODES, c[1:]), uu)
    return fitm, fitfree, err, tot, I, NODES

print("building Re 500 and Re 1000 design matrices ...", file=sys.stderr)
g5 = load(os.path.join(A500, 'deconvolve.py'), [A500])
fz5 = np.load(os.path.join(A500, 'deconv/fit.npz')); lam5 = float(fz5['lam'])
g10 = load(os.path.join(HERE, 'deconv5_re1000.py'), [HERE, A500])
fz10 = np.load(os.path.join(HERE, 'deconv_5run/fit.npz')); lam10 = float(fz10['lam'])
CASES = [('Re 500', g5, sorted(g5['RUNS']), lam5), ('Re 1000', g10, sorted(g10['SRC']), lam10)]

MS = np.round(np.r_[np.linspace(1.40, 1.75, 15), math.pi / 2], 6); MS = np.unique(MS)
MF = np.linspace(1.45, 1.75, 61)                       # fine grid for the preferred m of each run
U = (0.02, 0.05, 0.1, 0.25, 0.5, 1)
out, rep = {}, []
def say(s=""): print(s, flush=True); rep.append(s)
for name, g, runs, lam in CASES:
    fitm, fitfree, err, tot, I, NODES = machinery(g, runs, lam)
    train = [T for T in runs if T != 0.5]
    cf = fitfree(runs); cf4 = fitfree(train)
    say(f"\n=== {name}: lambda {lam:.1e}; runs {runs}; free fit m = {cf[0]:.4f}")
    say("rel rms misfit x 1e-4 (all-five fit) | blind T_p 0.5 (4-run fit) | I(0.02) | A_c(u) at u = " + " ".join(f"{u:g}" for u in U))
    hdr = "   m held      " + " ".join(f"Tp={T:<5g}" for T in runs) + "   blind0.5   I(.02)   " + " ".join(f"{u:>6g}" for u in U)
    say(hdr)
    def row(label, c, c4):
        say(f"  {label:11s} " + " ".join(f"{err(T, c)*1e4:8.1f}" for T in runs) + f"   {err(0.5, c4)*1e4:7.1f}   {I(c, .02):.4f}   "
            + " ".join(f"{np.interp(u, NODES, c[1:]):6.3f}" for u in U))
    row(f"free {cf[0]:.3f}", cf, cf4)
    E = []
    for mf in MS:
        c = fitm(runs, mf); c4 = fitm(train, mf); E.append([err(T, c) for T in runs] + [err(0.5, c4)])
        row(("pi/2 1.571" if abs(mf - math.pi / 2) < 1e-6 else f"{mf:.3f}"), c, c4)
    # preferred m per run, and total-misfit optimum, on the fine grid
    EF = np.array([[err(T, fitm(runs, mf)) for T in runs] for mf in MF])
    TOT = np.array([tot(fitm(runs, mf), runs) for mf in MF])
    pref = {T: MF[np.argmin(EF[:, j])] for j, T in enumerate(runs)}
    say("preferred m per run (min of its own misfit): " + "  ".join(f"Tp={T:g}: {pref[T]:.3f}" for T in runs)
        + f";  total-misfit optimum {MF[np.argmin(TOT)]:.3f};  range {min(pref.values()):.3f}-{max(pref.values()):.3f}")
    cpi = fitm(runs, math.pi / 2)
    say(f"m = pi/2 vs free: total weighted misfit ratio {tot(cpi, runs)/tot(cf, runs):.3f};  "
        f"I(0.02) {I(cpi,.02):.4f} vs {I(cf,.02):.4f};  excess of I(0.02) over inviscid 1.6339: {I(cpi,.02)-1.6339:+.4f}")
    out[name] = dict(MS=MS, E=np.array(E), runs=runs, m=cf[0], MF=MF, EF=EF, pref=pref)

# figure: misfit vs fixed m, both Re, same axes
CAT = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']
fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.9), sharey=True, constrained_layout=True)
for a, (name, d) in zip(ax, out.items()):
    for j, T in enumerate(d['runs']):
        a.semilogy(d['MF'], d['EF'][:, j], color=CAT[j], lw=1.6, label=f'T$_p$ = {T:g}')
    a.axvline(math.pi / 2, color='#1f1f1f', lw=1, ls=(0, (4, 3))); a.axvline(d['m'], color='#8a8a8a', lw=0.8)
    tr = a.get_xaxis_transform(); a.text(math.pi / 2 - 0.004, 0.03, 'π/2', ha='right', fontsize=8, transform=tr); a.text(d['m'] + 0.004, 0.03, f'free {d["m"]:.3f}', fontsize=8, color='#6b6b6b', transform=tr)
    a.set_title(f'({"ab"[list(out).index(name)]}) {name}', loc='left', fontsize=10); a.set_xlabel('added-mass weight m, held fixed')
    a.grid(alpha=0.25, lw=0.6); a.spines[['top', 'right']].set_visible(False)
ax[0].set_ylabel('relative rms misfit (fit to all five ramps)'); ax[1].legend(fontsize=8, loc='upper right', ncol=1, frameon=False)
fig.savefig(os.path.join(HERE, 'm_fixed_compare.png'), dpi=150)
open(os.path.join(HERE, 'm_fixed_compare.out'), 'w').write("\n".join(rep) + "\n")
