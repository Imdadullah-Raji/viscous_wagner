#!/usr/bin/env python3
"""POST-HOC diagnostic for V-k2 (NOT the blind score; vk2_check.py is). 2026-12-10.
Same model as predict_sin_pitch.py but with the pitch-kernel tail 1 < u <= 4.9 replaced by the dt-checked P1-h deconvolution
(pitch_B_P1h.npz, as used by the P4 blind prediction), and B(u > 4.9) held flat.  Asks: is the V-k2 miss the P1 tail dt bias?
Run: cd moving_airfoil && python3 analysis/vk2_posthoc.py
"""
import os, glob, numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'predict_sin_pitch.py')).read()
src = src.split('# first harmonic over the last 4 full periods')[0]
exec(src)                                           # builds t, s, w, m, Ac, B, th1, th2, conv, CL (frozen kernels)
ph = np.load(os.path.join(H_, 'pitch_B_P1h.npz'))
CLf = CL.copy()
def run(Bk): return m * th1 + conv(Ac, th1) + conv(Bk, th2)
Bh = np.where(U <= 1.0, B, np.interp(U, ph['nodes'], ph['B_half']))          # flat beyond 4.9
Bb = np.where(U <= 1.0, B, np.interp(U, ph['nodes'], ph['B_base']))          # same nodes, base dt (isolates node/flat effect)
R = os.path.dirname(H_); a = np.loadtxt(f'{R}/pitch/pitch_mid_sin_k2/postProcessing/forceCoeffs/0/forceCoeffs.dat')
tc, cl = a[:, 0], a[:, 3]; pk = np.abs(cl[tc >= 0.1]).max(); sc = tc - 0.1
nP = 6; win = (sc >= 2 * T) & (sc <= nP * T)
def harm(y):
    S = sc[win]; M = np.column_stack([np.ones_like(S), np.sin(w * S), np.cos(w * S), np.sin(2*w*S), np.cos(2*w*S)])
    c = np.linalg.lstsq(M, y[win], rcond=None)[0]; z = c[1] + 1j * c[2]; return abs(z), np.degrees(np.angle(z))
am, pm = harm(cl)
print(f"measured: amplitude {am:.5e} phase {pm:+.2f}")
for lab, y in (('frozen (base P1 tail)', CLf), ('P1-h tail (dt-checked)', run(Bh)), ('base P1 at P1-h nodes', run(Bb))):
    yi = np.interp(tc, t, y); e = np.abs(yi - cl)[tc >= 0.1]; a_, p_ = harm(yi)
    e14 = np.abs(yi - cl)[(tc >= 1) & (tc <= 4)].max(); e5 = np.abs(yi - cl)[tc >= 5].max()
    print(f"{lab:24s} amp err {100*(a_/am-1):+5.2f} %  phase err {p_-pm:+5.2f} deg  max|err| {100*e.max()/pk:5.2f} % "
          f"(t 1-4: {100*e14/pk:.2f}, t>=5: {100*e5/pk:.2f})")
