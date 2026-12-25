#!/usr/bin/env python3
"""Post-hoc drag-tilt term for the quarter-chord blind tests (verdicts unchanged; predictions are frozen and not edited).

For a motion containing a translation of mid-chord, the fixed-axis lift equals the wind-axis lift plus
C_D0 * (w0 - theta) = C_D0 * [hdot + (1/2 - x_p) thetadot]  (small angles).  The plunge kernel was built from wind-axis
plunge lift, so the frozen predictions omit this term.  Here it is added with C_D0 = pre-motion drag of the T_p = 1 plunge
ramp at each Re, and the error is re-scored with the fixed 2 % rule.
Run: python3 drag_tilt_blind.py   (from analysis/cross_re)
"""
import os, glob, numpy as np
M = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
def forces(case):
    rows = []
    for f in sorted(glob.glob(f'{case}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda s: float(s.split('/')[-2])):
        rows.append(np.loadtxt(f, comments='#', usecols=(0, 2, 3)))
    a = np.vstack(rows); a = a[np.argsort(a[:, 0], kind='stable')]
    _, ix = np.unique(a[::-1, 0], return_index=True); return a[::-1][ix]
CASES = {  # Re: (prediction, CFD scored record, plunge twin for C_D0)
    100:  (f'{M}/re100/analysis/blind/prediction_PR1-x25.dat', f'{M}/re100/analysis/blind/score_PR1x25.npz', f'{M}/re100/results_B/HR1'),
    500:  (f'{M}/analysis/pitch/prediction_P4.dat', f'{M}/analysis/pitch/score_P4.npz', f'{M}/matrix_cfdtest/plunge_da0.5_Tp1'),
    1000: (f'{M}/re1000/analysis/blind/prediction_PR1-x25.dat', f'{M}/re1000/analysis/blind/score_PR1x25.npz', f'{M}/re1000/results_B/HR1')}
out = {}
for Re, (pf, sf, tw) in CASES.items():
    P = np.loadtxt(pf); tp, th, ck = P[:, 0], P[:, 1], P[:, 2]
    z = np.load(sf); t, cl = z['t'], z['cl']
    a = forces(tw); pre = (a[:, 0] > 0.05) & (a[:, 0] < 0.1); CD0 = a[pre, 1].mean()
    thd = np.gradient(th, tp)
    corr = ck + CD0 * 0.25 * thd                      # x_p = 1/4: hdot_mid = (1/2 - 1/4) thetadot
    w = (t >= 0.1) & (t <= 5.0); tw_, cw = t[w], cl[w]; pk = np.abs(cw).max()
    e0 = cw - np.interp(tw_, tp, ck); e1 = cw - np.interp(tw_, tp, corr)
    # fit of the miss to thetadot (coefficient that would close it)
    g = np.interp(tw_, tp, thd); r = tw_ <= 1.1; c = np.dot(e0[r], g[r]) / np.dot(g[r], g[r])
    print(f'Re {Re:5d}: C_D0 {CD0:.4f}  C_D0/4 {CD0/4:.4f}  fitted miss coeff {c:.4f}   '
          f'max err {np.abs(e0).max()/pk*100:.2f} % -> {np.abs(e1).max()/pk*100:.2f} % of peak')
    out[f't_{Re}'] = tw_; out[f'cfd_{Re}'] = cw; out[f'pred_{Re}'] = np.interp(tw_, tp, ck); out[f'corr_{Re}'] = np.interp(tw_, tp, corr)
    out[f'CD0_{Re}'] = CD0; out[f'coef_{Re}'] = c
np.savez(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'drag_tilt_blind.npz'), **out)
