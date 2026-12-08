#!/usr/bin/env python3
"""Pitch time-step check (PITCH_DESIGN §4.5): pitch at dt 5e-4 vs 2.5e-4, each minus the plate-frame twin."""
import numpy as np, math, sys
sys.path.insert(0, __import__('os').path.dirname(__file__))
import plunge_data as pd
g, Ltw = pd.lift(pd.RUNS[1.0], 1.0)
def pitch(case):
    t, cd, cl = pd.raw('pitch/%s/postProcessing' % case); return t, cl
runs = {'dt5e-4': pitch('pitch_mid_da0.5_Tp1_bench'), 'dt2.5e-4': pitch('pitch_mid_da0.5_Tp1_dt2.5e-4')}
tq = [0.12, 0.15, 0.2, 0.25, 0.3]
print('%6s %10s %10s %10s %10s %10s %10s %8s' % ('t', 'twin', 'P(5e-4)', 'P(2.5e-4)', 'gap 5e-4', 'gap 2.5e-4', 'd(P)', 'ratio'))
for t in tq:
    tw = np.interp(t, g, Ltw); thd = math.radians(pd.DA) * pd.s_sd(np.array(t), 1.0)[1]
    a = np.interp(t, *runs['dt5e-4']); b = np.interp(t, *runs['dt2.5e-4']) if runs['dt2.5e-4'][0].max() >= t else np.nan
    print('%6.3f %10.4e %10.4e %10.4e %10.3e %10.3e %10.2e %8.3f   gap/thetadot %.3f %.3f' %
          (t, tw, a, b, a - tw, b - tw, b - a, (b - tw) / (a - tw), (a - tw) / thd, (b - tw) / thd))
