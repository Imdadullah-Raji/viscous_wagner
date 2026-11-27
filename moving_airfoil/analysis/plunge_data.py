#!/usr/bin/env python3
"""Shared loaders for the plate-frame plunge runs (dA 0.5 deg, Re 500, E800).  2026-10-31.

lift(src, Tp) -> (g, L): wind-axis lift on a uniform DT grid, t 0 -> TMAX, rotated by the INSTANTANEOUS relative-wind
angle theta = atan(tan(dA) s(t)).  raw() merges restart directories (last sample at each time wins) and any
forces_from_log_*.dat (t Cd Cl, recovered from solver logs), which the force files override where both exist.
"""
import numpy as np, glob, math, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
DA, T0, DT, TMAX = 0.5, 0.1, 2.5e-4, 40.0

def raw(src):
    src = os.path.join(ROOT, src)
    if src.endswith('.dat'):                        # t Cd Cl, recovered from logs (T_p = 1)
        a = np.loadtxt(src); return a[:, 0], a[:, 1], a[:, 2]
    fs = sorted(glob.glob(src + '/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
    a = [np.loadtxt(f) for f in fs]
    for f in glob.glob(src + '/forces_from_log_*.dat'):   # t Cd Cl from logs; stacked FIRST so files win at overlaps
        l = np.loadtxt(f); a.insert(0, np.column_stack([l[:, 0], np.nan * l[:, 0], l[:, 1], l[:, 2]]))
    a = np.vstack([b[:, :4] for b in a]); a = a[np.argsort(a[:, 0], kind='stable')]
    _, i = np.unique(a[::-1, 0], return_index=True); a = a[::-1][i]   # last sample at each time wins
    return a[:, 0], a[:, 2], a[:, 3]

def s_sd(t, Tp):
    x = np.clip((t - T0) / Tp, 0, 1)
    return x**3 * (6*x*x - 15*x + 10), 30 * x**2 * (1 - x)**2 / Tp

def lift(src, Tp):
    t, cd, cl = raw(src)
    th = np.arctan(np.tan(math.radians(DA)) * s_sd(t, Tp)[0])
    L = (cl * np.cos(th) - cd * np.sin(th)) * np.cos(th)**2
    g = np.arange(0, TMAX + DT/2, DT)
    return g, np.interp(g, np.r_[0, t], np.r_[L[0], L])

RUNS = {0.05: 'matrix/plunge_da0.5_Tp0.05/postProcessing', 0.1: 'frame_Tp0.1_clean',
        0.2: 'matrix/plunge_da0.5_Tp0.2/postProcessing', 1.0: 'matrix_cfdtest/plunge_da0.5_Tp1/postProcessing'}   # = recovered_Tp1 log record to 5e-8
if os.path.isdir(os.path.join(ROOT, 'matrix/plunge_da0.5_Tp0.5/postProcessing')) and os.path.exists(os.path.join(ROOT, 'matrix/plunge_da0.5_Tp0.5/DONE')):
    RUNS[0.5] = 'matrix/plunge_da0.5_Tp0.5/postProcessing'
