#!/usr/bin/env python3
"""Stacked-fit variants (2026-12-06): which runs pull the early kernel away from the direct rate-step readings.
Reuses early_kernel.py up to the fit (designs, penalty, fit()); writes early/fit_variants.npz.  Run from analysis/."""
import sys, os
sys.argv=['x']; sys.path.insert(0,'.')
import matplotlib; matplotlib.use('Agg')
src=open('early_kernel.py').read()
src=src.split('ALL = list(G)')[0]
__file__=os.path.abspath('early_kernel.py'); exec(src)
import numpy as np, math
RSK=['R20','R10','R5','R5dt']
U=(0.0075,0.01,0.0125,0.015,0.02,0.025,0.03,0.05,0.1,0.2,0.5,1.0)
VAR={'all9':[*[f'ramp{T}' for T in (0.05,0.1,0.2,0.5,1.0)],*RSK],
     'no0.05,0.1':[*[f'ramp{T}' for T in (0.2,0.5,1.0)],*RSK],
     'ratesteps+1.0':['ramp1.0',*RSK]}
res={}
for name,runs in VAR.items():
  for lam in (1e-11,1e-10,1e-9,1e-8):
    for mm in (M_MESH,None):
      c=fit(runs,lam,mm)
      print(f"{name:14} lam {lam:.0e} m {c[0]:.4f} " + " ".join(f"{np.interp(u,NODES,c[1:]):6.3f}" for u in U)
            + "  rms " + " ".join(f"{r}:{err(r,c):.1e}" for r in runs), flush=True)
      res[(name,lam,mm is None)]=c
np.savez(os.path.join(OUT,'fit_variants.npz'), nodes=NODES, **{f"{k[0]}|{k[1]:.0e}|{'free' if k[2] else 'fixed'}":v for k,v in res.items()})
