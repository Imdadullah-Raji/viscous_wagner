#!/usr/bin/env python3
"""ftle_cs.py (2026-12-26): FTLE of the TOTAL plate-frame velocity for HS0.01 at the sheet s values.
Backward T = -2 u_min at every s; forward T = +1 u_min where t + T <= 0.6; base (steady U(t0)) FTLE for both T.
Seeds h = 0.0025 on the view box; RK4 dt = 0.00125 (flowkit.ftle.ftle); PlateField (no interpolation through the plate).
Output ftle_re{r}.npz: x, y, s, bwd (ns,ny,nx), fwd (ns,ny,nx; NaN where not covered), base_bwd, base_fwd, escaped, crossed.
Run: python ftle_cs.py 200   (flowkit env)"""
import sys, os, time, numpy as np
sys.path.insert(0, '/home/raji/Research/flowkit'); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flowkit.ftle import ftle
from cs_common import *
from plate_field import PlateTri, PlateField
DT = 0.00125; H = 0.0025

def crossed(res, X, Y):
    fx, fy = res.flowmap_x, res.flowmap_y
    on = (X > 0) & (X < 1) & (fx > 0) & (fx < 1) & (np.sign(fy) != np.sign(Y)) & np.isfinite(fy)
    return int(on.sum())

def run(r):
    z = np.load(f'{HERE}/cache_re{r}.npz'); t = z['t']; nu = (z['wall_xy'].shape[0]) // 2
    pt = PlateTri(z['C'], z['wall_xy'], nu, z['wall_own']); U = z['U']
    pf = PlateField(pt, t, U); pb = PlateField(pt, t, U, frozen=0)
    x0, x1, y0, y1 = VIEW; x = np.arange(x0, x1 + H / 2, H); y = np.arange(y0, y1 + H / 2, H); X, Y = np.meshgrid(x, y)
    Tb, Tf = -2 * UMIN[r], 1 * UMIN[r]; S = np.array(SVALS, float)
    out = dict(x=x, y=y, s=S, Tb=Tb, Tf=Tf, bwd=np.full((len(S), len(y), len(x)), np.nan, np.float32))
    out['fwd'] = np.full_like(out['bwd'], np.nan); esc = {}; crs = {}
    tic = time.time()
    for name, fld, T in (('base_bwd', pb, Tb), ('base_fwd', pb, Tf)):
        res = ftle(fld, x, y, 0.1, T, DT); out[name] = res.ftle.astype(np.float32); esc[name] = res.escaped_fraction; crs[name] = crossed(res, X, Y)
    for i, s in enumerate(S):
        ts = t_of_s(s, r); assert ts <= t[-1] + 1e-12, f's = {s} beyond the data'
        res = ftle(pf, x, y, ts, Tb, DT); out['bwd'][i] = res.ftle; esc[f'bwd s={s:g}'] = res.escaped_fraction; crs[f'bwd s={s:g}'] = crossed(res, X, Y)
        if ts + Tf <= t[-1] + 1e-12:
            res = ftle(pf, x, y, ts, Tf, DT); out['fwd'][i] = res.ftle; esc[f'fwd s={s:g}'] = res.escaped_fraction; crs[f'fwd s={s:g}'] = crossed(res, X, Y)
        print(f'Re {r}: s = {s:g} (t = {ts:.4f}) done, {time.time() - tic:.0f} s', flush=True)
    out['escaped'] = np.array([f'{k}: {v:.2e}' for k, v in esc.items()]); out['crossed'] = np.array([f'{k}: {v}' for k, v in crs.items()])
    np.savez(f'{HERE}/ftle_re{r}.npz', **out)
    print(f'Re {r}: max escaped {max(esc.values()):.2e}, max plate-crossing seeds {max(crs.values())}; saved ftle_re{r}.npz')

if __name__ == '__main__':
    for r in map(int, sys.argv[1:]): run(r)
