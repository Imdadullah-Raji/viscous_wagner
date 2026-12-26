"""ridges.py (2026-12-26): FTLE ridge extraction (second-derivative ridges, Shadden et al. 2005 / Haller 2002 style):
points where the FTLE gradient is orthogonal to e_min, the Hessian eigenvector of the most negative eigenvalue,
with lambda_min(H) < -curv * |lambda|-scale and FTLE above a percentile.  Returns line segments (matplotlib contour paths)."""
import numpy as np
from scipy.ndimage import gaussian_filter
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

def ridge_segments(x, y, F, pct=80, sigma=1.0, curv=0.0, min_len=0.02):
    h = x[1] - x[0]
    G = gaussian_filter(np.nan_to_num(F, nan=np.nanmin(F)), sigma)
    Fy, Fx = np.gradient(G, h)
    Fyy, Fyx = np.gradient(Fy, h); Fxy, Fxx = np.gradient(Fx, h)
    Fxy = 0.5 * (Fxy + Fyx)
    tr = Fxx + Fyy; det = Fxx * Fyy - Fxy**2; disc = np.sqrt(np.maximum(tr**2 / 4 - det, 0))
    lmin = tr / 2 - disc
    ex, ey = Fxy, lmin - Fxx                                   # eigenvector of lmin
    alt = np.hypot(ex, ey) < 1e-12; ex = np.where(alt, lmin - Fyy, ex); ey = np.where(alt, Fxy, ey)
    n = np.hypot(ex, ey) + 1e-300; ex /= n; ey /= n
    gd = Fx * ex + Fy * ey                                     # directional derivative across the ridge
    thr = np.nanpercentile(G, pct); lsc = np.nanpercentile(np.abs(lmin), 50)
    ok = (G > thr) & (lmin < -curv * lsc)
    fig = plt.figure(); cs = plt.contour(x, y, np.where(ok, gd, np.nan), [0.0]); plt.close(fig)
    segs = []
    for p in cs.allsegs[0]:
        if len(p) > 1 and np.hypot(*np.diff(p, axis=0).T).sum() >= min_len: segs.append(p)
    return segs
