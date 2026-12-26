"""plate_field.py (2026-12-26): plate-aware interpolation of cell data for the zero-thickness plate (y = 0, 0 <= x <= 1).
Delaunay triangulation of the cell centres plus the plate-face centres (offset +-1e-7 to the upper/lower side), with every
triangle whose edge crosses the plate masked: no interpolation through the plate.  Interpolation to a fixed set of
points is precomputed as a sparse barycentric matrix (mesh is static).  PlateField: velocity sampler with .sample(x, y, t)
for flowkit.ftle (duck-typed like flowkit.lagrangian.FlowField), gridded at h and sampled bilinearly, linear in time,
times before the first snapshot use the first one (flow steady before onset)."""
import numpy as np, scipy.sparse as sp
from matplotlib.tri import Triangulation
from scipy.ndimage import map_coordinates

class PlateTri:
    def __init__(self, C, wall_xy, n_upper, wall_own=None):
        # side of each wall node: from its owner cell (wall_own) when given.  The patch order is NOT reliable: in the
        # Re 200-400 meshes the patch named plate_upper is the lower side (fixed 2026-12-31; before, n_upper put every
        # wall node on the wrong side, which mixed the opposite side's value into the first triangle row at the plate).
        if wall_own is not None: wy = np.where(C[wall_own, 1] > 0, 1e-7, -1e-7)
        else: wy = np.where(np.arange(len(wall_xy)) < n_upper, 1e-7, -1e-7)
        self.nc = len(C); self.nw = len(wall_xy)
        x = np.concatenate([C[:, 0], wall_xy[:, 0]]); y = np.concatenate([C[:, 1], wy])
        tri = Triangulation(x, y); T = tri.triangles
        X, Y = x[T], y[T]; bad = np.zeros(len(T), bool)
        for a, b in ((0, 1), (1, 2), (2, 0)):
            y1, y2 = Y[:, a], Y[:, b]; s = (y1 * y2) < 0
            with np.errstate(divide='ignore', invalid='ignore'):
                xc = X[:, a] + (X[:, b] - X[:, a]) * y1 / (y1 - y2)
            bad |= s & (xc >= -1e-9) & (xc <= 1 + 1e-9)
        tri.set_mask(bad); self.tri = tri; self.nmask = int(bad.sum())

    def interp_matrix(self, xq, yq):
        """Sparse (nq x npts) barycentric matrix; rows of points in masked triangles / outside are empty."""
        xq = np.ravel(xq); yq = np.ravel(yq)
        f = self.tri.get_trifinder(); it = f(xq, yq); ok = it >= 0
        T = self.tri.triangles[it[ok]]; x, y = self.tri.x, self.tri.y
        x0, y0 = x[T[:, 0]], y[T[:, 0]]; x1, y1 = x[T[:, 1]], y[T[:, 1]]; x2, y2 = x[T[:, 2]], y[T[:, 2]]
        det = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2)
        l0 = ((y1 - y2) * (xq[ok] - x2) + (x2 - x1) * (yq[ok] - y2)) / det
        l1 = ((y2 - y0) * (xq[ok] - x2) + (x0 - x2) * (yq[ok] - y2)) / det
        l2 = 1 - l0 - l1
        rows = np.repeat(np.nonzero(ok)[0], 3)
        return sp.csr_matrix((np.column_stack([l0, l1, l2]).ravel(), (rows, T.ravel())), shape=(len(xq), self.nc + self.nw)), ok

class PlateField:
    """Total plate-frame velocity U (nt, nc, 2) at times t; plate (wall) value 0."""
    time_dependent = True
    def __init__(self, ptri, t, U, box=(-0.75, 2.0, -0.6, 0.6), h=0.00125, frozen=None):
        self.t = np.asarray(t, float); self.U = U; self.frozen = frozen
        x0, x1, y0, y1 = box; self.h = h
        self.gx = np.arange(x0, x1 + h / 2, h); self.gy = np.arange(y0, y1 + h / 2, h)
        GX, GY = np.meshgrid(self.gx, self.gy)
        self.A, self.inside = ptri.interp_matrix(GX, GY); self.shape = GX.shape
        self.nw = ptri.nw; self._cache = {}
    def grid(self, k):
        if k not in self._cache:
            if len(self._cache) > 6: self._cache.pop(next(iter(self._cache)))
            Uk = np.vstack([self.U[k].astype(float), np.zeros((self.nw, 2))])
            G = self.A @ Uk                      # nodes in masked strip / outside -> 0
            self._cache[k] = (G[:, 0].reshape(self.shape), G[:, 1].reshape(self.shape))
        return self._cache[k]
    def _bil(self, g, xq, yq):
        i = (yq - self.gy[0]) / self.h; j = (xq - self.gx[0]) / self.h
        out = map_coordinates(g, [i, j], order=1, mode='constant', cval=np.nan)
        return out
    def sample(self, xq, yq, t):
        xq = np.asarray(xq, float); yq = np.asarray(yq, float)
        if self.frozen is not None: k0 = k1 = self.frozen; a = 0.0
        else:
            tt = min(max(t, self.t[0]), self.t[-1]); k1 = int(np.searchsorted(self.t, tt)); k1 = min(max(k1, 1), len(self.t) - 1)
            k0 = k1 - 1; a = (tt - self.t[k0]) / (self.t[k1] - self.t[k0])
        (u0, v0), (u1, v1) = self.grid(k0), self.grid(k1)
        u = (1 - a) * self._bil(u0, xq, yq) + a * self._bil(u1, xq, yq)
        v = (1 - a) * self._bil(v0, xq, yq) + a * self._bil(v1, xq, yq)
        return u, v
    def __repr__(self): return f'PlateField({len(self.t)} times, grid {self.shape})'
