"""foammesh.py (2026-12-26): binary OpenFOAM v14 polyMesh reader for the 2-D (one-cell-thick) plate meshes,
exact 2-D cell centroids, and a weighted least-squares cell gradient (OpenFOAM 'leastSquares'-type, weights 1/d^2)
with no-slip (value 0) plate faces.  Used because foamPostProcess v14 here runs function objects but writes nothing."""
import re, numpy as np

def _blob(path):
    b = open(path, 'rb').read()
    h = b.index(b'// * *'); return b, h

def read_list(path, dtype, ncomp=1):
    b, h = _blob(path)
    m = re.compile(rb'\n(\d+)\s*\(').search(b, h); n = int(m.group(1)); i = m.end()
    a = np.frombuffer(b[i:i + n * ncomp * np.dtype(dtype).itemsize], dtype=dtype)
    return a.reshape(n, ncomp) if ncomp > 1 else a

def read_faces(path):
    b, h = _blob(path)
    rx = re.compile(rb'\n(\d+)\s*\(')
    m = rx.search(b, h); n = int(m.group(1)); i = m.end()
    off = np.frombuffer(b[i:i + 4 * n], dtype='<i4'); j = i + 4 * n
    m2 = rx.search(b, j); n2 = int(m2.group(1)); k = m2.end()
    lab = np.frombuffer(b[k:k + 4 * n2], dtype='<i4')
    return off, lab

def read_boundary(path):
    s = open(path, errors='replace').read()
    out = {}
    for m in re.finditer(r'\n\s*(\w+)\s*\n\s*\{([^}]*)\}', s):
        d = m.group(2)
        nf = re.search(r'nFaces\s+(\d+)', d); sf = re.search(r'startFace\s+(\d+)', d)
        if nf and sf: out[m.group(1)] = (int(sf.group(1)), int(nf.group(1)))
    return out

class Mesh2D:
    def __init__(self, case):
        pm = f'{case}/constant/polyMesh'
        self.P = read_list(f'{pm}/points', '<f8', 3)
        self.off, self.lab = read_faces(f'{pm}/faces')
        self.own = read_list(f'{pm}/owner', '<i4'); self.nei = read_list(f'{pm}/neighbour', '<i4')
        self.bnd = read_boundary(f'{pm}/boundary')
        self.nc = int(self.own.max()) + 1; self.nif = len(self.nei)
        self._centroids()

    def face_pts(self, f):
        return self.lab[self.off[f]:self.off[f + 1]]

    def face_centres(self, faces):
        out = np.empty((len(faces), 3))
        for k, f in enumerate(faces):
            out[k] = self.P[self.face_pts(f)].mean(0)
        return out

    def _centroids(self):
        # exact polygon centroid of each cell's front (z-min) face; cells are prisms in z
        s, n = self.bnd['frontAndBack']; fb = np.arange(s, s + n)
        zc = np.array([self.P[self.face_pts(f), 2].mean() for f in fb]); front = fb[zc < np.median(zc)]
        C = np.full((self.nc, 2), np.nan); self.area = np.full(self.nc, np.nan)
        for f in front:
            q = self.P[self.face_pts(f), :2]; x, y = q[:, 0], q[:, 1]; x1, y1 = np.roll(x, -1), np.roll(y, -1)
            cr = x * y1 - x1 * y; A = cr.sum() / 2
            C[self.own[f]] = [((x + x1) * cr).sum() / (6 * A), ((y + y1) * cr).sum() / (6 * A)]; self.area[self.own[f]] = abs(A)
        assert not np.isnan(C).any(), 'a cell without a front face'
        self.C = C

    def lsq_operator(self, wall_patches=('plate_upper', 'plate_lower')):
        """Precompute per-cell 2x2 inverse moment matrices.  Wall faces enter as value-0 neighbours at the face centre."""
        o, nb = self.own[:self.nif], self.nei
        d = self.C[nb] - self.C[o]
        wf = np.concatenate([np.arange(*(lambda s, n: (s, s + n))(*self.bnd[p])) for p in wall_patches])
        self.wall_own = self.own[wf]; self.wall_d = self.face_centres(wf)[:, :2] - self.C[self.wall_own]
        M = np.zeros((self.nc, 2, 2))
        for (i, dd) in ((o, d), (nb, -d), (self.wall_own, self.wall_d)):
            w = 1.0 / (dd ** 2).sum(1)
            np.add.at(M, i, w[:, None, None] * dd[:, :, None] * dd[:, None, :])
        self.Minv = np.linalg.inv(M); self._d = d
        self._w_in = 1.0 / (d ** 2).sum(1); self._w_wall = 1.0 / (self.wall_d ** 2).sum(1)

    def grad(self, phi, wall_value=0.0):
        """phi: (nc,) or (nc,k).  Returns (nc,2) or (nc,k,2): d/dx, d/dy.  wall_value: scalar or (k,) on the wall faces."""
        o, nb = self.own[:self.nif], self.nei
        phi = np.asarray(phi, float); sq = phi.ndim == 1
        if sq: phi = phi[:, None]
        k = phi.shape[1]; b = np.zeros((self.nc, k, 2))
        dphi = phi[nb] - phi[o]                                    # (nif,k)
        wd = self._w_in[:, None] * self._d                         # (nif,2)
        np.add.at(b, o, dphi[:, :, None] * wd[:, None, :])
        np.add.at(b, nb, dphi[:, :, None] * wd[:, None, :])        # (-dphi)(-d) = dphi d
        dw = np.broadcast_to(np.asarray(wall_value, float), (k,))[None, :] - phi[self.wall_own]
        np.add.at(b, self.wall_own, dw[:, :, None] * (self._w_wall[:, None] * self.wall_d)[:, None, :])
        g = np.einsum('cij,ckj->cki', self.Minv, b)
        return g[:, 0] if sq else g
