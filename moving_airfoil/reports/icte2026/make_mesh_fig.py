"""Mesh figure for the ICTE 2026 paper: the production elliptic-coordinate grid (800 x 210, R = 30, Re = 500),
regenerated from the mesher's own grid() so it is exactly the mesh used.
Run: cd moving_airfoil && python3 reports/icte2026/make_mesh_fig.py   -> reports/icte2026/figs/fig0_mesh.pdf
"""
import os, sys
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ['TEXINPUTS'] = os.path.join(HERE, 'texinputs') + ':' + os.environ.get('TEXINPUTS', '')
sys.path.insert(0, os.path.join(HERE, '..', '..', '..', 'static_airfoil', 'zero_thickness_plate'))
from ell_mesher import grid
plt.rcParams.update({'font.family': 'serif', 'font.size': 8, 'text.usetex': True, 'font.serif': ['Palatino'],
                     'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02})
X, Y, info = grid(1.0, 30.0, 800, 210, 0.05 / np.sqrt(500))
Xc, Yc = np.c_[X, X[:, :1]], np.c_[Y, Y[:, :1]]                     # close the nu-periodic rings
def draw(ax, si, sj, lw):
    segs = [np.c_[Xc[i], Yc[i]] for i in range(0, X.shape[0], si)] + [np.c_[X[:, j], Y[:, j]] for j in range(0, X.shape[1], sj)]
    ax.add_collection(LineCollection(segs, colors='0.35', linewidths=lw))
    ax.plot([0, 1], [0, 0], '-', c='#D55E00', lw=1.4, solid_capstyle='butt'); ax.set_aspect('equal')
fig, ax = plt.subplots(1, 3, figsize=(6.3, 2.2))
draw(ax[0], 10, 16, 0.25); ax[0].set(xlim=(-31, 32), ylim=(-31, 31), title=r'whole domain, $R=30c$ (every 10th/16th line)')
draw(ax[1], 3, 8, 0.25); ax[1].set(xlim=(-0.35, 1.35), ylim=(-0.6, 0.6), title=r'near field (every 3rd/8th line)')
draw(ax[2], 1, 1, 0.3); ax[2].set(xlim=(-0.012, 0.012), ylim=(-0.009, 0.009), title=r'leading edge (every line)')
ax[2].set_xticks([-0.01, 0, 0.01]); ax[2].set_yticks([-0.005, 0, 0.005])
for a, l in zip(ax, '(a)(b)(c)'.replace(')(', ') (').split()):
    a.set_xlabel(r'$x/c$'); a.text(0.03, 0.92, l, transform=a.transAxes, bbox=dict(fc='w', ec='none', pad=1))
ax[0].set_ylabel(r'$y/c$'); ax[0].title.set_fontsize(7); ax[1].title.set_fontsize(7); ax[2].title.set_fontsize(7)
fig.tight_layout(w_pad=0.6)
out = os.path.join(HERE, 'figs', 'fig0_mesh.pdf'); fig.savefig(out)
xp = np.sort(X[0, :401]); print(f'tip cell along plate {xp[1]-xp[0]:.2e}, first normal cell mid-chord {0.05/np.sqrt(500):.2e}; wrote {out}')
