#!/usr/bin/env python3
"""export_kernels.py (2026-12-31): plain-text copy of cross_re_kernels.npz for the public repository (the .npz is 4 MB).

kernels_6re.dat   u, then A_c(u) and B(u) at Re 100, 200, 300, 400, 500, 1000 (per radian, plate-normal per unit input,
                  as in cross_re_kernels.py).  Full resolution du = 0.001 on u <= 2, every 0.01 beyond (to u = 39.9).
                  Header: the added mass m at each Re (the plunge indicial function is m delta(u) + A_c(u)).
freq_6re.dat      k, then for each Re the complex frequency responses saved by cross_re_kernels.py, as real/imag pairs:
                  Hpl (plunge C_L per unit plunge angle), Hpi (mid-chord pitch C_L per unit theta),
                  Ch_pl, Ch_pi (the empirical C-hat functions), GB (the pitch-rate part).
Both written with fixed formats, so the files are reproducible."""
import os, numpy as np
H = os.path.dirname(os.path.abspath(__file__)); RES = (100, 200, 300, 400, 500, 1000)
z = np.load(os.path.join(H, 'cross_re_kernels.npz')); U = z['U']
sel = (U <= 2.0 + 1e-9) | (np.isclose(np.round(U * 100), U * 100, atol=1e-6))
hdr = ('u  ' + '  '.join(f'Ac_{r}' for r in RES) + '  ' + '  '.join(f'B_{r}' for r in RES) + '\n'
       + 'added mass m: ' + '  '.join(f'Re {r}: {float(z[f"m_{r}"]):.6f}' for r in RES) + '\n'
       + 'u < 0.005 is NOT resolved (rate-step input smoothing and the fit\'s regularisation): use those rows only through\n'
       + 'the impulse of the kernel, not pointwise.  Source: cross_re_kernels.npz (cross_re_kernels.py).')
np.savetxt(os.path.join(H, 'kernels_6re.dat'), np.column_stack([U[sel]] + [z[f'Ac_{r}'][sel] for r in RES] + [z[f'B_{r}'][sel] for r in RES]),
           fmt='%.4f ' + ' '.join(['%.8e'] * 12), header=hdr)
NAMES = ('Hpl', 'Hpi', 'Ch_pl', 'Ch_pi', 'GB')
cols, hd = [z['k']], ['k']
for r in RES:
    for n in NAMES:
        v = z[f'{n}_{r}']; cols += [v.real, v.imag]; hd += [f'Re{r}:{n}.re', f'Re{r}:{n}.im']
np.savetxt(os.path.join(H, 'freq_6re.dat'), np.column_stack(cols), fmt='%.6e', header='  '.join(hd))
print('kernels_6re.dat rows', sel.sum(), '| freq_6re.dat rows', len(z['k']))
