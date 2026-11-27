#!/usr/bin/env python3
"""Write the fit's input data as one small text file: wind-axis C_L of every plunge run at the fit's row times
(deconvolve.py TROW), read from deconv/fit.npz.  2026-11-27.  -> deconv/lift_records.dat
This is exactly what deconvolve.py fits (plunge_data.lift() interpolated to TROW), so the fit can be redone
without the raw force histories, which stay in the workspace."""
import numpy as np, os
H = os.path.dirname(os.path.abspath(__file__)); f = np.load(os.path.join(H, 'deconv', 'fit.npz'))
runs = sorted(float(k[2:]) for k in f.files if k.startswith('y_'))
np.savetxt(os.path.join(H, 'deconv', 'lift_records.dat'), np.column_stack([f['trow']] + [f[f'y_{T}'] for T in runs]),
           fmt='%.9e', header="Plate-frame plunge ramps, zero-thickness plate, Re 500, mesh E800: wind-axis C_L at the\n"
           "deconvolution's row times.  Input x(t) = tan(0.5 deg) * smootherstep((t - 0.1)/T_p).\n"
           "t  " + "  ".join(f"CL_Tp{T:g}" for T in runs))
print(runs)
