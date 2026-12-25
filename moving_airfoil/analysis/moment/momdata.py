"""Loaders for the moment-kernel recovery (2026-12-24).  Plate spans x = 0..1 (LE at the origin); forceCoeffs CofR = (0,0,0),
Cm = M_z / (q A c) about the LE, counter-clockwise positive (z out of the plane, x downstream, y up); liftDir (0,1).
Moment about mid-chord, NOSE-UP positive:  Cm_mid = -(Cm_O - (x_m Fy - y_m Fx)) with (x_m, y_m) the mid-chord position.
  plunge (plate fixed) and mid-chord pitch (pivot fixed at mid-chord): x_m = 0.5, y_m = 0  ->  Cm_mid = 0.5 Cy - Cm_O.
  quarter-chord pitch: mid-chord at (0.25 + 0.25 cos th, -0.25 sin th) (th nose-up).
Plunge runs (inflow tilt): coefficients rescaled by cos^2(th_w) like the lift pipeline (th_w = relative-wind angle).
Merging restart dirs: plunge = later dir overrides from its own start time (crossconv raw);
pitch = first sample of every restart dir dropped (load_pitch).
"""
import glob, math, os, numpy as np
MA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
DA = math.radians(0.5); V = math.tan(DA); T0, TR = 0.1, 0.5

def _parts(case):
    fs = sorted(glob.glob(f'{MA}/{case}/postProcessing/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
    if not fs: fs = sorted(glob.glob(f'{MA}/{case}/forceCoeffs/*/forceCoeffs.dat'), key=lambda f: float(f.split('/')[-2]))
    return [(float(f.split('/')[-2]), np.loadtxt(f, comments='#')[:, :4]) for f in fs]

def load_plunge(case):
    P = _parts(case); st = [s for s, _ in P]
    out = [p[p[:, 0] < (st[i + 1] - 1e-9 if i + 1 < len(P) else 1e99)] for i, (_, p) in enumerate(P)]
    a = np.vstack(out); a = a[np.argsort(a[:, 0], kind='stable')]; assert (np.diff(a[:, 0]) > 0).all(), case
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3]          # t, Cm_O, Cd(x), Cl(y)

def load_pitch(case):
    P = [(s, p if s == 0 else p[1:]) for s, p in _parts(case)]
    out = [p[p[:, 0] <= (P[i + 1][0] + 1e-9 if i + 1 < len(P) else 1e99)] for i, (_, p) in enumerate(P)]
    a = np.vstack(out); assert (np.diff(a[:, 0]) > 0).all(), case
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3]

def Fint(u, tau):
    X = np.clip(u / tau, 0, 1)
    return np.where(u <= 0, 0.0, np.where(u >= tau, u - 0.5 * tau, tau * X**4 * (X * X - 3 * X + 2.5)))
def S(x):
    x = np.clip(x, 0, 1); return x**3 * (6 * x**2 - 15 * x + 10)

def plunge_rs(case, tau):
    """rate step: returns t, Cm_mid (nose-up), C_L (wind axes)"""
    t, cm, cd, cl = load_plunge(case); th = np.arctan(V / TR * (Fint(t - T0, tau) - Fint(t - T0 - TR, tau)))
    k = np.cos(th)**2
    return t, (0.5 * cl - cm) * k, (cl * np.cos(th) - cd * np.sin(th)) * k
def plunge_ramp(case, Tp):
    t, cm, cd, cl = load_plunge(case); th = np.arctan(V * S((t - T0) / Tp)); k = np.cos(th)**2
    return t, (0.5 * cl - cm) * k, (cl * np.cos(th) - cd * np.sin(th)) * k
def pitch_mid(case):
    t, cm, cd, cl = load_pitch(case); return t, 0.5 * cl - cm, cl
def pitch_qc(case, theta):
    """theta(t): nose-up pitch angle history (rad), pivot at x = 0.25"""
    t, cm, cd, cl = load_pitch(case); th = theta(t)
    xm, ym = 0.25 + 0.25 * np.cos(th), -0.25 * np.sin(th)
    return t, -(cm - (xm * cl - ym * cd)), cl

# run table: (Re) -> dict
RUNS = {
 100: dict(HS={0.005: 're100/HS0.005', 0.01: 're100/HS0.01', 0.02: 're100/HS0.02'},
           HR={0.05: 're100/results_cfdtest/HR0.05', 0.1: 're100/results_cfdtest/HR0.1', 0.2: 're100/results_B/HR0.2',
               0.5: 're100/results_B/HR0.5', 1.0: 're100/results_B/HR1'},
           PS='re100/results_B/PS0.01-x50', PR={1.0: 're100/results_B/PR1-x50', 0.5: 're100/results_cfdtest/PR0.5-x50'},
           PQ='re100/results_cfdtest/PR1-x25', PK='re100/results_B/PK2-x50'),
 200: dict(HS={0.005: 're200/HS0.005', 0.01: 're200/HS0.01', 0.02: 're200/HS0.02'},
           HR={0.05: 're200/results_cfdtest/HR0.05', 0.1: 're200/results_cfdtest/HR0.1', 0.2: 're200/results_B/HR0.2',
               0.5: 're200/results_B/HR0.5', 1.0: 're200/results_B/HR1'},
           PS='re200/results_B/PS0.01-x50', PR={1.0: 're200/results_B/PR1-x50', 0.5: 're200/results_cfdtest/PR0.5-x50'}),
           # Re 200 (2026-12-25): no held-out runs (PQ, PK) in the Re 200-400 campaign
           # Re 300/400 (2026-12-26): same layout as Re 200
 300: dict(HS={0.005: 're300/HS0.005', 0.01: 're300/HS0.01', 0.02: 're300/HS0.02'},
           HR={0.05: 're300/results_cfdtest/HR0.05', 0.1: 're300/results_cfdtest/HR0.1', 0.2: 're300/results_B/HR0.2',
               0.5: 're300/results_B/HR0.5', 1.0: 're300/results_B/HR1'},
           PS='re300/results_B/PS0.01-x50', PR={1.0: 're300/results_B/PR1-x50', 0.5: 're300/results_cfdtest/PR0.5-x50'}),
 400: dict(HS={0.005: 're400/HS0.005', 0.01: 're400/HS0.01', 0.02: 're400/HS0.02'},
           HR={0.05: 're400/results_cfdtest/HR0.05', 0.1: 're400/results_cfdtest/HR0.1', 0.2: 're400/results_B/HR0.2',
               0.5: 're400/results_B/HR0.5', 1.0: 're400/results_B/HR1'},
           PS='re400/results_B/PS0.01-x50', PR={1.0: 're400/results_B/PR1-x50', 0.5: 're400/results_cfdtest/PR0.5-x50'}),
 500: dict(HS={0.005: 'ratestep_cfdtest/rs_da0.5_tau0.005', 0.01: 'ratestep/rs_da0.5_tau0.01', 0.02: 'ratestep/rs_da0.5_tau0.02'},
           HR={0.05: 'matrix/plunge_da0.5_Tp0.05', 0.1: 'frame_Tp0.1_clean', 0.2: 'matrix/plunge_da0.5_Tp0.2',
               0.5: 'matrix/plunge_da0.5_Tp0.5', 1.0: 'matrix_cfdtest/plunge_da0.5_Tp1'},
           PS='pitch/pitch_mid_rs_da0.5_tau0.01', PR={1.0: 'pitch/pitch_mid_da0.5_Tp1'},
           PQ='pitch/pitch_qc_da0.5_Tp1', PK='pitch/pitch_mid_sin_k2'),
 1000: dict(HS={0.005: 're1000/results_cfdtest/HS0.005', 0.01: 're1000/results_B/HS0.01', 0.02: 're1000/HS0.02'},
            HR={0.05: 're1000/results_cfdtest/HR0.05', 0.1: 're1000/results_cfdtest/HR0.1', 0.2: 're1000/results_B/HR0.2',
                0.5: 're1000/results_B/HR0.5', 1.0: 're1000/results_B/HR1'},
            PS='re1000/results_B/PS0.01-x50', PR={1.0: 're1000/results_B/PR1-x50', 0.5: 're1000/results_cfdtest/PR0.5-x50'},
            PQ='re1000/results_cfdtest/PR1-x25', PK='re1000/results_B/PK2-x50'),
}
