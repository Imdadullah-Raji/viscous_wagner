rs_da0.5_tau0.01_W2_w0.0025  (2026-12-30)
Re 500 zero-thickness plate, plunge rate step dA = 0.5 deg, ramp time Tr = 0.5, rise time tau = 0.01, motion starts at
t0 = 0.1: the same input as the first Re 500 delivery (rs_da0.5_tau0.01_w0.0025), on a DIFFERENT GRID for a grid check.
Mesh W2: same elliptic family and outer extent as the delivery mesh E800 (nnu = 800 tangential cells), wall-normal refined:
first wall cell halved (1.12e-3 vs 2.24e-3 at mid-chord), nmu = 240 vs 210; 192000 cells (vs 168000). Cell order = constant/polyMesh.
Restart of our production W2 run from its t = 0.1 per-rank state (6 ranks). Identical mesh, dt = 5e-5, schemes, solution
settings, fvModels, BCs. Only change: endTime 0.4, writeInterval 0.0025. OpenFOAM v14, nu = 1/500.
Contents: <t>/U for t = 0.1, 0.1025, ..., 0.4 (121 times; reconstructed, OpenFOAM binary, double precision),
  constant/polyMesh, constant/fvModels, constant/physicalProperties, system/controlDict,
  postProcessing/forceCoeffs/0.1/forceCoeffs.dat (every step, t = 0.1..0.4; Cl, Cd in fixed axes, c = 1, U = 1).
Check: Cl, Cd agree with the original continuous W2 run at all 6001 steps to <= 4.5e-10 (Cl), 1e-13 (Cd).
Age convention: u = t - t0 - tau/2 = t - 0.105; Re 500 kernel minimum at u_min = 0.071.
