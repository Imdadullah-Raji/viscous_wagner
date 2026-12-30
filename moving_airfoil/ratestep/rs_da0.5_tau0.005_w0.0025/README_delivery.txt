rs_da0.5_tau0.005_w0.0025  (2026-12-30)
Re 500 zero-thickness plate, plunge rate step dA = 0.5 deg, ramp time Tr = 0.5, rise time tau = 0.005 (HALF the earlier
delivery's 0.01), motion starts at t0 = 0.1 (plate frame: freestream (1, w(t)), w = U tan(dA) * smoothed ramp; see the coded
freestreamValue in each U file and constant/fvModels). OpenFOAM v14, 6 ranks, nu = 1/500.
Mesh: the same Re 500 mesh as the tau = 0.01 delivery (168000 cells, identical points; cell order = constant/polyMesh).
Built as a restart from the tau = 0.01 case's t = 0.1 per-rank state (the flow is the steady 0 deg base flow there, before
onset), with tau edited in the motion definition (fvModels, coded farfield). dt = 5e-5 as in the tau = 0.01 delivery.
Only other change from that case: endTime 0.4, writeInterval 0.0025.
Contents: <t>/U for t = 0.1, 0.1025, ..., 0.4 (121 times; reconstructed, OpenFOAM binary, double precision),
  constant/polyMesh, constant/fvModels, constant/physicalProperties, system/controlDict,
  postProcessing/forceCoeffs/0.1/forceCoeffs.dat (every step, t = 0.1..0.4; Cl, Cd in fixed axes, c = 1, U = 1).
Check against our earlier, separate tau = 0.005 run (dt = 2.5e-5, from t = 0): Cl differs by -0.60 % at t = 0.1025 (mid-rise,
dt effect; a dt = 1.25e-5 run differs by -0.97 % there), +0.06 % at t = 0.105 (end of rise), <= 0.01 % for t >= 0.11.
Age convention: u = t - t0 - tau/2 = t - 0.1025; Re 500 kernel minimum at u_min = 0.071.
