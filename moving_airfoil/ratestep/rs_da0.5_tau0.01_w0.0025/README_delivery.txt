rs_da0.5_tau0.01_w0.0025  (2026-12-22)
Re 500 zero-thickness plate, plunge rate step dA = 0.5 deg, rise time tau = 0.01, motion starts at t0 = 0.1
(plate frame: freestream (1, w(t)), w = U tan(dA) * smoothed ramp; see the coded freestreamValue in each U file
and constant/fvModels). Restart of ratestep/rs_da0.5_tau0.01 from its t = 0.1 fields, OpenFOAM v14, 6 ranks.
Identical mesh, dt = 5e-5, schemes, solution settings, fvModels, BCs. Only change: endTime 0.4, writeInterval 0.0025.
Contents: <t>/U for t = 0.1, 0.1025, ..., 0.4 (121 times; reconstructed, OpenFOAM binary format, double precision,
  168000 cells; cell order = constant/polyMesh), constant/polyMesh, system/controlDict, constant/fvModels,
  postProcessing/forceCoeffs/0.1/forceCoeffs.dat (every step, t = 0.1..0.4; Cl, Cd in fixed axes, c = 1, U = 1).
Check: C_L, C_D of this restart agree with the original continuous run at every step to <= 1e-10.
