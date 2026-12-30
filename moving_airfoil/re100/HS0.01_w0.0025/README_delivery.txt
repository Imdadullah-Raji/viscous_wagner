re100_HS0.01_w0.0025  (2026-12-30)
Re 100 zero-thickness plate, plunge rate step dA = 0.5 deg, ramp time Tr = 0.5, rise time tau = 0.01, motion starts at
t0 = 0.1: the same input as the Re 500 delivery (plate frame: freestream (1, w(t)), w = U tan(dA) * smoothed ramp; see the
coded freestreamValue in each U file and constant/fvModels). OpenFOAM v14, dt = 5e-5, nu = 1/100 (constant/physicalProperties).
Mesh: the Re 100 elliptic grid (75180 cells), NOT the Re 500 mesh; cell order = constant/polyMesh.
Restart of the Re 100 production run HS0.01 from its t = 0.1 per-rank state (6 ranks). Identical mesh, dt, schemes,
solution settings, fvModels, BCs. Only change: endTime 0.4, writeInterval 0.0025.
Contents: <t>/U for t = 0.1, 0.1025, ..., 0.4 (121 times; reconstructed, OpenFOAM binary, double precision),
  constant/polyMesh, constant/fvModels, constant/physicalProperties, system/controlDict,
  postProcessing/forceCoeffs/0.1/forceCoeffs.dat (every step, t = 0.1..0.4; Cl, Cd in fixed axes, c = 1, U = 1).
Check: Cl, Cd agree with the original continuous run at all 6001 steps to <= 1.8e-11 (Cl), 1e-13 (Cd).
Our kernel minimum for this Re: u_min = 0.190 (u = t - t0 - tau/2), so t = 0.4 is s = u/u_min = 1.55. The Re 200 delivery
(U to t = 0.6) also exists at a nearby Re if a longer window is needed.
