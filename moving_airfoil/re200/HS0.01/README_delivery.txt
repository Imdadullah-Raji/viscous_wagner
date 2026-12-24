re200_HS0.01_w0.0025  (2026-12-30)
Re 200 zero-thickness plate, plunge rate step dA = 0.5 deg, ramp time Tr = 0.5, rise time tau = 0.01, motion starts at
t0 = 0.1: the same input as the Re 500 delivery (plate frame: freestream (1, w(t)), w = U tan(dA) * smoothed ramp; see the
coded freestreamValue in each U file and constant/fvModels). OpenFOAM v14, dt = 5e-5, nu = 1/200 (constant/physicalProperties).
Mesh: the Re 200 elliptic grid (106260 cells), NOT the Re 500 mesh; cell order = constant/polyMesh.
This is the production run itself, not a restart: it ran 0 -> 0.1, then 0.1 -> 0.6 writing every 0.0025, then on to 1.11.
system/controlDict is the case's final state (writeInterval 0.05, last phase); the 0.1 -> 0.6 phase used writeInterval 0.0025,
everything else identical.
Contents: <t>/U for t = 0.1, 0.1025, ..., 0.6 (201 times; reconstructed, OpenFOAM binary, double precision),
  constant/polyMesh, constant/fvModels, constant/physicalProperties, system/controlDict,
  postProcessing/forceCoeffs/0.1/forceCoeffs.dat (every step, t = 0.1..0.6; Cl, Cd in fixed axes, c = 1, U = 1).
Our kernel minimum for this Re: u_min = 0.1241 (u = t - t0 - tau/2), so t = 0.6 is s = u/u_min = 3.99.
Wall-pressure samples (postProcessing/surfaces, same times) and wallShearStress exist and can be sent on request.
