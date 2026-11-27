#!/usr/bin/env python3
"""Design table for small-amplitude pitch / plunge ramps on the zero-thickness plate, Re 500 (2026-10-22).

Every number in zero_thickness_plate/PITCHUP_DESIGN.md comes from here.  Plate LE at x = 0, TE at x = 1,
U = c = 1, freestream +x, nose-up positive.  Quasi-steady thin-airfoil bookkeeping, used ONLY to size the
runs (the runs themselves are fully viscous):

  local incidence      alpha(x,t) = theta + theta_dot*(x - x_p) - hdot        (hdot: plunge velocity, up +)
  LE suction (A0)      A0  = theta + theta_dot*(1/2 - x_p) - hdot              -> sets LE separation
  3/4-chord incidence  a34 = theta + theta_dot*(3/4 - x_p) - hdot              -> quasi-steady lift input
  added-mass lift      C_L,nc = (pi/2)*(theta_dot - (x_p - 1/2)*theta_ddot - hddot)   (Theodorsen, b = 1/2)

Nonlinearity proxy: the static Re 500 cubic, |a3/a1| * A0_peak^2 (a3/a1 = -12.806/4.93491 from the tight
fit).  It measures amplitude nonlinearity of the static curve; using A0 for it assumes LE separation, the
plate's dominant nonlinearity, is governed by the LE suction.  A proxy, to be checked by the Delta-alpha/2
run, not a prediction.

Cost: dt_ramp = T_p/200 until T_p + 0.5, then 1e-3 to t = 2, then 5e-3 (measured stable at small
perturbations, Courant ~13 in tip cells) to T_END; 0.55 s/step at 6 ranks on E800 (measured, static),
mesh motion overhead NOT included.
"""
import numpy as np

A1, A3 = 4.93491, -12.806          # Re 500 tight odd fit
NL = abs(A3 / A1)
T_END, SPS = 40.0, 0.55
D2R = np.pi / 180


def smootherstep(T):
    """s, s', s'' of s = x^3 (6x^2 - 15x + 10), x = t/T (C2, finite duration)."""
    def f(t):
        x = np.clip(t / T, 0, 1)
        s = x**3 * (6 * x**2 - 15 * x + 10)
        sd = 30 * x**2 * (1 - x)**2 / T
        sdd = 60 * x * (1 - x) * (1 - 2 * x) / T**2
        return s, sd, sdd
    return f


def peaks(da, T, mode, xp=None):
    t = np.linspace(0, T, 4001)
    s, sd, sdd = smootherstep(T)(t)
    if mode == "plunge":                       # hdot = -da*s : pure incidence ramp, no rotation
        A0 = a34 = da * s
        cnc = (np.pi / 2) * da * sd            # -hddot = da*sd
    else:
        th, thd, thdd = da * s, da * sd, da * sdd
        A0 = th + thd * (0.5 - xp)
        a34 = th + thd * (0.75 - xp)
        cnc = (np.pi / 2) * (thd - (xp - 0.5) * thdd)
    return np.abs(A0).max(), np.abs(a34).max(), np.abs(cnc).max(), da * 1.875 / T


def cost(T):
    dtr = T / 200
    n = (T + 0.5) / dtr + max(0, 2 - T - 0.5) / 1e-3 + (T_END - 2) / 5e-3
    return n, n * SPS / 3600, dtr


if __name__ == "__main__":
    print(f"static cubic proxy: |a3/a1| = {NL:.3f};  1% nonlinearity at A0 = {np.degrees(np.sqrt(0.01/NL)):.2f} deg,"
          f" 0.1% at {np.degrees(np.sqrt(0.001/NL)):.2f} deg\n")
    cases = [("plunge", None), ("pitch LE", 0.0), ("pitch c/4", 0.25), ("pitch c/2", 0.5), ("pitch 3c/4", 0.75)]
    print(f"{'motion':11s} {'dA':>5s} {'T_p':>5s} | {'thd_pk':>7s} {'A0_pk':>7s} {'a34_pk':>7s}  {'NL%':>6s} |"
          f" {'CLnc_pk':>8s} {'CLcirc_end':>10s} | {'dt_ramp':>8s} {'steps':>6s} {'hours':>5s}")
    for da_deg in (0.25, 0.5, 1.0):
        for T in (0.05, 0.1, 0.2, 0.5, 1.0):
            for name, xp in cases:
                mode = "plunge" if xp is None else "pitch"
                A0, a34, cnc, thd = peaks(da_deg * D2R, T, mode, xp)
                n, h, dtr = cost(T)
                print(f"{name:11s} {da_deg:5.2f} {T:5.2f} | {thd if mode=='pitch' else 0:7.3f} {np.degrees(A0):6.2f}d"
                      f" {np.degrees(a34):6.2f}d  {100*NL*A0**2:6.3f} | {cnc:8.4f} {A1*da_deg*D2R:10.4f} |"
                      f" {dtr:8.1e} {n:6.0f} {h:5.1f}")
            print()
