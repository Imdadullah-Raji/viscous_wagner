# Coherent-structure plots: plunge rate step HS0.01, Re 200 and 300 (2026-12-26)

Data: `re{200,300}/HS0.01`, dense fields every 0.0025 on t = 0.1–0.6 (reconstructed 2026-12-26), plate frame,
static mesh, inflow (1, w(t)) through the coded farfield BC.

## Definitions (cs_common.py)
- w(t) = V/Tr · F(t − t0), V = tan 0.5°, Tr = 0.5, t0 = 0.1, τ = 0.01; the input ẇ0 = V/Tr is a rate step,
  starting at t0 and constant from t0 + τ.
- Age u = t − t0 − τ/2 (the u_min convention of early_A_re*.py); clock s = u/u_min, u_min = 0.1241 / 0.0967.
- Disturbance (lab frame): u' = U − U_base − (0, w), U_base = U(t0). On the plate u' = (0, −w).
  Scaled by ẇ0 u_min (the plunge velocity at s = 1). ω' and Q' = ½(|Ω'|² − |S'|²) come from ∇(U − U_base),
  computed with a weighted least-squares cell gradient with value 0 on the plate faces (`foammesh.py`).
  Reason: foamPostProcess v14 on this machine runs function objects but writes nothing.
- FTLE comes from the TOTAL plate-frame velocity (flowkit.ftle, RK4, dt = 0.00125, seeds h = 0.0025).
  Backward T = −2 u_min, forward T = +1 u_min. ΔFTLE = FTLE − FTLE_base (steady U_base, same T), scaled by ẇ0 u_min.
  Interpolation in `plate_field.py`: Delaunay of cell centres + plate faces, with triangles that cross the plate masked,
  so nothing is interpolated through the zero-thickness plate.

## Run order (flowkit env: /home/raji/miniconda3/envs/flowkit/bin/python)
1. `cs_data.py 200 300` → cache_re{r}.npz (~0.5 GB each)
2. `ftle_cs.py 200`, `ftle_cs.py 300` → ftle_re{r}.npz (~6 min each)
3. `fig_cs.py [A B C R X]` → figs/ (PDF + 300-dpi PNG)

## Figures
- Panels at s = 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 3.9 (Re 200 data end at s = 3.99 = input switch-off; fig_cs asserts no extrapolation).
- A_Qomega_re{r}: Q' > Q_thr (0.01 (ẇ0 u_min)²) coloured by ω' (symlog), faint ω' elsewhere, streamlines of u'.
- B_dFTLE_bwd_re{r} / C_dFTLE_fwd_re{r}: ΔFTLE (symlog, linear range 0.1, limits = 99.5th pct over the sheet), with base-flow FTLE ridges (90th percentile) in grey.
- R_base_FTLE: base-flow FTLE (reference). X_compare_{A,B}: Re 200 against Re 300 at s = 0.25, 1, 2, 4.
- Each sheet carries a strip of A_c/A_c,min against s (from early_A_re{r}.npz) with the panel times marked.

## Checks (2026-12-26)
- Pre-onset drift |U(0.1) − U(0.05)| ≤ 4e-6 in the view box (0.2 % of the disturbance over the window); the
  maximum of 4e-5 is in the far field.
- Plate-adjacent cells: v' = −1.006 against −w/(ẇ0 u_min) = −1.007 at s = 1.
- Gradient operator exact on linear fields (7e-14). ω' against finite differences of gridded u' away from the plate:
  3–10 % rms; Q' correlation 0.9999.
- FTLE: steady double gyre ridge at x = 1.0; uniform flow FTLE 3e-8; plate leak test exact (sign(y) field).
- FTLE runs: escaped fraction 0 and no seed crossing the plate, for every field at both Re.
- For the drift check, t = 0.05 was reconstructed into re{200,300}/HS0.01/0.05 (same coded-BC swap; processor U bitwise restored).

## Added 2026-12-26 (user: full-velocity streamlines; FTLE ridges instead of the field)
- D_total_re{r}: full velocity in the plate frame, streamlines of U, Q > 1 (U/c)² coloured by ω (symlog), faint ω elsewhere.
- E_ridges_re{r}, X_compare_E: second-derivative FTLE ridges (`ridges.py`: Gaussian σ = 1.5 seed spacings,
  FTLE > 75th percentile, λ_min(Hessian) < −0.5 × median, length ≥ 0.02 c). Attracting (backward) in blue,
  repelling (forward) in orange, base-flow ridges dashed grey. Each panel gives the shift from the base ridges
  (median and 95th percentile of the nearest-point distance).
- Result: at ΔA = 0.5° the full field and its ridges barely move. Ridge shift by s = 3.9 is ≤ 0.003 c at the 95th
  percentile, about one seed spacing (0.0025 c).

## Added 2026-12-26: plain fields (fig_plain.py)
- P_{omega,u,v}_re{r}: ω', u'_x, u'_y in raw units (ΔA = 0.5° run), linear colour. Each panel has its own symmetric
  range (99th percentile away from the edges, printed on the panel), because the disturbance grows like w(t).
- X_xs_re{r}: x–s diagrams of ω'/w and u'_x/w along y = 0.01c and 0.05c (plate, then wake), with U∞ guide lines.

## Added 2026-12-26: zoomed vorticity with one colour range, Re 400, circulation budget
- cache_re400.npz added (cs_data.py 400; UMIN[400] = 0.0811).
- Z_omega_w_re{200,300,400} (fig_zoom.py): ω'/w(t) on x ∈ [−0.1, 1.4], |y| ≤ 0.15, ONE linear range ±120 c⁻¹ for every
  panel and every Re, contours ±5, ±20. Z_omega_raw_re{r}: raw ω', one range (99.5th pct of the last panel).
- circ.py → circ.npz, G_circ: Γ' = ∫ω' dA by region (front half, x < 0.1, rear half, wake, total) divided by w(t).
  Total ≈ 0 (Kelvin; |Γ_total| ≤ 0.0015 w). At s = 0.1: front −1.04 to −1.05 w, x < 0.1 −0.65 to −0.67 w,
  rear +0.84 to +0.87 w, against the inviscid normal-moving plate values −w, −0.6w, +w. The x < 0.1 share stays
  −0.65 to −0.73 w for all s: the leading-edge concentration grows with w and does not pile up beyond it.
  Rear-half positive vorticity moves into the wake (Re 200: rear 0.84 → 0.41 w, wake 0.21 → 0.80 w by s = 3.9).
  The net plate circulation −Γ'_{x≤1} equals the wake circulation.

## Added 2026-12-26: decomposition of the plunge kernel (decomp.py, wagner_split.py, fig_decomp.py)
See PLAN_lift_decomposition.md (Outcome) for definitions and results.  Run order: decomp.py (needs cache_re*.npz and the
cases' postProcessing/surfaces and forceCoeffs; ~5 min per Re) -> fig_decomp.py.  Figures: D1_impulse (K_n = 2B + 2W + R
vs inviscid), D2_bound (A1-A4 sign split of 2B), D3_load (step load by chord region, cumulative chordwise load),
D4_xs (column vorticity of the step problem gamma_s(x, s)).  Table: decomp.out.

## Added 2026-12-31: pitch disturbance vorticity (pitch_vort.py), and a latent side bug fixed
- Data: re{200,300,400}/results_B/PS0.01-x50 dense fields (moving mesh, rigid nose-up rotation about x = c/2; checked
  points(t) = R(theta) points(0) to 1e-14; same mesh cell for cell as HS0.01). U is absolute; rotated into plate axes, cells
  at their theta = 0 positions; disturbance = each run minus its own t = 0.1 base; gradient with the plate value
  (0, -thetadot (x - 1/2)). Checks: Grad reproduces the HS cache omega' to 1e-7; omega'(t0) = 0; sum omega' dA ~ 1e-5 of
  sum |omega'| dA (Kelvin; |omega'| is dominated by the old base wake tilting in plate coordinates, far downstream).
- Zp_omega_th_re{r}: omega'/theta(t), same +-120 c^-1 range and contours as Z_omega_w (theta in place of w/U).
  Early panels saturate: theta ~ thetadot0 u is small while the rate part is constant.
- Zp_omega_rate_re{r}: (omega'_pitch - omega'_plunge)/thetadot0, the field of the kernel B; one range +-20 for all panels and Re.
- Side bug: PlateTri placed wall nodes by patch order, and the patch named plate_upper is the LOWER side in these meshes.
  Fixed (side from the owner cell; plate_field.py, callers pass wall_own). Latent only: the affected triangles lie below the
  first cell centres (|y| < ~5e-4) and no plotting grid point falls in them (Z_omega_w_re300 at s = 1: 0 of 451801 points
  change), and FTLE used wall value 0 on both sides. No figure needed regenerating.

## Pitch-rate impulse split (2026-12-31)
`pitch_impulse.py` -> `pitch_impulse_re{r}.npz`, `pitch_impulse.out`: B = T (vorticity ahead of the TE) + Rot (attached boundary-layer
vorticity turned with the plate, = -4 int delta*) + Shed (remainder, vorticity behind the TE); also T by region (LE < 0.1, plate, TE).
`pitch_impulse_inv.py` -> `pitch_impulse_inv.npz`: inviscid (Wagner) bound-sheet T per region.  `pitch_impulse_sign.py` -> sign split.
`fig_pitch_impulse.py` -> `figs/D7_pitch_impulse`.  Findings: PLAN_lift_decomposition.md, Observation O3.
`pitch_impulse_origin.py` -> `pitch_impulse_origin.out`: the same regional split for impulse origins x0 = 1 ... 0 (the
leading-edge share depends on the origin: register O3, correction).  `pitch_load_regions.py` -> `pitch_load_regions.out`:
the pitch-rate load by chord region against a crude inviscid estimate (register O2/O3).
