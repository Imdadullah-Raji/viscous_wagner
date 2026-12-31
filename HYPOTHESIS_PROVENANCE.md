# Hypothesis provenance

Where each idea and hypothesis in this programme came from: the user, ChatGPT, or Claude. Who wrote
the *code* for a step is a separate question, recorded in each commit's "Authorship" list.

Claude here means Claude Opus 5.5, used either in a chat conversation or through Claude Code
during a working session.

## The steady lift-curve fits (October 2026)

As stated by the user in `static_airfoil/instructions/oct10_gitVersionControl.md`:

| idea | source | where it enters | files |
|---|---|---|---|
| LASSO regression on the lift curve | the user | 2026-10-05 | `analysis/lasso_reg.py` |
| Inspecting the LASSO path | suggested by ChatGPT | 2026-10-05 | `analysis/lasso_path.py` (code by Codex) |
| Q-Q and residual plots (concepts new to the user) | suggested by ChatGPT | 2026-10-05 | `analysis/preshedding_slope.py` (code by the user) |
| A cubic is enough to describe the nonlinearity at the origin; fit odd powers only, by symmetry | the user | 2026-10-05 | `analysis/fit_odd_cubic*.py`, `check_odd_cubic.py` |
| Use an orthogonal basis instead of monomials | suggested by Claude Opus 5.5 in a conversation | 2026-10-06 | — |
| Legendre polynomials as that basis | the user | 2026-10-06 | `analysis/legendre_odd_fit.py` |
| Try a saturating lift law | suggested by Claude Opus 5.5 in a conversation | 2026-10-06 | — |
| The specific saturating form A·x/√(1+B·x²) | the user | 2026-10-06 | `bizarre_experiments/` |
| a3 follows a scaling law in Re (NACA0012) | suggested by Claude Code (Claude Opus 5.5) mid-session. **It computed the power-law fit on its own, without being asked.** | 2026-10-06 | `analysis/cubic_vs_re.py`; tested further in `legendre_vs_re.py`, `STEADY_LASSO_ReSweep.md` |

Paths are under `static_airfoil/`.

## Other hypotheses, as recorded in the project files

| idea | source | record |
|---|---|---|
| The NACA0012 wake period-doubles past 20° at Re 500 | reported by a Claude agent; this led the user to Kurtulus (2016), Rossi, Durante et al., and Gupta et al. (JFM, doi:10.1017/jfm.2022.958) | `oct10_gitVersionControl.md`; `FINDINGS.md` §9 |
| A laminar separation bubble explains why cubic dominance wanes from NACA0012 to NACA0006 to the plate | the user (tested and rejected) | `instructions/lsb_hypothesis.md`; `lsb/HYPOTHESIS_TEST.md` |
| dC_L/dα is quadratic at small angles for all three bodies, with a3 following a local scaling law in Re | the user's claim | `instructions/Quadratic_hypothesis.md` |
| The plate's non-monotonic a3(Re) comes from its sharp leading edge | an inference written by Claude Code (Claude Opus 5.5) in the a3 analysis; drawn from three bodies, not tested by varying the leading edge alone | `plate_case/analysis/A3_RE_SCALING.md`, `static_airfoil/analysis/A3_RE_SCALING.md` |

## The zero-thickness plate and the stress test (October 2026)

| idea | source | where it enters | record |
|---|---|---|---|
| A zero-thickness plate, to test the effect of nose radius on a3 and to set up step responses against the classical Wagner function | the user | 2026-10-18 | `zero_thickness_plate/zeroThickPlate.md`, `zeroThickPlate.geo` |
| The thick plate's leading edge is blunter than NACA0006's, so "sharp leading edge" is the wrong explanation for its a3(Re) | found by Claude Code (Claude Opus 5.5) | 2026-10-17 | `SHARP_LE_CORRECTIONS.md` |
| An orthogonal elliptic-coordinate grid for the plate; the H-grid's θ^3.4 is a mesh artefact | suggested by Claude Code (Claude Opus 5.5) | 2026-10-18 | `zero_thickness_plate/ell_mesher.py`, `A3_RE500.md` |
| Stress-test "cubic at the origin": do higher coefficients vanish, how a3 varies with a5, how far truncations extrapolate, and whether a singularity such as a bifurcation explains where they fail | the user | 2026-10-19 | `analysis/CUBIC_STRESS_TEST.md` |
| The cubic range shrinks with Re because a singularity moves toward α = 0, as the thick plate's bubble formation angle does | an inference written by Claude Code (Claude Opus 5.5); withdrawn for Re 500–900 on re-converged data | 2026-10-19 | `CUBIC_STRESS_TEST.md` §5, §7 |
| Pursue stable a5 and a7 for the zero-thickness plate at Re 500, 700, 900 | the user | 2026-10-19 | `SESSION_HANDOFF_2026-10-20.md` |
| The production solver tolerances stall SIMPLE short of the fixed point; that, not noise, limits a5/a7 | found by Claude Code (Claude Opus 5.5) | 2026-10-19 | `zero_thickness_plate/tighten_case.sh`, `CUBIC_STRESS_TEST.md` §7 |
| One-signed coefficients a3…a11 point to a real-axis singularity near 9–11° (e.g. a fold) | an inference written by Claude Code (Claude Opus 5.5); a hypothesis, not tested | 2026-10-20 | `CUBIC_STRESS_TEST.md` §7 |

Paths are under `static_airfoil/`.

## Locating the singularity (20 October 2026)

| idea | source | where it enters | record |
|---|---|---|---|
| Padé approximants in θ² to locate the singularity limiting the radius | proposed by Claude Code (Claude Opus 5.5) as a next step in the stress test; run at the user's request | 2026-10-20 | `analysis/pade_singularity.py`, `CUBIC_STRESS_TEST.md` §8 |
| AAA as a robust cross-check of the Padé poles | suggested by Claude Code (Claude Opus 5.5), after the user asked why `scipy.interpolate.pade` is not robust | 2026-10-20 | `analysis/pade_singularity.py` (route C) |
| The zero-then-pole pair near 10.3–10.8° reads as a square-root branch point, e.g. a fold | an inference written by Claude Code (Claude Opus 5.5); a hypothesis, under test | 2026-10-20 | `CUBIC_STRESS_TEST.md` §8 |
| Test the fold directly with ascending and descending steady chains, looking for hysteresis | suggested by Claude Code (Claude Opus 5.5) | 2026-10-20 | `zero_thickness_plate/fold/` |

Paths are under `static_airfoil/`.

## Drag (20 October 2026)

| idea | source | where it enters | record |
|---|---|---|---|
| C_D is even and carries the same information as C_L, including its singularities; analyse it | the user | 2026-10-20 | `analysis/drag_even_fit.py`, `CUBIC_STRESS_TEST.md` §9 |
| Body-axis split (C_N, C_A) and the net leading-edge-suction fraction η = −A2/n1 | suggested by Claude Code (Claude Opus 5.5) | 2026-10-20 | `analysis/drag_even_fit.py` |
| The singular parts of C_N and C_A cancel in C_D (the critical mode pushes the force nearly perpendicular to the freestream) | an inference written by Claude Code (Claude Opus 5.5); a hypothesis, untested | 2026-10-20 | `CUBIC_STRESS_TEST.md` §9 |
| Test the cancellation by Padé of both forces and partial fractions | the user | 2026-10-20 | `analysis/residue_test.py`, `CUBIC_STRESS_TEST.md` §10 |
| Shared denominator for the two forces; calibration on synthetic data; a direct square-root-branch fit as a third route | suggested by Claude Code (Claude Opus 5.5) | 2026-10-20 | `analysis/residue_test.py` |

## The viscous indicial function (October–November 2026)

| idea | source | where it enters | record |
|---|---|---|---|
| Deconvolve the ramp responses by dividing Fourier transforms | asked about by the user; Claude Code (Claude Opus 5.5) advised against it (spectral zeros of the input, non-periodic records, the added-mass delta) | 2026-10-26 | `DECONVOLUTION_REPORT.md` §5 |
| Deconvolve in the time domain instead | chosen by the user | 2026-10-26 | `moving_airfoil/analysis/deconvolve.py` |
| Joint regularised least squares over all ramps, a log-time curvature penalty, λ from leave-one-run-out with one run held back as a blind test | Claude Code (Claude Opus 5.5) | 2026-10-26 | `deconvolve.py`; report §6 |
| Test superposition directly by convolution consistency, $L_a * \dot x_b = L_b * \dot x_a$, alongside amplitude scaling | Claude Code (Claude Opus 5.5) | 2026-10-26 | `superposition_check.py`; report §4 |
| Predict the lift for a different input, a small-amplitude sinusoid, as the next test of the kernel | the user | 2026-10-31 | `predict_harmonic.py`, `make_harmonic.sh` |
| Blind pitch-ramp prediction from the plunge kernel, using the inviscid effective incidence (¾-chord rule) | the user | 2026-10-31 | `predict_pitch.py` |
| The added-mass weight should equal the inviscid value | the user's question; Claude Code (Claude Opus 5.5) gave the potential-flow argument and tested it with fixed-m refits | 2026-10-31 | report §10 |

Paths are under `moving_airfoil/analysis/` unless given.


## Six Reynolds numbers and the minimum (December 2026)

The hypothesis register (`moving_airfoil/analysis/coherent/PLAN_lift_decomposition.md`) records the source of each
hypothesis H1–H5. This table collects those attributions and the decisions behind them.

| idea | source | date | record |
|---|---|---|---|
| Repeat the full deconvolution at Re 1000, then 100, then the intermediate Re 200, 300 and 400 | the user | 2026-12-13 to 12-24 | `RE*_DESIGN.md` |
| A descriptive run-naming convention (motion letters plus parameters) | the user | 2026-12-13 | `NAMING.md` |
| Compare the minima scaled by their final value and by their own depth; frequency responses across Re | the user (question); the collapse on u/u_min was found by Claude Code | 2026-12-18 | `RE100_DESIGN.md`; `analysis/cross_re/FINDINGS.tex` §4 |
| Check that moving the mesh and tilting the inflow give the same plunge | Claude Code; run on the user's go | 2026-12-19 | `RE100_DESIGN.md`; `re100/results_cfdtest/HR1-ALE` |
| Which theorem, if any, guarantees linearity about a base flow; a separate mathematical note | the user | 2026-12-24 | `reports/linearity_note/` |
| Moment kernels about mid-chord only; other pivots as an added plunge | the user | 2026-12-24 | `analysis/moment/` |
| H1: the fall is negative LE vorticity carried away. H1b: the rise is TE vorticity convected downstream. H1c: the negative vorticity at s = 3 cannot come from the boundary layer | the user | 2026-12-26 | `analysis/coherent/PLAN_lift_decomposition.md` |
| H2: the minimum is the viscous TE relaxing to the Kutta condition | Claude Code | 2026-12-26 | `analysis/coherent/PLAN_lift_decomposition.md` |
| H3: Taha & Rezaei's TE singularity as a reduced-order model of the Kutta lag | the user | 2026-12-26 | `analysis/coherent/PLAN_lift_decomposition.md` |
| H4: −0.61 is an effective exponent, a blend of LE creep and Kutta relaxation | the user | 2026-12-26 | `analysis/coherent/PLAN_lift_decomposition.md` |
| H5: the early excess is the diffusive wall layer | Claude Code | 2026-12-30 | `analysis/coherent/PLAN_lift_decomposition.md` |
| Phase labels A–D of the plunge kernel; a name for C_TE ("trailing-edge singularity strength", after Taha & Rezaei's B_s) | the user asked; Claude Code proposed the name | 2026-12-31 | `analysis/cross_re/FINDINGS.tex` §4–5 |
| The ¾-rule breakdown of the pitch kernel comes mostly from the leading edge | the user (observation from the vorticity sheets) | 2026-12-31 | register (as above), O3 |
| Impulse split of the pitch deficit (T, Rot, Shed) to test it | Claude Code | 2026-12-31 | register (as above), O3 |
| Is the LE attribution causal, and is the boundary-layer rotation physical or a frame effect? | the user | 2026-12-31 | register, O3 CORRECTION |
| Origin-dependence test (the LE share is not invariant) and the input-location superposition test P7 | Claude Code | 2026-12-31 | register, O3; `../STATUS.md` |

Paths in this table are under `moving_airfoil/`.
