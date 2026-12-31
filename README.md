# The Viscous Wagner Problem

How does an airfoil at ultra-low Reynolds number respond to a step change in angle of attack?
In potential flow the answer is the Wagner function, which relaxes to the steady lift 2πα. This
programme asks what replaces it when viscosity dominates. It was prompted by S. L. Brunton and
S. T. M. Dawson (2021), *Improved Approximation to the Wagner Function by Sparse Identification of
Nonlinear Dynamics*.

2D laminar CFD with OpenFOAM (Foundation), on three symmetric sections at Re = 100–2000, and a
zero-thickness plate (steady at Re = 200–900, in motion at Re = 100–1000):

| body | thickness t/c | section |
|---|---|---|
| NACA0012 | 0.12 | NACA 4-digit, cut at 0.98 of its length (blunt trailing edge), rescaled to unit chord |
| NACA0006 | 0.06 | NACA 4-digit, cut at 0.98 of its length (blunt trailing edge), rescaled to unit chord |
| flat plate | **0.023** (2.3 % of chord) | stadium: flat sides with semicircular leading and trailing edges of radius 0.0115c, overall length c = 1 (after the Eldredge & Wang plate) |
| zero-thickness plate | 0 | a line of length c, meshed as an internal baffle on a confocal elliptic grid (`static_airfoil/zero_thickness_plate/`) |

## Where it stands

**[`STATUS.md`](STATUS.md)** sorts every result by how far it can be trusted: established, measured but dependent on
bookkeeping, hypotheses, and proposed tests. In short (2026-12-31):

- **A two-input linear model holds at 0.5° from Re 100 to 1000.** For a zero-thickness plate the lift is
  `C_L = m ẇ0 + K_h * ẇ0 + K_θ * θ̈`, with a plunge kernel K_h and a mid-chord pitch kernel K_θ deconvolved from CFD at
  six Re. Of six blind tests written before the runs (Re 100, 500, 1000), four pass. The Re 500 sinusoid fails only the
  time-domain rule. The Re 100 quarter-chord miss is a quasi-steady drag-tilt term, not a kernel error.
- **The viscous kernels are not Wagner's.**
  - K_h starts above Wagner's, falls to a minimum well below it, and recovers to the static slope.
  - K_θ starts *negative*: an early pitch rate lowers the lift. Pitch about mid-chord is not plunge at the ¾-chord
    point.
- **The minimum of K_h is one shape at every Re** on the clock s = u/u_min, with u_min ≈ 3.2 Re^−0.61. That law was
  fixed before the Re 200–400 runs and predicted them to 0.3 %. The frequency response changes character at
  k·u_min ≈ 0.3.
- **Mechanism: open.** Flow fields at Re 200–400 show the viscous trailing edge reaching the Kutta condition at
  s ≈ 1, but that is a coincidence in time, not a causal test. Regional attributions of the pitch-kernel deficit
  (for example "the leading edge carries it") depend on the impulse origin and axes, and are not causes.
  The register of hypotheses and tests is
  [`moving_airfoil/analysis/coherent/PLAN_lift_decomposition.md`](moving_airfoil/analysis/coherent/PLAN_lift_decomposition.md).

The full results, with figures, are in
[`moving_airfoil/analysis/cross_re/FINDINGS.tex`](moving_airfoil/analysis/cross_re/FINDINGS.tex).

### The steady baseline

A step response has to be measured against the steady state it settles to, so the first task is
the steady lift curve.

- **The lift curve is an odd cubic from the very onset:** C_L = a1·θ + a3·θ³. Higher odd terms are
  small near the origin. This is the first clear departure from the linear 2πα of potential flow.
  The slope a1 is about half of 2π, and a3 is negative and measurable down to 1°.
- **a3 depends on Re, and on the body:**
  - NACA0012: |a3| ~ Re^0.68.
  - NACA0006: |a3| ~ Re^0.42.
  - Both are local power laws whose exponents drift slowly.
  - The plate's a3 is not monotonic: it peaks near Re 400–450. This is most likely an effect of its
    sharp leading edge.

  See `static_airfoil/analysis/A3_RE_SCALING.md` and `plate_case/analysis/A3_RE_SCALING.md`.

## How the analysis got there

The commit history follows the research decisions in order.

1. **September: shedding.** The NACA0012 campaign at Re = 500 started with no aim beyond watching
   it shed.
   - A Claude agent found that the wake period-doubles past 20°. That led to Kurtulus (2016),
     Rossi, Durante et al., and Gupta et al., *Two- and three-dimensional wake transitions of a
     NACA0012 airfoil* (JFM, doi:10.1017/jfm.2022.958).
   - These runs save fields over 20 shedding cycles, and twice as long for period-2 flows.
   - The shedding onset was measured from eigenvalues: α_c = 11.46°.
   - Notes: `static_airfoil/FINDINGS.md`, `BIFURCATION_THEORY.md`, `ANALYSIS_GLOSSARY.md`.
2. **Late September: large-angle pitching.** This validation work against the literature is not
   in this repository. See the predefense report repository (`Thesis/reports/predefense`).
3. **October: the steady baseline**, avoiding large-angle steps.
   - LASSO over all powers of α, on the pre-shedding Re = 500 and 1000 curves. This was probably a
     misstep, but it is kept as a record (`STEADY_LASSO_Re1000.md`).
   - Odd powers only, because C_L is odd in α for a symmetric section.
   - Powers of α are nearly collinear on a small window (condition number about 1e12 for θ…θ⁹), so
     the coefficients were unstable. Odd Legendre polynomials on the rescaled angle are well
     conditioned (about 2.7) and give stable results (`STEADY_LASSO_ReSweep.md`,
     `reports/steady_lift_fits/`).
   - The cubic coefficient showed power-law scaling with Re on NACA0012. The whole process was then
     repeated for NACA0006 and the plate.
   - A laminar-separation-bubble explanation of the curvature was tested and rejected
     (`static_airfoil/lsb/HYPOTHESIS_TEST.md`).
4. **Mid-October: the zero-thickness plate and the stress test.**
   - The user's block mesh for a zero-thickness plate was ported to Python. Its H-type grid gave a
     spurious θ^3.4 deficit; on an orthogonal elliptic grid the plate is cubic like the others
     (`zero_thickness_plate/A3_RE500.md`).
   - A stress test of "cubic at the origin": a3 robustness, what a5 adds, and the radius of
     convergence (`static_airfoil/analysis/CUBIC_STRESS_TEST.md`, `reports/cubic_baseline/`).
   - **Correction (2026-10-20):** the production solver tolerances stall C_L 1e-7 to 2e-5 short of
     the fixed point, by an error smooth in α that the fits absorb. Re-converged data for the
     zero-thickness plate keep a3 (within 0.5 %) but change a5 by 3 % to over 50 %, and put the
     radius at about 9.5–10.7° for Re 500–900 (section 7 of the stress test).

5. **Late October–November: the viscous indicial function.** Five plunge ramps of the zero-thickness
   plate at Re 500 (0.5°, ramp times 0.05–1), simulated in the plate's frame, were deconvolved into
   one indicial lift function. The response is linear to 0.1–0.2 %, a kernel fitted to four ramps
   predicts the fifth to 1e-4, and the circulatory lift is 15–41 % below Wagner's while settling
   faster. Blind predictions for a sinusoidal plunge and for pitch ramps were written before those
   runs (`moving_airfoil/README.md`, `moving_airfoil/analysis/DECONVOLUTION_REPORT.md`).
   - Continued to t = 100, the transient lift settles 8e-4 above the SIMPLE value: a fixed point of the transient
     solver, not an overshoot (`PITCHUP_DESIGN.md`).

6. **Early December: the early kernel, the far field and the linear range.**
   - **Rate steps** (plunge acceleration switched on and held) read the circulatory kernel directly, free of the
     added mass, down to t = 0.0075. It rises steeply below t ≈ 0.05; its limit as t → 0 is open
     (`moving_airfoil/reports/early_kernel/`).
   - **The far field.** On a 30-chord domain the late tail is the boundary's doing. Runs on 100- and 300-chord
     domains with the same near field put the steady error at −0.363/R, and the domain correction to the deficit
     at first order in t/R. Unbounded, the deficit decays like Wagner's 1/t scaled by about 0.77.
   - **The exact Wagner function** replaces Jones and Garrick (`moving_airfoil/analysis/wagner_exact.py`).
   - **Linear range:** the frozen 0.5° kernel predicts the lift to 1, 2 and 5 % up to 3.4°, 4.5° and 6.2°
     (`moving_airfoil/LINEAR_RANGE_DESIGN.md`).
   - **Paper draft:** `moving_airfoil/reports/paper/`.

7. **December: resolving t → 0, and pitch.**
   - Wall-refined meshes F1 and F2 at dt = 1e-6 resolve the kernel's value only down to t ≈ 1.5e-3, not 3e-4. Below
     that the t → 0 limit is open (`moving_airfoil/EARLY_RESOLVE_DESIGN.md` §7).
   - **Pitch about mid-chord** against its plunge twin. Early in the ramp the pitch carries less lift than the
     twin, where the inviscid three-quarter-chord rule requires more (`moving_airfoil/PITCH_EARLY_REPORT.md`).

8. **Mid–late December: six Reynolds numbers.** The same run set and recipe at Re 1000, 100, 200, 300 and 400, beside
   Re 500 (`moving_airfoil/NAMING.md`, `RE{1000,100,200,300,400}_DESIGN.md`).
   - Two kernels: K_h (plunge) and K_θ (mid-chord pitch).
   - Blind tests at Re 100 and 1000.
   - A moving-mesh check of plunge.
   - Moment kernels (`moving_airfoil/analysis/moment/`).
   - A note on why the linear model is justified (`moving_airfoil/reports/linearity_note/`).
   - The cross-Re results (`moving_airfoil/analysis/cross_re/`).
9. **26–31 December: inside the minimum.**
   - Dense flow fields of the rate steps.
   - Vorticity sheets, impulse decompositions and the trailing-edge pressure jump, for plunge and pitch
     (`moving_airfoil/analysis/coherent/`).
   - Dense restarts for a collaborator.
   - This step ended with a correction: the regional split of the pitch deficit depends on the bookkeeping (`STATUS.md` §2).

Where each idea and hypothesis came from (the user, ChatGPT, Claude) is in
[`HYPOTHESIS_PROVENANCE.md`](HYPOTHESIS_PROVENANCE.md).

## Layout

```
plan/                 campaign plan (September)
static_airfoil/       NACA sections: drivers (*.sh), meshing/, analysis/, lsb/, notes (*.md),
                      instructions/ (the research brief for each step), reports/ (LaTeX),
                      NACA0012/, NACA0006/ (per-sweep driver scripts and notes), sample_cases/
                      zero_thickness_plate/ (meshers, sweep and tight re-convergence drivers)
plate_case/           thick flat plate: plate_mesher.py, run_sweep.py, run_batch.sh, analysis/,
                      sample_cases/
moving_airfoil/       zero-thickness plate in plunge and pitch: case drivers, sample_cases/, analysis/
                      (deconvolution into the viscous indicial function, blind predictions),
                      matrix*/ (plunge ramps), ratestep*/ (rate steps), domain/ (R = 100, 300),
                      linrange/ (2-8 deg), pitch/, reports/ (early kernel, paper, linearity note,
                      Taha & Rezaei note); re100/ re200/ re300/ re400/ re1000/ (one campaign per Re:
                      cases, results_cfdtest/ and results_B/ from the remote machines, analysis/);
                      analysis/cross_re/ (six-Re kernels, FINDINGS.tex), analysis/moment/,
                      analysis/coherent/ (flow-field analysis, hypothesis register)
STATUS.md             what is established, conditional, hypothetical, proposed
```

Folders named `matrix_B/` and `ratestep_B/` hold runs from the second machine ("machine B").

`static_airfoil/CLAUDE.md` is the working reference: commands, the staging contract, why the angle
is set by rotating the freestream, and which settings were measured rather than guessed.

**Figures:** the plots the notes refer to are included. They cover lift, drag and L/D against angle,
C_L histories and spectra, the eigenvalue onset, the LASSO and Legendre fits, the a3(Re) scaling, and
the LSB streamlines and skin friction (`static_airfoil/lsb/figs/`). They live next to the notes, mostly
in `static_airfoil/analysis/figs/`.

**Simulation data (since 2026-12-08):** every case folder is included with its dictionaries
(`system/`, `constant/` without the mesh, and `0/` with the boundary conditions; a mapped nonuniform
initial field is replaced by a uniform placeholder) and its force history,
`postProcessing/forceCoeffs/<start time>/forceCoeffs.dat.gz`. Read a history with
`zcat` or `numpy.loadtxt`. A restarted run has one file per restart time; keep the last sample at each
time. Script outputs (tables, fits) and the compiled report PDFs are included too.

**Not included:** fields, surface samples, meshes (they regenerate from `mesher.py`,
`plate_mesher.py` and `ell_mesher.py`) and logs. These stay in the working tree at
`/home/raji/Research/Thesis`.

## Machines and OpenFOAM versions

| machine | cores used | OpenFOAM |
|---|---|---|
| Intel i5-12400 (main box; 6 physical cores) | 6 ranks | dev (build `dev-e4f852e7fd6a` in the October logs) until 2026-10-19, then v14 (build `14-a4867fc914c1`) |
| AMD Ryzen 7 7700 (8 cores) | 6 ranks | v14 (build `14-a4867fc914c1`) |
| MacBook Air M2, Ubuntu in a 6-core Multipass VM | 6 ranks | 13 |
| Google Cloud c3-standard-8 (4 physical cores) | 4 ranks | v14 (build `14-7b05503f98a8` in its case logs) |

All are Foundation releases. On the plate's 0.25° lift curve, dev, 13 and v14 agree to about 4e-7
in C_L. That is too coarse for a5 and a7, so each Re of the re-converged zero-thickness plate stays on
one build.

## About this history

The repository was assembled on 2026-10-10 from a working tree that had not been under version
control.

- **Commit dates are the dates of the research step,** recovered from file creation and
  modification times, run-log headers and agent session logs.
- **Where an earlier version of a file survived, it was committed first.** Sources: `.bak` and
  `.pre_*` copies, a September copy of the mesher, and an October 6 copy of `CLAUDE.md`.
- **Otherwise a file enters with its final content** at the date it was created, so a few contain
  later edits.
- **The 2026-10-09 folder move was replayed.** Files it edited are committed first with their
  original paths; the replacements were reversed exactly and checked by re-applying them. The move
  is then one commit.
- **The simulation data were added on 2026-12-08**, on top of the existing history (which is never rewritten).
  There is one commit per research step, each dated to its step: "Data behind ..." commits for steps already in
  the history (September to 2026-10-20), then the steps since then, in order. A data commit's date is therefore
  earlier than the commit before it in the log.

**Authorship.** Every commit message ends with an "Authorship" list.
- *Claude-generated:* written by Claude Code agents running Claude Opus 5.5. This covers most drivers, analysis scripts
  and notes.
- *Codex-generated:* written by OpenAI Codex running GPT 6 Astra, in a session on 2026-10-05
  (odd-cubic fits, literature note, M1 mesh study, the saturating-fit experiment), plus the AoA 30
  flow render (2026-09-30).
- *Written by the user:* the plans, the instructions and the first fitting scripts
  (`preshedding_slope.py`, `fit_quad.py`, `lasso_reg.py`, `extract_lift_coeffs.sh`).

Attribution comes from the Claude and Codex session logs. September has no surviving Claude logs;
those scripts are attributed to Claude because that campaign was run through Claude Code (see
`CLAUDE.md`).
