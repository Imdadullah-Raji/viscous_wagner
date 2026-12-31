# Where things stand (2026-12-31)

This page sorts what the programme has found by **how far it can be trusted**:

1. established results;
2. measurements whose *split* or *location* depends on a choice of bookkeeping;
3. hypotheses;
4. proposed tests.

Each item points to the evidence. Numbers are copied from the files named; when a file and this page disagree, the file is
right and this page is stale.

## Setting and names

**Problem.** A zero-thickness flat plate (chord c = 1, U∞ = 1, 2D laminar, OpenFOAM) is moved by 0.5° at
Re = 100, 200, 300, 400, 500 and 1000. Its lift is written as a linear time-invariant system with two inputs referred to
mid-chord:

```
C_L(t) = m ẇ0 + (K_h * ẇ0)(t) + (K_θ * θ̈)(t),      w0 = θ + (1/2 − x_p) θ̇ + ḣ
```

**Kernels.**
- **K_h** is the plunge kernel's memory part, without the added-mass delta m δ(u).
- **K_θ** is the mid-chord pitch kernel.
- In the scripts and in `FINDINGS.tex` they are called **A_c** and **B**. The hypothesis register also uses B for the
  plate-impulse term "2B", so read B there from context.
- Inviscidly, m = π/2, K_h = 2π φ(2u) with φ the exact Wagner function, and K_θ = (b/2) K_h (the ¾-chord rule, with b = 1/2).

**Time variables.**
- u = t − t0 is the age after a step.
- u_min is the time of the plunge kernel's minimum.
- s = u/u_min is the clock on which the minimum is one shape.

**Phases of K_h** (labels chosen by the user):
- **phase A**: the early high transient and its fall;
- **phase B**: the minimum, the band K_h < 1.05 K_h,min, which is s = 0.63–1.59 at every Re;
- **phase C**: the rise after the minimum;
- **phase D**: the slow tail.

**C_TE**, the *trailing-edge singularity strength*, is defined by ℓ ≈ C_TE/√(1 − x) as x → 1, where ℓ is the step
load. C_TE = 0 is the Kutta condition.

**Main documents.**
- Findings report: [`moving_airfoil/analysis/cross_re/FINDINGS.tex`](moving_airfoil/analysis/cross_re/FINDINGS.tex)
  (figures as PNG beside it; build with `pdflatex`).
- Hypothesis register: [`moving_airfoil/analysis/coherent/PLAN_lift_decomposition.md`](moving_airfoil/analysis/coherent/PLAN_lift_decomposition.md).
- Run names: [`moving_airfoil/NAMING.md`](moving_airfoil/NAMING.md).
- Campaign logs: `moving_airfoil/RE{100,1000,200,300,400}_DESIGN.md`.

---

## 1. Established

These results do not depend on any interpretation. They have been checked against held-out data, against a second
method, or against runs made after the prediction.

**Linearity and the kernels**

| result | evidence |
|---|---|
| At 0.5° the lift is linear and time-invariant at every Re. The five plunge ramps predict one another through one kernel to ≤ 0.25 % of the lift. A kernel fitted without one ramp predicts that ramp to a relative rms of 6e-5 to 1.7e-4. | FINDINGS §1; `re*/analysis/crossconv_*.txt` |
| No single named theorem guarantees the linear model. Three results together justify it: smooth dependence on the data, linearised stability of the steady base flow, and a Volterra series. None of them supplies the amplitude limit, which has to be measured. | `moving_airfoil/reports/linearity_note/` |
| At Re 500 the frozen 0.5° kernel predicts the lift to 1 / 2 / 5 % up to 3.4° / 4.5° / 6.2°. | `moving_airfoil/LINEAR_RANGE_DESIGN.md` |
| **Two kernels are needed.** Pitch about mid-chord is not plunge at the ¾-chord point. K_θ is *negative* at early times at every Re, where the inviscid kernel is positive. It rises monotonically, changes sign at u = 0.77 / 0.337 / 0.231 / 0.180 / 0.149 / 0.084 (Re 100 → 1000), and ends at 0.38–0.54 of the ¾-chord rule. | FINDINGS §6 (`F4_pitch_kernel`) |
| **Blind tests.** At Re 100, 500 and 1000 the kernels were frozen before the test runs. The mid-chord sinusoid (k = 2) passes at Re 100 and 1000; at Re 500 it fails only the time-domain rule (3.64 %). The quarter-chord ramp passes at Re 500 and 1000 and fails at Re 100 (2.83 %). The ¾-chord rule misses by 13–63 %. Verdicts are not revised. | FINDINGS §7; predictions in `re100/analysis/blind/`, `re1000/analysis/blind/`, and for Re 500 `analysis/pitch/`, `analysis/harmonic/` (all under `moving_airfoil/`) |
| **The quarter-chord miss is a known quasi-steady term, not a kernel error.** The term is the steady drag tilted by the induced angle, C_D,0 [ḣ + (½ − x_p) θ̇]. It is zero for mid-chord pitch and absent from the frozen model. Its fitted coefficient matches C_D,0/4. Adding it leaves 0.17 / 0.34 / 0.36 %. | FINDINGS §7 (`F5b_qc_dragtilt`); `drag_tilt_blind.py` |
| **Moving the mesh gives the same plunge as tilting the inflow.** At Re 100 a moving-mesh plunge ramp reproduces the frame-tilt run to 7.5e-5 in lift and 1e-6 in drag. | FINDINGS §7; `re100/results_cfdtest/HR1-ALE` |
| **Moment kernels.** The moment about mid-chord has two kernels; any other pivot enters as an added plunge. The feedthroughs are the inviscid ones (m_M ≈ 0, n_M within 4–11 % of −π/64). M_h(∞) equals the static dC_m/dα to 0.2 %. A steady pitch rate leaves a nose-down moment (M_θ(∞) = −0.06 to −0.09), where the inviscid one vanishes. | FINDINGS §9; `moving_airfoil/analysis/moment/` |

**The plunge kernel's minimum**

| result | evidence |
|---|---|
| **The minimum is one shape.** Scaled by K_h,min and u_min, the dip agrees within 4 % for 0.2 ≤ s ≤ 3 at all six Re, with the same curvature (0.466–0.481) and the same width (s = 0.63–1.59). | FINDINGS §4 (`F3_dip`) |
| **Its position follows a power law that was fixed in advance.** u_min = 3.20 Re^−0.613 over six Re. The law from Re 100/500/1000 was written into the run plan before Re 200/300/400 were run, and it predicted those three to ≤ 0.3 %. The local exponent drifts from −0.624 to −0.603, and it is measurably not −1/2. | FINDINGS §4, A.1 |
| **The frequency response has two regimes.** For k ≲ 1, \|Ĉ\| is the same at all six Re in plain k (convective scaling). At high k it collapses on k·u_min instead: the minimum of \|Ĉ\| is at k·u_min = 0.30–0.35, and the phase turns from lag to lead at 0.26–0.29. The pitch response does not collapse this way. | FINDINGS §8 (`F6b_Chat_scaling`) |
| Recovery after the dip runs on the convective clock: over Re 100–1000, K_h/K_h(∞) spans 0.709–0.742 at u = 1 and 0.911–0.926 at u = 5. | FINDINGS §4 |

**Measured from the dense flow fields, Re 200–400**

| result | evidence |
|---|---|
| **The kernel has the right sign and value.** The chordwise wall-pressure load ℓ(x, u) integrates to the force record within 0.3 %. | FINDINGS §5; `coherent/decomp.py` |
| **The trailing edge relaxes to Kutta on the s clock.** C_TE is positive early, crosses zero at s = 1.04 / 1.00 / 0.98 (Re 200 / 300 / 400), overshoots to −0.05 at s ≈ 2, and returns to zero. The pitch-rate C_TE follows 0.25 × the plunge C_TE within ~10 % for s ≤ 0.75 and crosses zero at s = 1.21 / 1.12 / 1.08. The sign was checked against the velocity just behind the edge. | FINDINGS §5 (`F3e_TE`); register O1, O2; `coherent/pitch_te.py` |
| **The boundary-layer rotation term is an exact identity.** In plate axes it equals −4 ∫ δ* dx θ̇. Measured −0.315 / −0.257 / −0.222 per unit θ̇; times √Re that is −4.45 at all three Re (Blasius: −4.59). | register O3; `coherent/pitch_impulse.py` |
| **A pitch rate creates counter-clockwise vorticity at the leading edge**: Γ+ = 0.14–0.18 per unit θ̇0, peaking at u ≈ 0.16, then carried aft. The handover from the leading-edge region to the plate happens at u ≈ 0.105 at all three Re, a convective clock. | register O3; `coherent/pitch_impulse_sign.py` |

---

## 2. Measured, but the split depends on the bookkeeping

The totals in this tier are established. **How they divide between regions or terms is not a property of the flow
alone.** These splits are useful for describing the data. They must not be read as causes.

| split | what it says | why it is conditional | evidence |
|---|---|---|---|
| **Plunge, impulse about the TE: K_n = 2B (plate) + 2W (near wake) + R** | The dip is in the plate term 2B; the rise after it is the wake term 2W. The viscous wake is 12–15 % weaker than Wagner's at s = 1 and moves at 0.80–0.96 U. | The origin is the TE, and the box is the near field: R reaches 0.26 at Re 200 late. Over box sizes from \|y\| ≤ 0.5 to 3, 2B is stable to 0.04, but 2B + 2W is not. | FINDINGS §5 (`F3b_impulse`); register "Outcome" |
| **2B by sign of the plate vorticity (A1–A4)** | Build-up of the negative group (A1) ≈ 63 % of the fall of 2B; release of the positive group (A3) ≈ 35 %; aft drift of the negative group (A2) ≈ 21 %; A4 ≈ −21 %. | The TE origin weights the LE by 0.9 and the TE by 0.13. Cell binning moves A1 and A2 by up to 0.15 early. | FINDINGS §5 (`F3c_bound`), A.7 |
| **Where the plunge load is lost** | Between s = 0.25 and 1 the fall is spread over the whole chord. At the minimum the rear half carries zero or negative load, while the first 10 % carries a constant 1.12–1.17. | Origin-free (wall pressure), but it is load, not vorticity: Lighthill's relation makes "vorticity created at the wall" the load itself. | FINDINGS §5 (`F3d_load`) |
| **Pitch deficit K_θ − K_θ,inv = ΔT + Rot + ΔS** | With the TE origin and plate axes, about ¾ of the early deficit is ΔT and ¼ is Rot. ΔT sits in the LE region x < 0.1 early and on the plate later. | **Not invariant.** With the impulse origin moved to the LE, the LE share goes from −0.84 to +0.02 (Re 200, s = 0.24), and the deficit moves into the shed term S. In inertial axes Rot merges into T as a near-wall dipole layer. | register O3 + CORRECTION; `pitch_impulse_origin.out` |
| **Where the pitch load is lost** | The negative pitch-rate load sits in the front quarter, but the first 5 % carries the *inviscid* value. The shortfall against inviscid is over 0.05 < x < 0.95, largest at 0.25–0.75. | Exact for the measurement. The inviscid regional reference approximates how the wake-induced part is shared along the chord. | register O2; `pitch_load_regions.out` |
| **Timing of the Kutta crossing** | C_TE = 0 at s ≈ 1. | Depends on the band of 1 − x used: s = 0.83–0.94 for 3e-4 to 3e-3 c. All bands lie inside the viscous TE region (Re^−3/8 c = 0.11–0.14 c), so this is not an outer inviscid singularity strength. | FINDINGS A.7; register O1 |

**On causality: does the leading edge cause the ¾-rule breakdown?**

Velocity and vorticity describe the same field. A regional share of an impulse integral is therefore an accounting
statement, and the accounting changes with the origin, the axes and the region boundaries.

What the data do show, independent of those choices:
- the pitch rate *creates* counter-clockwise circulation at the LE;
- that circulation saturates at a convective time;
- the boundary-layer rotation term has the value −4 ∫ δ* θ̇ (conditional only on taking rigid co-rotation of the
  steady boundary layer as the reference).

A causal statement needs an intervention: proposal P7 below.

---

## 3. Hypotheses

Who proposed each one is recorded in the register. Nothing in this tier is established.

| id | hypothesis | status | what would decide it |
|---|---|---|---|
| H2 | The minimum is set by the viscous trailing edge relaxing to the Kutta condition. Before s ≈ 1 the circulation lags Kutta and the plate sheds fast to catch up. | **Lead, timing only.** Measured alone, the crossing scales as ~Re^−0.70, against u_min ~ Re^−0.61. | P1, P3, P5, P6 |
| H4 | The exponent −0.61 is an effective one, a blend of a steeper TE clock and a shallower LE clock. | **Open; the first look supports it.** The TE clock is steeper than u_min in every band, and the local exponent of u_min drifts in the direction a blend predicts. It predicts s_TE ≈ 1.10 at Re 100 and ≈ 0.90 at Re 1000. | P2, P1, P3 |
| H3 | Taha & Rezaei's TE singularity term B_v is a reduced-order model of the Kutta lag. | **Right slot, wrong dynamics as published.** Linearised, it has no clock of its own (only Re in the amplitude), gives a monotone kernel without a minimum, and is used outside its k ≪ Re^1/4 validity in the dip band. The slot could carry the measured C_TE relaxation instead. | P4, P5; `moving_airfoil/reports/taha_rezaei/` |
| H5 | The early excess above Wagner (phase A) is the diffusive wall layer answering the sudden slip: excess ~ (ν/u)^1/2. | **Candidate.** The u-exponent near −1/2 fits (p = 0.53–0.62 at Re 500). The Re dependence does not: it falls faster than Re^−1/2. The edges, where slip and potential gradient are singular, are not modelled. | edge-resolved wall term at u < 0.02 for Re 100/500/1000 (dense restarts exist) |
| H1 | The fall into the minimum is negative LE vorticity carried away. | **Secondary.** A2 is about 21 % of the fall, keeps growing after the minimum, and no negative vorticity is shed in the window. | — |
| H1b | The rise after the minimum is TE vorticity convected downstream. | **Confirmed as bookkeeping** (2W gains 0.46–0.50 over s = 1–3). | — |
| H1c | The negative "shed" vorticity seen at s = 3 cannot come from the boundary layer. | **Resolved.** It is the old base wake shifted relative to the plate, with zero net circulation per column. | — |
| O3-open | The pitch rate makes counter-clockwise LE vorticity because the LE wall moves up at θ̇/2. | **Untested.** | P7 |
| — | Graham's (1983) viscous delay Re^(1−2K) sets u_min. | **Rejected.** It is amplitude-dependent through the nonlinear roll-up; u_min is linear. | register "Literature checked" |

**Not explained by anything yet:**
- the exponent −0.61 itself;
- the u → 0 limit of K_h, which is mesh-converged only down to u ≈ 1.5e-3 at Re 500 (`EARLY_RESOLVE_DESIGN.md` §7);
- why the pitch kernel has no feature at u_min. Register O2: K_θ = 0.25 K_h + a chord-wide deficit that rises faster than
  the dip falls, but that deficit's own clock is not characterised.

---

## 4. Proposed tests (none started)

| id | test | decides | cost |
|---|---|---|---|
| P1 | C_TE in a band scaled with Re (1 − x in units of Re^−3/8) instead of fixed chord fractions | O1, H2, H4 | minutes, existing data |
| P2 | An LE clock from the negative-group history, and its Re exponent | H4 | hours, existing data |
| P3 | TE timing at Re 100 and 1000 (dense restarts of the plunge rate step exist since 2026-12-30) | O1, H2, H4 | hours |
| P4 | One relaxation shape G(s) fitted to C_TE(s), as the dynamics of a TE singular term | H3 | an hour |
| P5 | Unsteady thin-airfoil theory with the measured C_TE(u) imposed at the TE instead of Kutta: how much of the dip does the TE lag alone give? | H2, H3 | hours |
| P6 | Change the TE condition at fixed Re (geometry, or a locally more viscous edge region): u_min should follow the C_TE zero | H2 (causal) | days |
| P7 | Superposition by input location: apply the pitch-rate wall input only on x < 0.1 and only on x > 0.1 (transpiration plus first-order boundary-layer-shift slip on a fixed plate); check that the sum reproduces pitch minus plunge; read the share of the deficit caused by the front input | LE causality, O3-open | new solver BC, days |

**Smaller open items** (FINDINGS appendix):
- **A.2:** a τ = 0.0025 rate step to check the earliest readings.
- **A.5:** the Re 500 K_θ tail failed its time-step check.
- **A.6:** M_θ has not settled at u = 40.
- **§4:** the C/D phase boundary is not pinned.
- There are no blind tests at Re 200–400.

---

## What is not in this repository

- Flow fields, meshes and logs. They stay in the working tree. The dense early-time fields are archived as
  `<case>_U_t0.1-0.4.tar.gz` with md5 sums in the design logs.
- The kernel arrays above 1 MB. Use `moving_airfoil/analysis/cross_re/kernels_6re.dat.gz`, a text copy of K_h and K_θ
  at the six Re.
- An internal paper draft.
- A collaborator's force-partition results, which are not reproduced until they agree (register X1).
