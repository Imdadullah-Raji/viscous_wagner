# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

`README.md` in this folder is the human-facing orientation for the person running
these jobs -- goals, how the pieces connect, expected runtimes. It deliberately
omits the operational detail below. If they ask "what is this / how long will it
take", answer from README.md; if something breaks, answer from here.

## The job

Run **odd angles of attack at Re = 500** on a 2D NACA0012, laminar, and produce
POD-ready field data plus force histories:

    AoA = 21, 23, 25, 27, 29, 31, 33, 35, 37, 39      (10 runs)

The **even** angles (20, 22, 24, ...) are being run on the origin machine. Do not
duplicate them.

`re500_aoa21/` ships built and ready to run **cold** (from uniform freestream).
Every subsequent odd angle is **warm-started from the previous one** -- see
"Warm starts" below. That is the intended workflow, not an optimisation: only
AoA 21 should ever pay a cold transient.

Per angle the deliverable is:
- per-step `C_L` / `C_D` for the **whole** run, transient included;
- >= 32 field snapshots (`U`, `p`, `Cp`, `wallShearStress`) per shedding cycle,
  for 20 cycles, **after** the limit cycle is reached;
- surface distributions of `Cp` and wall shear on the airfoil at the same cadence.

---

## FIRST: check your core count before running anything

The package is configured for **8 ranks**, which is an assumption about your
machine. Verify it is 8 **physical** cores:

```bash
lscpu -p=Core,Socket | grep -v '^#' | sort -u | wc -l    # physical cores
nproc                                                     # HYPERTHREADS - do not use this
```

On the origin machine `nproc` reported 12 while there were only 6 physical cores;
`mpirun -np 8` failed with "not enough slots", and running 8 ranks on 6 cores cost
**1.7x per step**. If your number is not 8, change it in **both** places:

```bash
sed -i 's/^numberOfSubdomains .*/numberOfSubdomains  N;/' re500_aoa21/system/decomposeParDict
./run_staged.sh re500_aoa21 N
```

Also check **disk**: each completed angle is roughly **8 GB** (~640 snapshots at
32/cycle x 20 cycles, decomposed + reconstructed). All ten angles is **~80 GB**.
Confirm you have it before starting the chain.

More than half of each snapshot is `phi`, `phi_0`, `U_0` -- restart scaffolding
that POD never reads. Once an angle is finished and verified you can delete those
from all but the last time directory and recover ~58% of its footprint.

---

## Quick start

```bash
# AoA 21, cold. ~4 h at 8 ranks.
./run_staged.sh re500_aoa21 8

# AoA 23, warm-started from 21
./make_case.sh  re500_aoa23 500 23 meshes/M2_ns160_nr180_b025.msh
./warm_start.sh re500_aoa21 latestTime re500_aoa23 8
./run_staged.sh re500_aoa23 8

# 25 from 23, 27 from 25, ... same three commands with the numbers shifted.
```

Everything is driven from the package root. `run_staged.sh` writes `driver.log`
inside the case -- **keep it**, it records every decision the driver made.

## Requirements

- **OpenFOAM.org `dev`** (origin build `dev-84333c37c7aa`), solver
  `foamRun -solver incompressibleFluid`. The scripts locate OpenFOAM
  automatically; if yours is in an unusual place:
  `export FOAM_BASHRC=/path/to/OpenFOAM/etc/bashrc`.
  This is OpenFOAM**.org**, not .com -- `foamRun` and the `incompressibleFluid`
  solver module do not exist in the ESI/.com fork.
- `python3` with `numpy` (for `analysis/`).
- **gmsh Python API only if you regenerate a mesh.** Not needed for Re=500 --
  the mesh ships pre-built and pre-converted.

## What ships

| path | what it is |
|---|---|
| `re500_aoa21/` | complete, clean, cold-start case. `polyMesh` already converted. |
| `meshes/M2_ns160_nr180_b025.msh` | the gmsh mesh all Re=500 angles use |
| `meshing/` | the mesh generator (`mesher.py` + `airfoil.py` + `mesh_math.py`) |
| `make_case.sh` | `<caseDir> <Re> <AoA_deg> <mesh.msh>` -> complete case |
| `run_staged.sh` | `<caseDir> [nRanks]` -- the two-stage driver |
| `warm_start.sh` | `<src> <srcTime> <dst> [nRanks]` -- seed a case from a converged one |
| `analysis/limit_cycle.py` | convergence gate + shedding-period measurement |
| `analysis/sawtooth_check.sh` | detector for the solver pathology described below |

`meshing/outer_domain.py` is **not** used by the production path. `mesher.py`'s
`__main__` builds the O-ring only.

---

## Physics setup

2D NACA0012, chord 1, truncated at 0.98c (blunt TE, gap 0.0082c), span 0.1,
O-grid far field at 30c, 63 360 hex cells. `Mesh OK`: max non-orthogonality
64.08, max skewness 0.821, max aspect ratio 7.50.

Re = 500 via `nu = 2e-3` with `U = 1`, `c = 1`. Laminar, **no turbulence model**
(`simulationType laminar`, `model Stokes`).

**AoA is imposed by ROTATING THE FREESTREAM, not the mesh.** One mesh serves
every angle -- which is also what makes the warm starts exact. The angle appears
in **three** places and `make_case.sh` writes all three from one computation:

1. `0/U` -- `internalField` and `freestreamValue`
2. `system/functions` -- `forceCoeffs` `dragDir` / `liftDir`
3. `system/functions` -- `Cp`'s `UInf`

**Never hand-edit one of these.** Getting them out of sync produces a
plausible-looking but wrong `C_L`. Always regenerate with `make_case.sh`.

Reference values follow from c=1, U=1, span=0.1: `lRef 1`, **`Aref 0.1`**
(chord x span, *not* 1.0), `magUInf 1`, `rhoInf 1` (pressure is kinematic).

---

## The two-stage run, and why there is no "start recording" switch

This is the part that looks wrong until you understand it. **`system/functions`
is byte-identical in both stages.** Field output is controlled *entirely* by
`controlDict`, which `run_staged.sh` rewrites per phase.

It works because of how the function objects are triggered:

- `forceCoeffs` is on `writeControl timeStep`. It appends to a single
  `postProcessing/forceCoeffs/<startTime>/*.dat` and **never creates a time
  directory**, so per-step `C_L`/`C_D` through the transient is free.
- `Cp`, `wallShearStress`, `surfaces` are on `executeControl writeTime`. They
  fire **only when the case itself writes fields**.

So setting `writeInterval == endTime` yields exactly one write (the last step),
and that is how a phase runs field-free.

| phase | what it does | `writeControl` / `writeInterval` |
|---|---|---|
| 0 | impulsive start, `dt=4e-5` to `t=0.5`, to **measure** the Courant number | `runTime` / `0.5` -> one write |
| 1 | transient, **field-free**, in chunks of 20, until the limit cycle is detected | `runTime` / `endTime` -> one write per chunk |
| 2 | limit cycle, **with fields**, >=32 samples per *measured* carrier period, 20 **orbits** | `runTime` / `SAMPLE_PERIOD/32` |

The stage 1 -> 2 transition is **not** hardcoded in time. It is
`run_staged.sh:139`, `[ "$CONVERGED" = yes ] && break`, fed by
`analysis/limit_cycle.py`. But it is bounded and quantised by constants at the
top of the script: `T1_MIN=60` (no verdict before t=60), `T1_MAX=240` (give up),
`CHUNK=20` (transitions land only on t = 20.5, 40.5, 60.5, ...), `TOL=0.01`.

> **Note:** phase 1 *does* write `U`,`p` once per chunk as restart points. Those
> are genuine transient snapshots. They stay in `processor*/` and are excluded
> from the POD set only because `reconstructPar -time "${T_CONV}:"` never
> reconstructs them. Reconstruct them later if the transient is wanted.

`adjustTimeStep` is `no` everywhere. `dt` changes only *between* chunks (the
driver re-tunes it from each chunk's measured Courant number), so it is
rigorously fixed within any single `foamRun`. Expect a shrink at the higher
angles: the separated wake accelerates the flow locally and pushes the Courant
number up on its own. The re-tune targets a chunk **maximum** of `RETUNE_CO=0.75`
and grows dt again below `CO_LO=0.45`. Do not set `RETUNE_CO` to the value of
`TARGET_CO` (0.35) -- that one applies to the *settled* Courant number at t=0.5;
using it on a chunk maximum over-corrects by ~2x and, with a low `CO_LO`, leaves
dt unable to recover. `writeInterval` is snapped **down**
to an integer multiple of `dt`, which lands writes exactly on time steps without
`adjustableRunTime` -- that option perturbs `dt` and would reintroduce the
pathology described below.

### Expect period-2 orbits at these angles -- there are TWO periods

**Read this before interpreting any run past about 25 degrees.** At Re=500 the wake
period-doubles somewhere in (20, 30]: successive shedding cycles stop being identical
and the orbit closes only after **two** oscillations of `C_L`. Measured at AoA 30 on
this exact mesh and setup -- carrier f=0.3196, a saturated subharmonic at f/2=0.1598
carrying **63%** of the carrier's amplitude, every resolved spectral peak an exact
integer multiple of f/2. AoA 20 is period-1. Your odd angles 21, 23, 25, ... cross
this, and the ones above it will be period-2 or possibly period-4.

`analysis/limit_cycle.py` reports two periods and they are not interchangeable:

| key | meaning | what it drives |
|---|---|---|
| `SAMPLE_PERIOD` | the **carrier** -- the fastest oscillation actually present | field `writeInterval` |
| `PERIOD` | the **fundamental**, `ORDER` x carrier -- when the orbit closes | phase-2 `endTime`, convergence window |

`run_staged.sh` already uses them correctly. What you need to do is **read `ORDER` in
the log and put it in the notes you send back**, along with `SUBHARM_RATIO` and
`QUASIPERIODIC`. The angle at which `ORDER` first becomes 2 is a result in its own
right -- it is currently bracketed only to (20, 30] and your 1-degree spacing is what
localises it.

Three things to watch:

- **`ORDER=2` doubles the wall time of phase 2**, because 20 orbits is 40 carrier
  periods. That is intended -- 20 carrier periods would be 10 orbits, half the data.
  Budget for it at the higher angles.
- **`QUASIPERIODIC=yes` means stop and report.** It says the spectral peaks are *not*
  integer multiples of one frequency, i.e. a torus rather than a closed orbit. Nothing
  in this pipeline is designed for that; the snapshot set would not be a periodic
  ensemble. Flag it rather than working around it.
- **`ORDER=4`** would mean a second doubling. `limit_cycle.py` tests up to order 4.
  If you see it, say so -- that is a period-doubling cascade and it is a finding.

**Counting snapshots:** OpenFOAM names a time directory from its value, so a write
landing on a whole number is `213`, not `213.0`. The glob `[0-9]*.[0-9]*` skips those
-- it undercounted a finished run by one here and made a uniform series look like it
had a 2x gap. Use the `count_snaps` helper in `run_staged.sh`, and match on the value
in anything you write. Also: `t = t_conv` is a phase-1 restart point, not a phase-2
sample (it sits off the uniform grid), so exclude it from any snapshot set.

**Extending a finished run:** `./extend_phase2.sh <case> <t_conv> <nOrbits> [nCores]`
picks up where phase 2 stopped and only moves `endTime`. It deliberately does not
recompute `dt` or `writeInterval`, so the new snapshots continue the same uniform time
grid. Use this rather than re-running the driver, which would re-walk phase 1.

An older version of this script took the largest spectral peak as "the" period. That
recorded half the requested orbits and reported a spurious `CONVERGED=no` on a fully
saturated run. If you are ever tempted to "simplify" back to one period, don't.

---

## Warm starts

After AoA 21 finishes, every later angle starts from its predecessor:

```bash
./make_case.sh  re500_aoa23 500 23 meshes/M2_ns160_nr180_b025.msh
./warm_start.sh re500_aoa21 latestTime re500_aoa23 8
./run_staged.sh re500_aoa23 8
```

`warm_start.sh` runs `mapFields -consistent`, which here is an exact 1:1 copy
rather than an interpolation, because every angle shares a bit-identical mesh.
The script **verifies that** with an md5 of `points/faces/owner/neighbour` and
aborts if they differ -- do not bypass that check. Across different **Re** the
meshes genuinely differ (`h1 = 0.05/sqrt(Re)`) and `-consistent` would be
silently invalid.

Four things that will bite you if you hand-roll this:

- **`mapFields` is not an MPI app.** Under `mpirun` it fails with
  `Invalid option: -parallel`. It runs serially and reads decomposed cases itself
  via `-parallelSource -parallelTarget`.
- **Keep the target's own `0/U` and `0/p`.** `mapFields` overwrites values but
  preserves boundary-condition *definitions*, so the target's `freestreamValue`
  stays at the target angle. Copying the source time directory instead would drag
  the source's far-field direction along and you would silently run 23 degrees
  with a 21-degree freestream.
- **Do not rotate the velocity vectors.** The airfoil occupies the same cells in
  both cases. The boundary layer and near wake -- the expensive structures -- are
  already correct; the far field self-corrects by advection in a few convective
  times. Rotating fixes the cheap part and scrambles the expensive part.
- `mapFields` maps **volume fields only**, so `phi` is not transferred and is
  rebuilt from `U`. Harmless; the first pressure solve absorbs it.

Because each angle depends on the previous one, **the chain is strictly
sequential.** Do not try to run two angles concurrently -- besides the
dependency, it oversubscribes the cores.

---

## Hazards -- read before changing any solver setting

**1. `adjustTimeStep` silently destroys runs.** The controller is
`dt *= min(1.2, maxCo/Co)`; below `Co = maxCo/1.2` the 1.2 cap binds and it runs
**open-loop**. Cases lock into a period-2 orbit straddling that boundary
(`1.2 * 0.8333 = 1.0000`, exactly, forever). The result is a `2*dt` sawtooth in
the forces -- `C_L` swinging +/-8.5 -- with **no crash, no warning, `End` in the
log, and continuity errors ~1e-15**. Three runs were lost to this. It is not
specific to angle, scheme, or mesh quality; refining the mesh flipped a
previously-clean case straight into it. **Leave `adjustTimeStep no`.**

**2. Always run the sawtooth check.** It is the only cheap detector:
```bash
analysis/sawtooth_check.sh <caseDir> <t_min>
```
~100% step-to-step sign reversals in `C_L` means the result is garbage. A clean
run sits around 9-27%. `run_staged.sh` already gates on this after phase 0, every
phase-1 chunk, and phase 2, aborting above 60%.

**3. Measure the Courant number at `t=0.5`, never earlier.** It **peaks during
the impulsive start** (~0.77 at `dt=4e-5` on this mesh, around `t~1e-3`) and then
decays by more than an order of magnitude to a plateau. Sizing `dt` from a sample
taken inside that spike gives a timestep ~7x too small and an ETA ~7x too long.
`run_staged.sh` does this correctly; do not "improve" it.

**4. The transient can go quiet and then restart.** At an angle just past
shedding onset, the impulsive-start disturbance decays to a nearly constant trace
with almost no amplitude, and only *then* does the real instability emerge and
grow. Mean, amplitude and frequency are all stable across that plateau. A run
stopped there reports "steady, no shedding" and is **wrong by 15%**.
`limit_cycle.py` guards against it with a spectral-prominence test, and `T1_MIN`
is the backstop. **Do not lower `T1_MIN` to save time.**

**5. `wallShearStress` is negated.** The function object returns `-devTau & n`
(`wallShearStress.C:82`), the negative of the traction on the wall. Physical skin
friction is the negation of the sampled value. Getting this backwards makes an
attached boundary layer look 100% separated.

**6. `bc` cannot parse scientific notation.** `echo "0.5/4e-5" | bc` is a syntax
error, and the failure surfaces only as `inf` downstream. Use `awk` for any
arithmetic on values like `4e-5`.

**7. A converged steady solve is not evidence the flow is steady.** Not relevant
to these runs (all time-accurate), but if you are ever tempted to use
`ddtSchemes steadyState` for a quick answer: it deletes the time-derivative term,
so SIMPLE converges to a fixed point whether or not that point is stable. At a
comparable condition it overpredicted `C_L` by 9.8%.

---

## Settings that were measured -- do not re-derive or "optimise"

Measured on the origin machine at Re=500. Re-measure before changing any of them.

| setting | finding |
|---|---|
| `nOuterCorrectors 1` (PISO) vs `2` | **0.176 vs 0.416 s/step** -- 2.4x faster, no accuracy cost at Co<1 with `backward` |
| `nNonOrthogonalCorrectors 0` vs `1` | 0.650 vs 0.176 s/step -- removing it is **slower**; max non-orthogonality is ~64 deg. Keep it at 1. |
| GAMG tuning (`nCellsInCoarsestLevel`, looser `pFinal`) | no measurable gain |
| leading-edge clustering (`bump`) | does **not** set the Courant limit during startup, but halves the *settled* Courant number. This mesh already uses the good value (0.25). |
| `nte` (trailing-edge cells) | sets the startup Courant limit -- the TE cells are the smallest in the mesh |

This mesh (M2) was chosen over a 110k-cell alternative because it has better cell
quality (skewness 0.82 vs 2.34) at 2.5x lower cost, for 43 vs 52 cells across the
boundary layer.

---

## Verifying a finished run

```bash
analysis/sawtooth_check.sh re500_aoa23 60     # must be well under 60%
python3 analysis/limit_cycle.py re500_aoa23   # CONVERGED=yes, SHEDDING=yes
ls -d re500_aoa23/[0-9]*.[0-9]* | wc -l       # expect ~640 snapshots
```

`limit_cycle.py` prints `KEY=VALUE` lines (eval-able from a shell):
`SHEDDING`, `FREQ`, `PERIOD`, `CL_MEAN`, `CL_P2P`, `PROMINENCE`, `CD_MEAN`,
`D_MEAN`, `D_P2P`, `D_FREQ`, `CONVERGED`.

**On restart, `forceCoeffs` opens a NEW `postProcessing/forceCoeffs/<time>/`
directory.** The series is split across stage directories with duplicated times
at the seams. Any force analysis must concatenate, sort by time, and keep the
last sample at each time -- `limit_cycle.py` and `sawtooth_check.sh` both already
do this. Do not just read the newest directory.

### Sanity anchors

The only nearby measured data is a **Re=1000** sweep (different Reynolds number,
so treat as an order-of-magnitude check, not a target):

| AoA | Cl mean | Cl amplitude | f_shed | state |
|---|---|---|---|---|
| 5 | 0.2482 | 0.0008 | - | steady |
| 8 | 0.3264 | 0.0015 | - | steady |
| 10 | 0.4179 | 0.0251 | 0.867 | shedding |
| 15 | 0.6640 | 0.1938 | 0.667 | shedding |

Shedding onset at Re=1000 was between 8 and 10 degrees, and onset moves to
*higher* angle as Re drops. Every angle in this job (21+) should shed strongly,
with amplitudes well above the alpha=15 value. **If `limit_cycle.py` reports
`SHEDDING=no` for any of them, stop and report it rather than working around it**
-- that would be a real and surprising physics result, not a tooling failure.

### What to send back

Per angle: `driver.log`, the whole `postProcessing/` tree, and the reconstructed
time directories. If bandwidth is tight, `postProcessing/` plus `driver.log`
alone still carries the force histories, the surface `Cp`/wall-shear
distributions, and every decision the driver made.
