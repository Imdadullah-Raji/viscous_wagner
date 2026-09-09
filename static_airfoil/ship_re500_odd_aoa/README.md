# Re = 500 airfoil runs — what this is and how to run it

You've been handed a slice of the thesis simulation campaign. This file explains
what we're computing and why, how the pieces fit together, and what to expect.
You don't need to know OpenFOAM to run it — the whole job is three commands
repeated ten times.

If something goes wrong, `CLAUDE.md` in this folder is written for Claude Code.
Point it at that file and it will know the details.

---

## The goal

We're simulating flow over a **NACA0012 airfoil at high angle of attack**, in 2D,
at Reynolds number 500 — slow, viscous, laminar flow. At these angles the flow
**separates** off the upper surface and sheds vortices in a repeating pattern, the
way a flag flutters behind a pole. That periodic shedding is the thing we care
about.

The end product isn't the simulation itself. It's a **reduced-order model**: we
run the expensive simulation once, record thousands of flow snapshots, then use
**POD** (Proper Orthogonal Decomposition — essentially PCA for fluid flows) to
find the handful of dominant spatial patterns the flow actually lives in. A flow
with ~63 000 cells can often be described to good accuracy by 10–20 such patterns.
That compressed description is what later work builds on.

For that to work, POD needs **many snapshots, evenly spaced in time, all from the
same repeating cycle**. That requirement drives every design decision below.

**Your part of the job: the odd angles of attack.**

    AoA = 21, 23, 25, 27, 29, 31, 33, 35, 37, 39      (10 runs)

The even angles (20, 22, 24…) are running on the other machine. Together they
give a full sweep in 1° steps from 20° to 40°.

---

## How the pieces fit together

```
  meshing/*.py          Python + gmsh. Builds the grid around the airfoil:
        │               a NACA0012 shape, wrapped in a structured "O-grid"
        │               that fans out to a circular far boundary 30 chords away.
        ▼
  meshes/M2_*.msh       The generated grid: 63 360 cells. ALREADY BUILT for you —
        │               you only need the Python if you want a different grid.
        ▼
  make_case.sh          Turns the grid + (Reynolds number, angle) into a complete
        │               OpenFOAM "case": initial conditions, fluid properties,
        │               solver settings, and what to record.
        ▼
  run_staged.sh         Runs the simulation in stages (see below) and records
        │               forces every step + flow snapshots once the flow settles.
        ▼
  postProcessing/  +    THE DELIVERABLE: lift & drag histories, surface pressure
  time directories      and wall shear, and ~1000 full flow-field snapshots.
        │
        ▼
  (back on our side)    POD → reduced-order model → thesis.
```

**One grid serves every angle.** We don't rotate the airfoil to change the angle
of attack — we tilt the *oncoming wind* instead. Same mesh, different inflow
direction. That sounds like a technicality but it's what makes the warm starts
below work.

---

## The two-stage run, in plain terms

Starting a simulation is like dropping a flag into a wind tunnel that switches on
instantly. There's a violent, unphysical startup, then a settling period, and only
then the steady repeating flutter. **Only that last part is useful for POD** — the
startup is a different flow every time and would pollute the statistics.

So each run has stages:

| stage | what's happening | what gets saved |
|---|---|---|
| **0** | violent startup, tiny time steps | nothing (just a measurement) |
| **1** | the flow settles toward its repeating cycle | **lift & drag only** — cheap |
| **2** | steady repeating cycle reached | **everything**: ~1000 full snapshots |

The switch from stage 1 to 2 is **not on a timer**. The code watches the lift
signal and moves on only when the oscillation has genuinely locked in — same
average, same amplitude, same frequency over consecutive windows, to within 1%.
Then it measures the shedding frequency and sets the snapshot rate from it.

**One wrinkle, and it's a real physics one.** At low angles every shedding cycle
is identical to the last. Somewhere between 20° and 30° that stops being true:
the cycles start alternating — big, small, big, small — so the flow only truly
repeats itself after *two* oscillations. (We measured this at 30°: the
alternation is large, about 63% as strong as the main oscillation, and it's a
genuinely settled state, not something still growing.) This is called **period
doubling**, and your angles run straight through it.

Practically it means there are two different "periods" in play and the code has
to keep them apart:

- the **fast** one — how often the lift swings up and down. This sets how often
  snapshots are taken, because it's the fastest thing that needs resolving.
- the **slow** one — how long until the flow genuinely repeats (twice the fast
  one, once doubling has happened). This sets how *long* stage 2 runs, because
  "20 cycles of data" has to mean 20 genuine repeats.

The script handles this by itself. Two things for you: **the higher angles will
take about twice as long in stage 2** as the lower ones (that's correct, not a
bug), and **please note the `ORDER` number** the analysis prints for each angle —
`1` means normal, `2` means doubled. The angle where it first flips to 2 is a
result we want.

Lift and drag are recorded **every single step from t=0**, startup included, so
you can always see the full history even though the flow fields only start later.

---

## Running it

**Before you start — two checks.**

1. **How many real cores does your machine have?**
   ```bash
   lscpu -p=Core,Socket | grep -v '^#' | sort -u | wc -l
   ```
   Use that number below. Don't use `nproc` — it counts hyperthreads, which are
   not extra cores. On our machine `nproc` said 12 when there were 6, and using
   the wrong number made everything 70% slower. Everything here is set up for
   **8**; if yours differs, `CLAUDE.md` says what to change.

2. **Do you have ~80 GB of free disk?** Each angle produces about 8 GB.

**Then, the first run (already built and ready):**

```bash
./run_staged.sh re500_aoa21 8
```

**Every angle after that** — three commands, changing only the numbers. Each one
starts from the previous angle's finished result:

```bash
./make_case.sh  re500_aoa23 500 23 meshes/M2_ns160_nr180_b025.msh
./warm_start.sh re500_aoa21 latestTime re500_aoa23 8
./run_staged.sh re500_aoa23 8
```

Then 25 from 23, 27 from 25, and so on up to 39.

That middle step is the **warm start**, and it's why the order matters. Instead of
starting each angle from a dead stop, we hand it the finished flow field from the
angle 2° below. It begins already close to the answer and skips most of the
settling. This works only because every angle shares an identical mesh.

**So the runs must go in order, one at a time.** 23 needs 21 to be finished. Don't
run two at once — they'd also fight over the same cores.

---

## How long it takes

Per angle, roughly:

| stage | time |
|---|---|
| 0 — startup | ~11 min |
| 1 — settling | ~2.4 h |
| 2 — recording snapshots | ~1.8 h |
| **per angle** | **~4.5 h** below the doubling, **~7 h** above it |
| **all ten, back to back** | **~60 h** (2.5 days of continuous running) |

These come from a **completed** run at 20 degrees on 6 cores (5 h 33 m, of which
stage 2 was 32 cycles; you're running 20, which is shorter). On 8 cores expect
roughly the same or a little better.

Three things make the higher angles slower. Stage 1 ends when the flow actually
settles, which can't be known in advance. At large angles the flow speeds up
locally in the separated wake, which forces the code to take smaller time steps —
we saw this at 30 degrees, where the step size was cut and the run stretched. That
is automatic and safe; it just costs time. There's a cap so no single run can go
past about 8 hours of settling. And once the cycles start alternating (the period
doubling described above) stage 2 has to run twice as far in time to collect the
same 20 genuine repeats — roughly 1.8 h becomes 3.6 h.

You can stop between angles at any time. Each finished angle stands on its own —
just don't interrupt one mid-run, or you'll need to restart that angle.

---

## What comes out, and what each piece is for

Inside each `re500_aoaNN/` folder when it's done:

| output | what it is | what it's for |
|---|---|---|
| `postProcessing/forceCoeffs/` | lift & drag every time step | the classic result — a lift-vs-angle curve, and the shedding frequency |
| `postProcessing/surfaces/` | pressure & wall shear along the airfoil surface | shows *where* the flow separates |
| numbered time folders | ~640 full snapshots of velocity + pressure (32 per cycle x 20 cycles) | **the POD input — the main product** |
| `driver.log` | every decision the code made | how we check the run was healthy |

---

## Telling whether a run worked

```bash
analysis/sawtooth_check.sh re500_aoa23 60
python3 analysis/limit_cycle.py re500_aoa23
```

The first checks for a specific solver failure that's genuinely nasty: it produces
garbage while looking completely healthy — no crash, no error, "End" printed
normally. It cost us three runs before we caught it. A clean run reports under
about 30%; garbage reports ~100%. The run script already checks this automatically
at every stage and stops if it trips, so you shouldn't see it — but it's worth
knowing why the check is there.

The second should say `CONVERGED=yes` and `SHEDDING=yes`.

It also prints `ORDER=1` or `ORDER=2` (see the period-doubling note above) —
**record this for every angle**, it's one of the things we're looking for.

**Three things to flag rather than work around:**

- `SHEDDING=no` at any angle. At 21° and above the flow should definitely be
  shedding vortices. If it isn't, that's a genuine and surprising physics
  result, not a broken script.
- `QUASIPERIODIC=yes`. This means the flow never exactly repeats at all — a
  different kind of behaviour that none of this pipeline is built for. Stop and
  tell us.
- `ORDER=4`. That would be a *second* doubling, which would be a significant
  finding. Don't just let it run past.

---

## Sending results back

Per angle: `driver.log`, the whole `postProcessing/` folder, and the numbered time
folders.

The time folders are the bulk of it. If transferring ~80 GB is impractical, send
`postProcessing/` and `driver.log` first — that's small and already contains the
lift/drag curves and surface data, enough for us to confirm everything is correct
and start on the analysis while the big files follow.
