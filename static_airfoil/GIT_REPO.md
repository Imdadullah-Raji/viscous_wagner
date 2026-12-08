# The git repository: how it is organised and how to keep it up to date

2026-10-10. This workspace (`/home/raji/Research/Thesis`) is **not** under version control. Code and notes are
copied by hand into a separate, clean repository:

- **Local:** `/home/raji/Research/Repositories/viscous-wagner`
- **Remote:** `git@github.com:Imdadullah-Raji/viscous_wagner.git` (public), branch `main`
- **Copied:** scripts, notes, figures, script outputs, report PDFs, and **since 2026-12-08 every case's
  dictionaries and force history** (see "Simulation data" below). **Not copied:** fields, surface samples,
  meshes, logs. Those stay here.

The history on GitHub is fixed. **Add new commits on top; never rewrite or force-push.**

## Layout: the repo mirrors the workspace

Each file sits at the **same relative path** as in `/home/raji/Research/Thesis`. Relative links in the notes
and `../plate_case` paths in the scripts therefore work in both places.

```
viscous-wagner/
├── README.md                   programme, main finding, machines, how the history was built, authorship
├── HYPOTHESIS_PROVENANCE.md    where each idea came from (user / ChatGPT / Claude)
├── .gitignore                  *.msh, processor*/, postProcessing/, polyMesh/, logs, PDFs
├── plan/simulation_plan.md
├── static_airfoil/             = Thesis/static_airfoil, code and notes only
│   ├── *.sh                    drivers (make_case, run_staged, make_steady, run_steady, ...)
│   ├── *.md                    CLAUDE.md, FINDINGS.md, STEADY_*.md, ...
│   ├── meshing/  analysis/  lsb/  instructions/  bizarre_experiments/
│   ├── analysis/figs/  lsb/figs/        figures (PNG only, no csv/txt outputs)
│   ├── reports/*/*.tex                  LaTeX sources only
│   ├── NACA0012/<sweep>/  NACA0006/<sweep>/   only the driver scripts and notes of each sweep
│   └── sample_cases/           dictionaries of a steady and an unsteady case (exists only in the repo)
├── plate_case/                 = Thesis/plate_case, code and notes only
│   ├── plate_mesher, run_sweep.py/.sh, run_batch.sh, analysis/, mesh_conv_re500/, unsteady_re500/
│   ├── re<RE>/RESULTS.md, re500/analysis/, re1000/analysis/     notes and scripts inside case folders
│   └── sample_cases/           (exists only in the repo)
└── moving_airfoil/             = Thesis/moving_airfoil (plunge ramps, deconvolution), since 2026-11-27
    ├── *.sh, dynamicMeshDict.plunge, matrix/run_local_series.sh, build_remote/run_cfdtest_series.sh
    ├── analysis/*.py, *.md, figs/, deconv/report_figs/     code, report, figures
    ├── analysis/ result files  (exception to "no outputs": see below)
    ├── README.md, sample_cases/plunge_da0.5_Tp0.5/        (exist only in the repo)
    └── NOT the case folders matrix*/, plunge_*/, pull_*/, recovered_*/, sync_stage/ (force data, logs)
```

**`moving_airfoil/analysis/` results are committed (2026-11-27, at the user's request).** These are
`deconv/A.dat`, `deconv/lift_records.dat` (the fit's input, written by `export_lift.py`), `deconv/report.txt`,
`deconv/report_figs/{method_numbers.txt,m_fixed.dat}`, `harmonic/{H_viscous.dat,report_k0.5.txt}` and
`pitch/report.txt`. The blind predictions `harmonic/prediction_k0.5.dat` and `pitch/prediction_mid_Tp*.dat`
(7 MB each) go in **gzipped** (`gzip -9 -n`, so the output is reproducible). Their sha256 after `gunzip` matches
PITCHUP_DESIGN §12.8–12.9. The report PDF stays out, because `*.pdf` is ignored. The sample case's `0/U` and `0/p`
have their nonuniform values replaced by uniform placeholders.

Some files differ from the workspace on purpose. All others are byte-identical copies.
- `README.md`, `HYPOTHESIS_PROVENANCE.md` and the two `sample_cases/README.md` exist only in the repo.
- `plate_case/run_batch.sh` was rebuilt from a session transcript, because cfd-test was unreachable.
- **Redacted copies (2026-10-20).** The repo is public, so login names, the friend's machine and its
  paths stay out of it. Repo copies replace the cfd-test login with `$CFD_USER`, the second machine's
  host and work directory with `$HOST_B` and `$REMOTE_B_DIR` (prose says "machine B"), and scripts get a
  header line saying so. Affected: `static_airfoil/make_case.sh` (one comment),
  `SESSION_HANDOFF_2026-10-20.md`, and in `zero_thickness_plate/`: `A3_RE500.md`, `phase2.sh`,
  `monitor_rescaling.sh`, `tight/push_and_launch.sh`, `tight/status.sh`, and `progress.py` (its default
  login becomes `set-CFD_USER`). Since 2026-11-27 also `zero_thickness_plate/PITCHUP_DESIGN.md` (one
  table cell) and `moving_airfoil/sync_hub.sh`. That script additionally gets `$DRIVE_REMOTE` for the
  rclone remote name, which contains part of the login, and `matrix_B/` for the mirror folder. Grep every new file for the
  login, the host name and its home path before copying.

**OpenFOAM dictionaries without an extension** (`zero_thickness_plate/createBafflesDict`,
`fvSolution.tight`) are inputs the scripts copy into cases; the check below does not list them, so
look for them by hand.

## Simulation data (since 2026-12-08, at the user's request)

The user asked for "all the simulation files, reports and results (excluding fields)", with commits that
follow the history. Built by `repo_tools/collect.py` and `repo_tools/build_commits.py` in the workspace.
They are **not** in the repo, because their redaction table contains the names it removes.

- **Per case** (any folder with `system/controlDict`, except the Drive staging mirror `moving_airfoil/sync_stage/`):
  - `system/*`;
  - `constant/*` without `polyMesh/`, `dynamicCode/`, written fields (`C`, `V`, ...) or files over 200 kB;
  - `0/*` text fields without `phi`/`*_0`. A nonuniform list (a mapped initial field) is replaced by a uniform
    placeholder with a comment, so the boundary conditions stay. Binary `0/` fields are skipped;
  - small text files at the case root (e.g. `freestreamValue.coded`, `DONE`, notes), without logs and pidfiles;
  - `postProcessing/forceCoeffs/<t>/forceCoeffs.dat` and `forces_from_log*.dat`, as `.gz`
    (`gzip -9`, no name, mtime 0, so the output is reproducible).
- Loose force files outside cases go in the same way: `frame_Tp0.1_clean/`, `recovered_Tp1/`, `pull_dt*/`.
- Left out: `pull_frame_final/` (aborted restart), `pull_test*/` (fields only), `paper_bak_*/` (backups),
  the third-party `eldredge2026.pdf`, LaTeX build files, and the `.npz` copies of the blind predictions
  (already in as `.dat.gz`).
- **Commits:** one per research step, each dated to its step (`GIT_AUTHOR_DATE` = `GIT_COMMITTER_DATE`).
  - "Data behind ..." (D1-D9) holds the cases of steps already in the history, from 2026-09-09 to 2026-10-20.
  - Then come the steps since 2026-10-20, in order (onset, plunge data, tail limit, rate steps, domain R100,
    exact Wagner, mesh checks, R300, linear range, paper, early resolve, pitch).
- `.gitignore` still ignores `postProcessing/` and `*.pdf`, so new data must be added with `git add -f`
  (as the build does). That keeps stray outputs out.
- More redaction:
  - folder names that contain the second machine's host name become `matrix_B/`, `ratestep_B/` and
    `tight/B_ext.sh`, and so do the references to them in the text;
  - in text: the bare machine name becomes "machine B" (notes) or `$HOST_B` (scripts), the friend's login
    becomes `$USER_B`, and the rclone remote becomes `$DRIVE_REMOTE`. LaTeX `\nabla` is left alone.
  - The build greps every staged line and file name for the login, the e-mail, the host, the friend's name and
    the rclone remote, and stops on a hit.
- Results still only on remote machines when this was built: the F2 rate step (running on cfd-test) and the
  E1120 rate step's forces. Add each as its own commit when it is pulled.

## What goes in

| put it in | leave it out |
|---|---|
| new `.py` / `.sh` drivers and analysis scripts | case folders, `processor*/`, time directories, `postProcessing/` |
| notes (`*.md`) and LaTeX sources | `.msh` meshes (they regenerate from `mesher.py` / `plate_mesher.py`) |
| PNG figures that a note embeds or names | `.csv` / `.txt` script outputs, logs, PDFs |
| the `instructions/*.md` briefs | `*.bak`, `*.orig`, `.pre_*` copies, `__pycache__/` |
| driver scripts that live in a sweep folder (e.g. `NACA0006/steady_re_scaling/build.sh`) | `.vscode/` |

**Watch for scripts and notes inside case folders.** The first import missed `plate_case/re500/analysis/`
because it sat among the cases. The check below catches that.

## Routine: bring the repo up to date

```bash
T=/home/raji/Research/Thesis
R=/home/raji/Research/Repositories/viscous-wagner

# 1. What is new or changed? (code and notes; case folders skipped)
cd $T
find static_airfoil plate_case \
     \( -name 'processor*' -o -name 'steady_aoa*' -o -name 'aoa[0-9]*' -o -name 're500_aoa*' \
        -o -name 'ship_re500_odd_aoa' -o -name 'claude_md' -o -name '__pycache__' \) -prune -o \
     -type f \( -name '*.py' -o -name '*.sh' -o -name '*.md' -o -name '*.tex' -o -name '*.geo' \) -print |
while read f; do
  if [ ! -e "$R/$f" ]; then echo "NEW      $f"
  elif ! cmp -s "$f" "$R/$f"; then echo "CHANGED  $f"; fi
done

# 2. Copy what belongs (same relative path), for example:
cp --parents static_airfoil/analysis/new_script.py "$R/"
cp --parents static_airfoil/analysis/figs/new_dir/plot.png "$R/"

# 3. Commit (message: see below), then push
cd $R && git add -A && git status --short      # check nothing unwanted is staged
git commit && git push
```

The check prints nothing when the repo is up to date. As of 2026-10-10 it reports two lines:
- `NEW` for this file, `GIT_REPO.md`;
- `CHANGED` for `instructions/oct10_gitVersionControl.md`, which you edited after it was committed.

Neither has been copied yet. Copy them if you want them in the repo.

To find figures a note embeds that are missing from the repo:

```bash
cd $R
git grep -h -o -I -E '[A-Za-z0-9_./-]+\.png' -- '*.md' '*.tex' | sort -u    # then look for each in $T
```

## Commit messages

The convention so far:

1. **Subject: the research decision or finding, not the software change.** For example, "Keep only odd
   powers: the symmetric section makes C_L odd in alpha", not "add fit_odd_cubic.py". A real bug fix
   can still say so.
2. **Body:** what was decided or found, with the key numbers.
3. **An `Authorship:` block that names every file it adds or changes**, grouped by:
   - `Claude-generated (Claude Opus 5.5)`: Claude Code / Claude agent sessions
   - `Codex-generated`: OpenAI Codex (GPT 6 Astra)
   - `Written by the user`
   - `Figures (output of the scripts)`
4. **No hypothesis/idea sources in commits.** Those go in `HYPOTHESIS_PROVENANCE.md`; add a row when a new
   idea enters.
5. When Claude Code makes the commit, it appends its `Co-Authored-By:` / `Claude-Session:` trailer lines.

Template:

```
NACA0006: a3 plateau survives to 8 deg at Re 2000

<two or three lines: what was run, the result, the numbers>

Authorship:
- Claude-generated (Claude Opus 5.5): static_airfoil/analysis/foo.py, static_airfoil/FOO.md
- Written by the user: static_airfoil/instructions/oct12_foo.md
- Figures (output of the scripts): static_airfoil/analysis/figs/foo/a.png
```

**Dates.** Commits so far carry the date the research step happened, not the date they were committed.
For catching up on older work, set both dates when committing:
`GIT_AUTHOR_DATE="2026-10-12T15:00:00+0600" GIT_COMMITTER_DATE="$GIT_AUTHOR_DATE" git commit`.
For current work, the default date is right.

## Quirks of the existing history

- **Commits 1–47 were reconstructed on 2026-10-10.** Dates come from file times, run-log headers and
  session logs.
  - Where an older version survived (`.bak`, `.pre_*`), it was committed first.
  - Otherwise a file enters with its final content, so some early commits contain later edits.
- **The 2026-10-09 folder move is replayed in one commit**, "Group cases by body". Before it, files use
  the old flat paths (`steady_re500/`, `re500_aoa20/`, `steady_naca0006_re500/`).
- **Dates fall out of order after commit 47.** The two plate commits added later carry their Oct 6 and
  Oct 9 dates. Commit 47 has a nominal 12:00 timestamp, later than the commits after it.
- **Older commits say only `Codex-generated`.** The model (GPT 6 Astra) is named only from the README
  onward. That was a deliberate choice: no rewrite.
- **Known stale drivers:** `NACA0012/steady_re{100,1000,2000}/sweep.sh` still `cd ..`. That was right
  before the folder move; they now need `../..`. They are copied unchanged, both here and in the repo.
