"""progress.py -- progress bars for the zero-thickness-plate queues, local and remote, read-only.

The runs are headless background jobs; this only READS their logs, so it can be started and stopped
(Ctrl-C) at any time without touching them.  Per queue, two lines: what is running (case, iteration,
s/iteration from the solver's own ExecutionTime, time left, ETA), then two bars, the queue (cases done,
the running one counted fractionally) and the running case.

Transient runs (TRANSIENT, e.g. the shedding-onset runs of onset/run_onset_chunks.sh) are tracked in
simulated time: t against its end, wall seconds per unit of t from the newest chunk log, and the latest
C_L minus the steady value the run started from (onset/<case>/CL_STEADY), the quantity being watched.

  python progress.py              one snapshot (works through `!` in Claude Code)
  python progress.py --active     the same, without the queues and runs that have finished
  python progress.py --follow     live, in your own terminal: redrawn in place every 30 s (remote
                                  machines read every 60 s) on the terminal's alternate screen, sized to
                                  the window; Ctrl-C restores the terminal.  Needs a real terminal, so
                                  not through `!` (there it would only print copy after copy).

Edit QUEUES when a queue is added.  Remote machines are read over ssh with one call per refresh.
"""
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path

HERE = Path(__file__).resolve().parent
CFD_USER = os.environ.get("CFD_USER", "$CFD_USER")       # cfd-test login (OS Login, sudo)
CFD = ["ssh", "-o", "BatchMode=yes", "-l", CFD_USER, "cfd-test", "sudo", "bash", "-s"]
HOST_B = os.environ.get("HOST_B", "$HOST_B")                                # the second remote machine
REMOTE_B_DIR = os.environ.get("REMOTE_B_DIR", "$REMOTE_B_DIR")
NAB = ["ssh", "-o", "BatchMode=yes", HOST_B, "bash", "-s"]
NT = f"{REMOTE_B_DIR}/ztp_tight"
# label, ssh command (None = this machine), case folder, angles in run order, first and last iteration
# (either one pair for the queue, or a dict angle -> (first, last) when the cases differ)
QUEUES = [
    ("this machine  fold Re500, ascending", None, str(HERE / "fold/re500_asc"),
     [7, 8, 9, 9.5, 10, 10.5, 11, 12], 0, 10000),
    ("cfd-test      Re700 tight extension", CFD, "/home/raji/cases/ztp_tight/re700",
     [4, 4.25, 4.5], 9000, 12000),
    ("cfd-test      fold Re500, descending", CFD, "/home/raji/cases/ztp_fold/re500_desc",
     [12, 11, 10.5, 10, 9.5, 9], 0, 10000),
    ("machine B  A1 Re500 tight extension", NAB, f"{NT}/re500", [4.5, 4.75, 5], 9000, 14000),
    ("machine B  A2 Re900 tight extension", NAB, f"{NT}/re900", [0, 0.75], {0: 6000, 0.75: 9000},
     {0: 12000, 0.75: 14000}),
    ("machine B  B  Re900 tight extension", NAB, f"{NT}/re900", [3, 3.25, 3.75, 4.25, 4.5],
     {3: 9000, 3.25: 9000, 3.75: 9000, 4.25: 9000, 4.5: 15000},
     {3: 14000, 3.25: 14000, 3.75: 14000, 4.25: 14000, 4.5: 20000}),
    ("machine B  fold Re500 9.5-11 extension", NAB, f"{REMOTE_B_DIR}/ztp_fold/re500_ext",
     [9.5, 10, 10.5, 11], 10000, 30000),
]
# transient runs: label, ssh command (None = this machine), case folder, end time
TRANSIENT = [
    ("this machine  onset Re500 9 deg", None, str(HERE / "onset/marg_a9"), 100.1),
    ("this machine  onset Re500 10 deg", None, str(HERE / "onset/marg_a10"), 100.1),
    ("this machine  onset Re500 11 deg", None, str(HERE / "onset/marg_a11"), 100.1),
    ("this machine  onset Re500 11.5 deg (12 deg mode)", None, str(HERE / "onset/marg_a11.5"), 100.1),
    ("this machine  onset Re500 11.75 deg (12 deg mode)", None, str(HERE / "onset/marg_a11.75"), 100.1),
    ("cfd-test      onset Re500 9.5 deg", CFD, "/home/raji/cases/ztp_onset/marg_a9.5", 100.1),
    ("cfd-test      onset Re500 12 deg", CFD, "/home/raji/cases/ztp_onset/marg_a12", 100.1),
    ("machine B     fields Re500 15 deg", NAB, f"{REMOTE_B_DIR}/ztp_onset/marg_a15", 200),
    ("cfd-test      plunge test 0.5deg Tp 0.1", CFD, "/home/raji/cases/ztp_plunge/plunge_test", 20),
]

# For each case: last iteration, End present, s/iteration over the last ~50 iterations, log age (s).
PROBE = r'''
for C in "$@"; do L=$C/log.steady
  if [ -f "$L" ]; then
    tail -c 300000 "$L" | grep -a -E '^(Time = |ExecutionTime|End)' | awk -v c="$C" -v age=$(( $(date +%s) - $(stat -c %Y "$L") )) '
      /^Time = /{t=$3+0; ts[++n]=t} /^ExecutionTime/{e[n]=$3+0; m=n; if(!f) f=n} /^End/{end=1}
      END{k=(m-50>f?m-50:f); r=(m>k && ts[m]>ts[k])?(e[m]-e[k])/(ts[m]-ts[k]):0;
          printf "%s %s %d %.4f %d\n", c, t+0, end+0, r, age}'
  else echo "$C - 0 0 0"; fi
done
'''


# For each transient case: time reached, End in the newest chunk log, wall s per unit of simulated time
# over its last ~50 steps (ExecutionTime restarts in every chunk), log age (s), latest C_L, steady C_L.
PROBE_T = r'''
for C in "$@"; do L=$(ls -t "$C"/log.run_* 2>/dev/null | head -1)
  if [ -n "$L" ]; then
    F=$(ls -d "$C"/postProcessing/forceCoeffs/*/ 2>/dev/null | sort -t/ -k1 | awk -F/ '{print $(NF-1), $0}' | sort -g | tail -1 | cut -d' ' -f2)
    CL=$(tail -1 "$F"forceCoeffs.dat 2>/dev/null | awk '{print $4}'); CS=$(cat "$C"/CL_STEADY 2>/dev/null)
    tail -c 300000 "$L" | grep -a -E '^(Time = |ExecutionTime|End)' | awk -v c="$C" -v cl="${CL:-nan}" -v cs="${CS:-nan}" \
      -v age=$(( $(date +%s) - $(stat -c %Y "$L") )) '
      /^Time = /{t=$3+0; ts[++n]=t} /^ExecutionTime/{e[n]=$3+0; m=n; if(!f) f=n} /^End/{end=1}
      END{k=(m-50>f?m-50:f); r=(m>k && ts[m]>ts[k])?(e[m]-e[k])/(ts[m]-ts[k]):0;
          printf "%s %s %d %.4f %d %s %s\n", c, t+0, end+0, r, age, cl, cs}'
  else echo "$C - 0 0 0 nan nan"; fi
done
'''


def probe_t(ssh, dirs):
    script = "set -- " + " ".join(dirs) + "\n" + PROBE_T
    try:
        out = subprocess.run(ssh if ssh else ["bash", "-s"], input=script, capture_output=True, text=True,
                             timeout=120).stdout
    except subprocess.TimeoutExpired:
        return None
    rows = {}
    for line in out.splitlines():
        f = line.split()
        if len(f) == 7 and f[0] in dirs:
            rows[f[0]] = (None if f[1] == "-" else float(f[1]), f[2] == "1", float(f[3]), int(f[4]),
                          float(f[5]), float(f[6]))
    return rows


def probe(ssh, dirs):
    script = "set -- " + " ".join(dirs) + "\n" + PROBE
    cmd = ssh if ssh else ["bash", "-s"]
    try:
        out = subprocess.run(cmd, input=script, capture_output=True, text=True, timeout=120).stdout
    except subprocess.TimeoutExpired:
        return None
    rows = {}
    for line in out.splitlines():
        f = line.split()
        if len(f) == 5 and f[0] in dirs:
            rows[f[0]] = (None if f[1] == "-" else float(f[1]), f[2] == "1", float(f[3]), int(f[4]))
    return rows


def bar(frac, width):
    frac = min(max(frac, 0.0), 1.0); k = int(round(width * frac))
    return "\u2588" * k + "\u2591" * (width - k)


def render(cache, cols=100, active=False):
    """Two lines per queue, every line at most cols wide (wider lines wrap and break the redraw)."""
    cols = max(cols, 60)
    out = [datetime.now().strftime("%Y-%m-%d %H:%M:%S") + "   (read-only; the runs are not affected)"]
    w = max(8, (cols - 34) // 2)                                     # two bars plus their labels
    for label, ssh, folder, angles, I0, I1 in QUEUES:
        rows = cache.get(label)
        r0 = (lambda a: I0[a]) if isinstance(I0, dict) else (lambda a: I0)
        r1 = (lambda a: I1[a]) if isinstance(I1, dict) else (lambda a: I1)
        if rows is None:
            out += [f"{label}   (machine not reachable)"[:cols], ""]; continue
        done, cur, rate = 0, None, 0.0
        for a in angles:
            t, end, r, age = rows.get(f"{folder}/steady_aoa{a:g}", (None, False, 0, 0))
            if t is not None and end and t >= r1(a):
                done += 1
            elif t is not None and not end and t >= r0(a) and cur is None:
                cur, rate = (a, t, age), r
        n = len(angles)
        if cur:
            a, t, age = cur
            cf = (t - r0(a)) / (r1(a) - r0(a))
            rest = angles[angles.index(a) + 1:]
            left = ((r1(a) - t) + sum(r1(b) - r0(b) for b in rest)) * rate
            eta = (datetime.now() + timedelta(seconds=left)).strftime("%a %H:%M") if rate else "?"
            h, m = divmod(int(left) // 60, 60)
            if age > 600:                                            # a dead job must not look alive
                status = f"{a:g}\u00b0 {t - r0(a):.0f}/{r1(a) - r0(a)} it \u2014 STOPPED? log silent {age // 3600}h{age % 3600 // 60:02d}"
            else:
                status = f"{a:g}\u00b0 {t - r0(a):.0f}/{r1(a) - r0(a)} it, {rate:.2f} s/it, {h}h{m:02d} left, ETA {eta}"
        else:
            cf = 0.0
            status = "complete" if done == n else "waiting (nothing running)"
        frac = (done + cf) / n
        if active and done == n:
            continue
        out.append(f"{label.strip()} \u2014 {status}"[:cols])
        out.append(f"  queue {bar(frac, w)} {done}/{n}   case {bar(cf, w)} {100 * cf:3.0f}%"[:cols])
    tr = [q for q in TRANSIENT if not (active and cache.get(q[0]) and
          all(v[0] is not None and v[1] and v[0] >= q[3] - 1e-9 for v in cache[q[0]].values()))]
    if tr:
        out.append("transient runs (progress in simulated time t):")
    for label, ssh, case, tend in tr:
        rows = cache.get(label)
        if rows is None:
            out += [f"{label}   (machine not reachable)"[:cols], ""]; continue
        t, end, rate, age, cl, cs = rows.get(case, (None, False, 0, 0, float("nan"), float("nan")))
        if t is None:
            status, frac = "not started", 0.0
        elif end and t >= tend - 1e-9:
            status, frac = f"complete at t = {t:g}", 1.0
        else:
            frac = t / tend; left = (tend - t) * rate
            eta = (datetime.now() + timedelta(seconds=left)).strftime("%a %H:%M") if rate else "?"
            h, m = divmod(int(left) // 60, 60)
            if age > 600:
                status = f"t {t:.2f}/{tend:g} \u2014 STOPPED? log silent {age // 3600}h{age % 3600 // 60:02d}"
            else:
                status = f"t {t:.2f}/{tend:g}, {rate:.0f} s per unit t, {h}h{m:02d} left, ETA {eta}"
        dcl = f"   C_L {cl:.6f}, minus steady {cl - cs:+.2e}" if cl == cl and cs == cs else ""
        out.append(f"{label.strip()} \u2014 {status}"[:cols])
        out.append(f"  run   {bar(frac, w)} {100 * frac:3.0f}%{dcl}"[:cols])
    return "\n".join(out)


def poll(cache, polled, force):
    now = time.time()
    for label, ssh, folder, angles, *_ in QUEUES:
        if force or label not in polled or now - polled[label] >= (60 if ssh else 30):
            cache[label] = probe(ssh, [f"{folder}/steady_aoa{a:g}" for a in angles])
            polled[label] = now
    for label, ssh, case, _ in TRANSIENT:
        if force or label not in polled or now - polled[label] >= (60 if ssh else 30):
            cache[label] = probe_t(ssh, [case])
            polled[label] = now


def main():
    cache, polled = {}, {}
    if "--follow" not in sys.argv:
        poll(cache, polled, True)
        print(render(cache, shutil.get_terminal_size((100, 40)).columns, "--active" in sys.argv)); return
    if not sys.stdout.isatty():
        sys.exit("--follow needs a real terminal (it redraws in place). Run it in your own terminal, "
                 "or use the one-shot form here.")
    sys.stdout.write("\033[?1049h\033[?25l")                        # alternate screen, hide cursor
    try:
        first = True
        while True:
            cols, rows = shutil.get_terminal_size((100, 40))
            if first:
                sys.stdout.write("\033[H\033[2Jreading the queues ...\n"); sys.stdout.flush()
            poll(cache, polled, first); first = False
            lines = render(cache, cols - 1, "--active" in sys.argv).split("\n") + ["", "Ctrl-C to stop"]
            if len(lines) > rows - 1:                                  # never scroll: cut to the window
                lines = lines[:rows - 2] + [f"(window too short: {len(lines)} lines needed)"]
            sys.stdout.write("\033[H\033[2J" + "\n".join(lines)); sys.stdout.flush()
            time.sleep(30)
    except KeyboardInterrupt:
        pass
    finally:
        sys.stdout.write("\033[?25h\033[?1049l"); sys.stdout.flush()   # cursor back, normal screen


if __name__ == "__main__":
    main()
