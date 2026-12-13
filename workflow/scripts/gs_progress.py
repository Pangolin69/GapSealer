"""GapSealer progress bars, C64 style.

  filter            read Snakemake output on stdin, pass every line through, and print a progress
                    bar whenever Snakemake reports 'N of M steps (P%) done' (used by the launcher)
  status [LOG]      show the progress of a run from its Snakemake log (default: the newest log in
                    .snakemake/log/): the whole run, each step, running and failed jobs
  status -w [LOG]   the same, refreshed every 20 seconds until the run ends (Ctrl-C to leave)
"""
import glob
import os
import re
import sys
import time
from datetime import datetime

BASES = "TAAGGCTAGCTAATCGGATCAGGTTCAAGCTTAGCAATCGTAGGCATCCGATTAGC"
WIDTH = 32
STEP_NAMES = ["trim", "candidates", "choose_reference", "prep", "assemble", "scaffold", "polish", "finalise", "summary"]
COLOUR = sys.stdout.isatty() and os.environ.get("GAPSEALER_COLOR", "1") != "0"
BG, FG, HI, RED, END = ("\033[48;2;53;40;121m", "\033[38;2;134;122;222m", "\033[38;2;255;255;255m",
                        "\033[38;2;255;119;119m", "\033[0m") if COLOUR else ("",) * 5


def bar(done, total, width=WIDTH):
    """The filled part is a run of bases, as if piped out of the flute; the rest is dots."""
    total = max(total, 1)
    n = min(width, round(width * done / total))
    return "[" + BASES[:n] + "." * (width - n) + "]"


def hms(sec):
    sec = int(max(0, sec))
    h, m = divmod(sec // 60, 60)
    return f"{h}H{m:02d}M" if h else f"{m}M{sec % 60:02d}S"


def line(txt, colour=FG):
    print(f"{BG}{colour}{txt.ljust(78)}{END}" if COLOUR else txt, flush=True)


PROG = re.compile(r"^(\d+) of (\d+) steps \((\d+)%\) done")


def filter_mode():
    t0, last = time.time(), None
    for raw in sys.stdin:
        sys.stdout.write(raw)
        sys.stdout.flush()
        m = PROG.match(raw.strip())
        if m:
            d, t, p = int(m.group(1)), int(m.group(2)), int(m.group(3))
            if (d, t) == last:
                continue
            last = (d, t)
            el = time.time() - t0
            eta = f"ETA {hms(el / d * (t - d))}" if 0 < d < t else ""
            line(f"GAPSEALER {bar(d, t)} {p:3d}%  {d} OF {t} STEPS  {hms(el)} {eta}", HI)
            if d == t:
                line("READY.", HI)
        elif raw.startswith("Nothing to be done"):
            line("GAPSEALER: NOTHING TO DO, EVERY PLASTOME IS ALREADY SEALED.  READY.", HI)


def parse(log):
    jobs, done, failed, totals, step = {}, set(), set(), {}, None
    start = prog = None
    ended = False
    cur = None
    in_stats = False
    for raw in open(log, errors="replace"):
        s = raw.rstrip("\n")
        if start is None:
            m = re.match(r"^\[(\w{3} \w{3} +\d+ [\d:]+ \d{4})\]", s)
            if m:
                start = datetime.strptime(re.sub(" +", " ", m.group(1)), "%a %b %d %H:%M:%S %Y")
        if s.startswith("Job stats:"):
            in_stats, totals = True, {}
            continue
        if in_stats:
            f = s.split()
            if len(f) == 2 and f[1].isdigit():
                if f[0] == "total":
                    in_stats = False
                else:
                    totals[f[0]] = int(f[1])
            elif not s.strip():
                in_stats = False
            continue
        m = re.match(r"^(?:local)?rule (\S+):$", s)
        if m:
            cur = {"rule": m.group(1), "sample": ""}
            continue
        m = re.match(r"^Error in rule (\S+):$", s)
        if m:
            cur = {"rule": m.group(1), "error": True}
            continue
        if cur is not None:
            m = re.match(r"^\s+jobid: (\d+)", s)
            if m:
                j = int(m.group(1))
                if cur.get("error"):
                    failed.add(j)
                    jobs.setdefault(j, {"rule": cur["rule"], "sample": ""})
                    cur = None
                else:
                    jobs[j] = cur
                continue
            m = re.match(r"^\s+wildcards: .*sample=([^,\s]+)", s)
            if m:
                cur["sample"] = m.group(1)
                continue
        m = re.match(r"^Finished job(?:id:)? (\d+)", s)
        if m:
            done.add(int(m.group(1)))
            continue
        m = PROG.match(s)
        if m:
            prog = (int(m.group(1)), int(m.group(2)))
        if s.startswith("Complete log") or s.startswith("Nothing to be done"):
            ended = True
    return jobs, done, failed, totals, start, prog, ended


def newest_log():
    logs = sorted(glob.glob(".snakemake/log/*.snakemake.log"), key=os.path.getmtime)
    return logs[-1] if logs else None


def status_mode(log):
    jobs, done, failed, totals, start, prog, ended = parse(log)
    total = sum(totals.values()) or 1
    d = prog[0] if prog else len(done)
    if prog:
        total = prog[1]
    finished_run = d >= total
    running = [] if ended else [j for j in jobs if j not in done and j not in failed]
    alive = not ended and ((time.time() - os.path.getmtime(log)) < 3600 or bool(running))
    stop = datetime.fromtimestamp(os.path.getmtime(log)) if (ended or not alive) else datetime.now()
    el = (stop - start).total_seconds() if start else 0
    if COLOUR:
        print("\033[2J\033[H", end="")
    vf = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "VERSION")
    ver = "V" + open(vf).read().strip() if os.path.exists(vf) else ""
    line(f"**** GAPSEALER {ver} STATUS ****".center(78), HI)
    line("")
    line(f"LOG {os.path.basename(log)}")
    if start:
        line(f"STARTED {start:%Y-%m-%d %H:%M}   {'RAN FOR' if ended else 'ELAPSED'} {hms(el)}")
    line("")
    eta = f"ETA {hms(el / d * (total - d))}" if 0 < d < total and el else ""
    line(f"{'ALL STEPS':<17}{bar(d, total)} {100 * d // max(total, 1):3d}%  {d}/{total} {eta}", HI)
    for r in STEP_NAMES:
        if r not in totals:
            continue
        rd = sum(1 for j in done if jobs.get(j, {}).get("rule") == r)
        rf = sum(1 for j in failed if jobs.get(j, {}).get("rule") == r)
        extra = f" {rf} FAILED" if rf else ""
        line(f"{r.upper():<17}{bar(rd, totals[r])} {100 * rd // max(totals[r], 1):3d}%  {rd}/{totals[r]}{extra}",
             RED if rf else FG)
    line("")
    if running:
        names = [f"{jobs[j]['rule']} {jobs[j]['sample']}".strip() for j in sorted(running)]
        line(f"RUNNING NOW ({len(running)})")
        for k in range(0, len(names), 3):
            line("  " + "   ".join(names[k:k + 3]))
    if failed:
        line(f"FAILED ({len(failed)}), logs in <output>/logs/<step>/<sample>.log", RED)
        names = [f"{jobs[j]['rule']} {jobs[j]['sample']}".strip() for j in sorted(failed)]
        for k in range(0, len(names), 3):
            line("  " + "   ".join(names[k:k + 3]), RED)
    line("")
    if finished_run:
        line("ALL PLASTOMES SEALED.  READY.", HI)
    elif ended:
        line(f"THE RUN HAS ENDED WITH {len(failed)} FAILED STEP(S).", RED)
        line("SUBMIT AGAIN AFTER A FIX; FINISHED STEPS ARE KEPT AND ONLY THE REST IS RUN.", RED)
        line("READY.", HI)
    elif not alive:
        line("THE LOG HAS NOT MOVED FOR AN HOUR: THE JOB HAS PROBABLY STOPPED (CHECK squeue).", RED)
        line("READY.", HI)
    else:
        line("READY.", HI)
    return finished_run or not alive


def main():
    args = sys.argv[1:]
    if not args or args[0] in ("-h", "--help"):
        print(__doc__)
        return
    if args[0] == "filter":
        filter_mode()
        return
    if args[0] == "status":
        watch = "-w" in args
        rest = [x for x in args[1:] if x != "-w"]
        log = rest[0] if rest else newest_log()
        if not log or not os.path.exists(log):
            print("No Snakemake log found. Run this from the run folder (where you started gapsealer run), or give the log file.")
            sys.exit(1)
        while True:
            end = status_mode(log)
            if not watch or end:
                break
            try:
                time.sleep(20)
            except KeyboardInterrupt:
                break
            if not rest:
                log = newest_log() or log


if __name__ == "__main__":
    main()
