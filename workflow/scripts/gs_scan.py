"""Scan a KASVIO results folder and write the GapSealer sample list (gapsealer_list.txt).

Every sample of the KASVIO run is listed with how KASVIO built its plastome, its length and its
N bases. Samples GapSealer would take by default (KASVIO plastome with N, or none) are active lines;
closed circles are listed commented out (# ...), and samples KASVIO never cleaned reads for are
marked #! because GapSealer cannot run them. Edit the file, set sample_list: use: true in
config.yaml, and GapSealer runs exactly the active lines.
Standard library only, so it runs on a login node without the GapSealer environment.
usage: gs_scan.py KASVIO_results_folder out.txt version
"""
import csv
import datetime
import os
import sys

kas, out, version = sys.argv[1], sys.argv[2], sys.argv[3]
kas = os.path.abspath(kas)
if not os.path.isdir(kas):
    sys.exit(f"KASVIO results folder not found: {kas}")
P = lambda *x: os.path.join(kas, *x)

# every sample KASVIO knows: its samples.tsv (the original read list), plus any cleaned-read folder
samples, raw = [], {}
if os.path.exists(P("samples.tsv")):
    for row in csv.DictReader(open(P("samples.tsv")), delimiter="\t"):
        s = row.get("sample") or next(iter(row.values()))
        samples.append(s)
        raw[s] = row.get("r1", "")
if os.path.isdir(P("01_reads")):
    for s in sorted(os.listdir(P("01_reads"))):
        if os.path.isdir(P("01_reads", s)) and s not in samples:
            samples.append(s)
if not samples:
    sys.exit(f"no samples found in {kas} (no samples.tsv and no 01_reads folder)")

summary_route = {}
if os.path.exists(P("09_summary", "summary.tsv")):
    for row in csv.DictReader(open(P("09_summary", "summary.tsv")), delimiter="\t"):
        if row.get("sample"):
            summary_route[row["sample"]] = row.get("route") or row.get("draft_route") or ""


def first_line(path):
    try:
        with open(path) as fh:
            return fh.readline().strip().split("\t")[0]
    except OSError:
        return ""


def plastome(path):
    if not os.path.exists(path):
        return None, None
    seq = "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()
    return len(seq), seq.count("N")


def route_label(route, n):
    r = route.lower()
    if n == 0 and ("circ" in r or "complete" in r or "closed" in r or "getorganelle" in r and "scaff" not in r):
        return "GetOrganelle closed circle"
    if "reference_consensus_over_scaffold" in r:
        return "reference assisted (read consensus kept over the scaffold)"
    if "reference_consensus" in r or "consensus" in r:
        return "reference assisted (read consensus on the nearest reference)"
    if "hybpiper" in r:
        return "HybPiper supercontigs, scaffolded"
    if "scaff" in r or "contig" in r:
        return "de novo contigs, scaffolded"
    if n == 0:
        return "closed circle"
    return route or "route unknown"


rows = []
for s in samples:
    cleaned = os.path.exists(P("01_reads", s, "R1.fq.gz"))
    length, n = plastome(P("05_standardised", f"{s}.fasta"))
    route = first_line(P("04_draft", s, "route.txt")) or summary_route.get(s, "")
    go = first_line(P("03_getorganelle", "selected", f"{s}.status"))
    if not cleaned:
        status, action = "not processed by KASVIO (no cleaned reads)", "cannot"
    elif length is None:
        status = "no KASVIO plastome" + (" (KASVIO failed or is still running)" if not route else f" ({route})")
        action = "run"
    elif n == 0:
        status, action = route_label(route, 0), "skip"
    else:
        status, action = f"{route_label(route, n)}; {n:,} N", "run"
    rows.append((s, action, status, length, n, route, go))

now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
nrun = sum(r[1] == "run" for r in rows)
with open(out, "w") as o:
    o.write(f"# GapSealer v{version} sample list for {kas}\n# made {now} by scan_results.sh\n#\n")
    o.write("# GapSealer runs every line that does not start with #, when config.yaml has\n"
            "#   sample_list:\n#     use: true\n#     file: gapsealer_list.txt\n"
            "# Delete a line (or put # in front) to leave a sample out. Remove the # in front of a\n"
            "# closed sample to run it anyway. Lines marked #! have no KASVIO-cleaned reads and cannot run.\n"
            "# Only the first column (the sample name) is read; the rest is information.\n#\n")
    o.write("# sample\tKASVIO status\tlength_bp\tN_bases\tKASVIO route\tGetOrganelle\n")
    for tag, title in (("run", "would run (KASVIO plastome with N, or none)"),
                       ("skip", "closed by KASVIO (not run unless you remove the #)"),
                       ("cannot", "cannot run (no KASVIO-cleaned reads)")):
        group = [r for r in rows if r[1] == tag]
        if not group:
            continue
        o.write(f"#\n# ---- {title}: {len(group)}\n")
        prefix = {"run": "", "skip": "# ", "cannot": "#! "}[tag]
        for s, _, status, length, n, route, go in group:
            o.write(f"{prefix}{s}\t{status}\t{length if length is not None else '-'}\t"
                    f"{n if n is not None else '-'}\t{route or '-'}\t{go or '-'}\n")

print(f"GapSealer v{version}: {len(rows)} samples in {kas}")
print(f"  would run: {nrun}   closed by KASVIO: {sum(r[1] == 'skip' for r in rows)}   "
      f"no cleaned reads: {sum(r[1] == 'cannot' for r in rows)}")
print(f"  list written to {out}")
