"""Collect per-sample GapSealer results: summary table, all plastomes in one FASTA, one coverage PDF.
usage: gs_summary.py --outdir summary --final final --selected samples_selected.tsv --stats *.json --pages *.json"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g
import gs_plot

ap = argparse.ArgumentParser()
ap.add_argument("--outdir", required=True)
ap.add_argument("--final", required=True)
ap.add_argument("--selected", required=True)
ap.add_argument("--stats", nargs="*", default=[])
ap.add_argument("--pages", nargs="*", default=[])
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
why = {}
if os.path.exists(a.selected):
    for line in open(a.selected):
        if line.startswith("#") or line.startswith("sample\t") or "\t" not in line:
            continue
        s, r = line.rstrip("\n").split("\t", 1)
        why[s] = r
rows = [json.load(open(p)) for p in a.stats]
cols = ["sample", "verdict", "use", "qc_flags", "selected_because"]
for r in rows:
    r["selected_because"] = why.get(r.get("sample"), "")
    for k in r:
        if k not in cols:
            cols.append(k)
with open(os.path.join(a.outdir, "GapSealer_summary.tsv"), "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in sorted(rows, key=lambda r: r.get("sample", "")):
        o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
allseq = {}
for r in rows:
    f = os.path.join(a.final, f"{r.get('sample')}_GapSealer.fasta")
    allseq.update(g.read_fasta(f))
g.write_fasta(os.path.join(a.outdir, "GapSealer_plastomes.fasta"), allseq)
# per sample the plastome the QC recommends: GapSealer's, or the earlier (prior) one when GapSealer's
# fails QC or holds fewer unique called bases
rec = {}
for r in rows:
    s_ = r.get("sample")
    pl = r.get("prior_label") or "prior"
    if r.get("use") == pl and r.get("prior_file") and os.path.exists(r["prior_file"]):
        sq = g.read_fasta(r["prior_file"])
        if sq:
            rec[f"{s_}_{pl}"] = max(sq.values(), key=len)
            continue
    sq = g.read_fasta(os.path.join(a.final, f"{s_}_GapSealer.fasta"))
    if sq:
        rec[f"{s_}_GapSealer"] = next(iter(sq.values()))
g.write_fasta(os.path.join(a.outdir, "GapSealer_recommended.fasta"), rec)
pages = [p for p in a.pages if os.path.getsize(p) > 3]
if pages:
    gs_plot.combine(sorted(pages), os.path.join(a.outdir, "GapSealer_coverage_plots.pdf"))
n = len(rows)
closed = sum(r.get("status") == "closed_circle" for r in rows)
gapped = sum(r.get("status") == "draft_with_gaps" for r in rows)
gain = [r["called_bases_gain"] for r in rows if isinstance(r.get("called_bases_gain"), int)]
print(f"{n} samples: {closed} closed circles, {gapped} drafts with gaps, {n - closed - gapped} other")
if gain:
    print(f"unique called bases compared with the earlier plastomes (sequence repeated outside the IR not counted): "
          f"median gain {g.median(gain):,.0f} bp; {sum(x > 0 for x in gain)} better, {sum(x < 0 for x in gain)} worse")
v = [r.get("verdict") for r in rows]
print(f"QC: {v.count('pass')} pass, {v.count('check')} check, {v.count('fail')} fail; recommended: "
      f"{sum(r.get('use') == 'GapSealer' for r in rows)} GapSealer, "
      f"{sum(r.get('use') not in (None, 'GapSealer', 'GapSealer, check by hand') for r in rows)} earlier assembly "
      f"(GapSealer_recommended.fasta)")
