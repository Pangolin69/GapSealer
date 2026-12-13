"""Gene map, gap and low-confidence tables, coverage plot page, QC verdict and statistics for one GapSealer plastome.

usage: gs_finalise.py --sample S --fasta final.fasta --regions regions.json --depth dedup.depth
       --dup-stats markdup.txt --joins joins.tsv --scaffold scaffold.json --prep prep.json
       --proteins p.fa --rnas r.fa --outprefix out/S [--prior-final prior.fasta --prior-label KASVIO]
"""
import argparse
import collections
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g
import gs_plot

ap = argparse.ArgumentParser()
for k in ("sample", "fasta", "regions", "depth", "dup_stats", "joins", "scaffold", "prep", "proteins", "rnas",
          "outprefix"):
    ap.add_argument("--" + k.replace("_", "-"), required=True)
ap.add_argument("--prior-final", "--kasvio-final", dest="prior_final", default="",
                help="an earlier assembly of the same sample to compare with (optional)")
ap.add_argument("--prior-label", default="prior", help="name of the earlier assembly in tables and FASTA headers")
ap.add_argument("--polish-log", nargs="*", default=[])
ap.add_argument("--tblastn", default="tblastn")
ap.add_argument("--blastn", default="blastn")
ap.add_argument("--minimap2", default="minimap2")
ap.add_argument("--ref-std", default="", help="the reference plastome used (ref_std.fa) for the order check")
a = ap.parse_args()
P = a.outprefix
name, seq = next(iter(g.read_fasta(a.fasta).items()))
L = len(seq)
reg = json.load(open(a.regions))
REG = {k: tuple(reg[k]) for k in ("LSC", "IRb", "SSC", "IRa") if k in reg}
depth = [0] * L
for line in open(a.depth):
    f = line.split()
    if len(f) == 3:
        depth[int(f[1]) - 1] = int(f[2])
called = [depth[i] for i in range(L) if seq[i] != "N"]
med = g.median(called)


def region(p):
    for n, (s, e) in REG.items():
        if s <= p <= e:
            return n
    return "NA"


# ------------------------------------------------------------------ annotation (tblastn/blastn against the reference gene set)
tmp = os.path.dirname(os.path.abspath(P)) or "."
hits = []
for q, prog, ev, kind in ((a.proteins, a.tblastn, "1e-5 -seg no", "p"), (a.rnas, a.blastn + " -task blastn", "1e-8 -dust no", "r")):
    out = g.run(f"{prog} -query {q} -subject {a.fasta} -outfmt '6 qseqid sseqid pident length qstart qend sstart send "
                f"evalue bitscore qlen' -evalue {ev}", check=False)
    for line in out.splitlines():
        qn, s, pid, ln, qs, qe, ss, se, e, bs, ql = line.split("\t")
        ss, se = int(ss), int(se)
        hits.append(dict(g=qn.split("_")[0], a=min(ss, se), b=max(ss, se), st="+" if se > ss else "-", bs=float(bs),
                         qs=int(qs), qe=int(qe), ql=int(ql), pid=float(pid)))
hits.sort(key=lambda h: -h["bs"])
kept = []
for h in hits:
    if any(min(h["b"], k["b"]) - max(h["a"], k["a"]) > 0.5 * (h["b"] - h["a"]) for k in kept):
        continue
    kept.append(h)
kept.sort(key=lambda h: (h["g"], h["st"], h["a"]))
genes = []
for h in kept:
    if genes and genes[-1]["g"] == h["g"] and genes[-1]["st"] == h["st"] and h["a"] - genes[-1]["b"] < 3000:
        genes[-1]["b"] = max(genes[-1]["b"], h["b"])
        genes[-1]["parts"].append(h)
    else:
        genes.append(dict(g=h["g"], a=h["a"], b=h["b"], st=h["st"], parts=[h]))
rows = []
for G in genes:
    ql = G["parts"][0]["ql"]
    cov = set()
    for p in G["parts"]:
        cov |= set(range(p["qs"], p["qe"] + 1))
    frac = len(cov) / ql
    pid = sum(p["pid"] * (p["qe"] - p["qs"] + 1) for p in G["parts"]) / sum(p["qe"] - p["qs"] + 1 for p in G["parts"])
    r1, r2 = region(G["a"]), region(G["b"])
    notes = []
    if "N" in seq[G["a"] - 1:G["b"]]:
        notes.append("contains an N gap")
    if frac < 0.6:
        notes.append("partial hit (pseudogene, fragment, or gene at a region boundary)")
    rows.append([G["g"], r1 if r1 == r2 else f"{r1}/{r2}", G["a"], G["b"], G["st"], len(G["parts"]), round(frac, 2),
                 round(pid, 1), "; ".join(notes)])
rows.sort(key=lambda r: r[2])
with open(P + "_gene_table.tsv", "w") as o:
    o.write("gene\tregion\tstart\tend\tstrand\tblast_parts\treference_query_coverage\tmean_identity_pct\tnote\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
sid = name
with open(P + "_genes.gff3", "w") as o:
    o.write(f"##gff-version 3\n##sequence-region {sid} 1 {L}\n")
    for n, (s, e) in REG.items():
        o.write(f"{sid}\tGapSealer\trepeat_region\t{s}\t{e}\t.\t+\t.\tID={n};Name={n}\n")
    for i, r in enumerate(rows):
        note = f";Note={r[8].replace(';', ',')}" if r[8] else ""
        o.write(f"{sid}\tGapSealer_blast\tgene\t{r[2]}\t{r[3]}\t.\t{r[4]}\t.\tID=g{i + 1};Name={r[0]};"
                f"identity={r[7]};qcov={r[6]}{note}\n")
    for m in re.finditer("N+", seq):
        o.write(f"{sid}\tGapSealer\tassembly_gap\t{m.start() + 1}\t{m.end()}\t.\t+\t.\tID=gap{m.start() + 1};"
                f"Note=gap of {m.end() - m.start()} N, no read spans it\n")
core = [g_ for g_ in ("rbcL", "psbA", "matK", "ndhF", "ycf1", "rpoB", "rpoC1", "rpoC2", "atpA", "psaA", "psaB", "ycf2")]
found = {r[0] for r in rows if r[6] >= 0.6}
ref_genes = {n.split("_")[0] for n in g.read_fasta(a.proteins)} | {n.split("_")[0] for n in g.read_fasta(a.rnas)}


def near(s, e):
    return ",".join(sorted({r[0] for r in rows if r[2] <= e and r[3] >= s})) or "intergenic"


# ------------------------------------------------------------------ gaps and low-confidence regions
gaps = [(m.start() + 1, m.end()) for m in re.finditer("N+", seq)]
with open(P + "_gaps.tsv", "w") as o:
    o.write("gap\tstart\tend\tN_length\tregion\tgenes_overlapping\tleft_flank_60bp\tright_flank_60bp\n")
    for i, (s, e) in enumerate(gaps, 1):
        o.write(f"{i}\t{s}\t{e}\t{e - s + 1}\t{region(s)}\t{near(s - 1, e + 1)}\t{seq[max(0, s - 61):s - 1]}\t{seq[e:e + 60]}\n")


def runs(mask, minlen):
    r, i = [], 0
    while i < L:
        if mask[i]:
            j = i
            while j < L and mask[j]:
                j += 1
            if j - i >= minlen:
                r.append((i + 1, j))
            i = j
        else:
            i += 1
    return r


low = [(s, e) for s, e in runs([depth[i] <= 2 and seq[i] != "N" for i in range(L)], 5)
       if not any(gs - 150 <= s <= ge + 150 or gs - 150 <= e <= ge + 150 for gs, ge in gaps)]
hi = runs([depth[i] > 5 * med for i in range(L)], 50) if med else []
with open(P + "_low_confidence_regions.tsv", "w") as o:
    o.write("type\tstart\tend\tlength\tdepth_min_or_max\tgenes\tcomment\n")
    for s, e in low:
        o.write(f"low_depth\t{s}\t{e}\t{e - s + 1}\t{min(depth[s - 1:e])}\t{near(s, e)}\tsupported by <=2 unique reads\n")
    for s, e in hi:
        o.write(f"high_depth\t{s}\t{e}\t{e - s + 1}\t{max(depth[s - 1:e])}\t{near(s, e)}\tover 5x median after duplicate "
                f"removal; collapsed repeat or plastid-like copies elsewhere; length or copy number uncertain\n")

# ------------------------------------------------------------------ statistics
dup = collections.Counter()
for f in a.dup_stats.split(","):
    if not os.path.exists(f):
        continue
    for line in open(f):
        if ":" in line:
            k, v = line.split(":", 1)
            if v.strip().isdigit():
                dup[k.strip()] += int(v.strip())
pe_dup = dup.get("DUPLICATE TOTAL", 0)
total = dup.get("READ", 0) - dup.get("EXCLUDED", 0)
joins = [l.rstrip("\n").split("\t") for l in open(a.joins)][1:]
jt = collections.Counter(j[3] for j in joins)
scaf = json.load(open(a.scaffold))
prep = json.load(open(a.prep))
pol = []
for f in a.polish_log:
    if os.path.exists(f):
        t = open(f).read().strip().splitlines()
        pol.append(int(t[-1].split()[-1]) if t else 0)
kas = g.read_fasta(a.prior_final) if a.prior_final and os.path.exists(a.prior_final) else {}
kseq = max(kas.values(), key=len) if kas else ""
nonN = L - seq.count("N")


# ------------------------------------------------------------------ sequence repeated outside the IR
def repeated_outside_ir(fa, s_, reg_):
    """Bases in near-identical (95% or more) self-alignments of 1 kb or more, apart from the IR pair
    itself (the largest inverted alignment, and inverted pieces of it). A piece the assembly placed
    twice has two identical copies; real dispersed repeats in plastomes (an IR fragment next to an
    inversion breakpoint, for example) have diverged copies and are not counted. Of each pair the
    copy outside the IR is counted, else the later one."""
    Ls = len(s_)
    out = g.run(f"{a.minimap2} -c -x asm10 -X -N 50 -p 0.1 {fa} {fa} 2>/dev/null", check=False)
    hits = []
    for line in out.splitlines():
        f = line.split("\t")
        qs, qe, st, ts, te, mt, bl = int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]), int(f[9]), int(f[10])
        if bl < 1000:
            continue
        if st == "+" and max(qs, ts) - min(qe, te) < 2000:
            continue                               # the copies overlap or nearly touch: a tandem repeat
                                                   # (such as the accD domain) or the diagonal
        hits.append((qs, qe, st, ts, te, bl, mt / bl))
    inv = [h for h in hits if h[2] == "-"]
    ir = max(inv, key=lambda h: h[5]) if inv else None
    ov = lambda x, y, u, v: max(0, min(y, v) - max(x, u))
    in_ir = lambda x, y: bool(ir) and ov(x, y, ir[0], ir[1]) + ov(x, y, ir[3], ir[4]) >= 0.5 * (y - x)
    mark, mark_d = bytearray(Ls), bytearray(Ls)
    for qs, qe, st, ts, te, bl, idt in hits:
        if idt < 0.8:
            continue
        if st == "-" and in_ir(qs, qe) and in_ir(ts, te):
            continue
        if in_ir(qs, qe) != in_ir(ts, te):
            a_, b_ = (ts, te) if in_ir(qs, qe) else (qs, qe)
        else:
            a_, b_ = (qs, qe) if qs >= ts else (ts, te)
        (mark if idt >= 0.95 else mark_d)[a_:b_] = b"\x01" * (b_ - a_)
    return sum(mark), sum(1 for i_ in range(Ls) if mark_d[i_] and not mark[i_])


rep, rep_div = repeated_outside_ir(a.fasta, seq, REG)


# ------------------------------------------------------------------ order against a close reference
def order_jumps(fa, ref):
    """With a close reference, 2 kb windows of the plastome should follow it. A jump is a step of
    more than 10 kb, or a change of strand, between neighbouring windows that both map uniquely in
    the single-copy regions (the IR maps twice and is skipped)."""
    if not ref or not os.path.exists(ref):
        return 0
    W_ = 2000
    wins = {f"w{i}": seq[i:i + W_] for i in range(0, L - W_ + 1, W_) if seq[i:i + W_].count("N") < 100}
    wf = os.path.join(os.path.dirname(os.path.abspath(P)), "_windows.fa")
    g.write_fasta(wf, wins)
    pos = {}
    for line in g.run(f"{a.minimap2} -x asm10 {ref} {wf} 2>/dev/null", check=False).splitlines():
        f = line.split("\t")
        if int(f[11]) >= 30 and int(f[10]) >= 1000:
            pos.setdefault(f[0], []).append((int(f[7]), f[4]))
    os.remove(wf)
    seqp = [pos[k][0] for k in sorted(pos, key=lambda k: int(k[1:])) if len(pos[k]) == 1]
    # reference coordinates without the IRs, so the LSC runs straight on into the SSC; steps are
    # measured around this single-copy circle
    rr = prep.get("reference_regions") or {}
    rl = sum(len(x) for x in g.read_fasta(ref).values())
    if rr.get("IRb") and rr.get("IRa"):
        b1, b2 = rr["IRb"]
        a1 = rr["IRa"][0]
        sc = lambda p_: p_ if p_ < b1 else (p_ - (b2 - b1 + 1) if p_ < a1 else p_ - (b2 - b1 + 1) - (rl - a1 + 1))
        tot = rl - (b2 - b1 + 1) - (rl - a1 + 1)
    else:
        sc, tot = (lambda p_: p_), rl
    seqp = [(sc(p_), s_) for p_, s_ in seqp]
    step = lambda x, y: min((y - x) % max(tot, 1), (x - y) % max(tot, 1))
    return sum(1 for (p1, s1), (p2, s2) in zip(seqp, seqp[1:]) if s1 != s2 or step(p1, p2) > 10000)
kas_called = (len(kseq) - kseq.count("N")) if kseq else 0
status = "closed_circle" if not gaps and REG else ("draft_with_gaps" if REG else "no_IR_resolved")
st = collections.OrderedDict(
    sample=a.sample, status=status, length=L, gaps=len(gaps), N_bases=seq.count("N"),
    called_bases=nonN, GC_pct=round(100 * sum(seq.count(c) for c in "GC") / max(1, nonN), 2),
    LSC=REG["LSC"][1] - REG["LSC"][0] + 1 if "LSC" in REG else "", IR=REG["IRb"][1] - REG["IRb"][0] + 1 if "IRb" in REG else "",
    SSC=REG["SSC"][1] - REG["SSC"][0] + 1 if "SSC" in REG else "",
    median_depth_dedup=med, duplicate_pct=round(100 * pe_dup / total, 1) if total else "",
    joins_overlap=jt.get("overlap", 0), joins_near_overlap=jt.get("near_overlap", 0), joins_walk=jt.get("walk", 0),
    joins_gap=jt.get("gap", 0),
    polish_changes="+".join(map(str, pol)), low_depth_bp=sum(e - s + 1 for s, e in low),
    high_depth_runs=len(hi), genes_found=len({r[0] for r in rows if r[6] >= 0.6}), genes_in_reference_set=len(ref_genes),
    core_genes_missing=",".join(x for x in core if x not in found),
    reference=prep.get("reference_name", ""), reference_source=prep.get("reference_source", ""),
    seed_contigs=sum(prep.get("seed_counts", {}).values()), unplaced_chains=scaf.get("unplaced", ""),
    ir_boundaries=f"{scaf.get('ir_left_boundary', '-')}/{scaf.get('ir_right_boundary', '-')}",
    prior_label=a.prior_label if kseq else "",
    prior_length=len(kseq) if kseq else "", prior_called_bases=(len(kseq) - kseq.count("N")) if kseq else "",
    prior_N_bases=kseq.count("N") if kseq else "",
    repeated_outside_IR_bp=rep, diverged_repeat_bp=rep_div,
    called_bases_gain=(nonN - rep - kas_called) if kseq else "",
    reference_identity=scaf.get("reference_identity", ""),
    reference_ordered_gaps=scaf.get("reference_ordered_gaps", ""),
    foreign_stretches_removed=scaf.get("foreign_stretches_removed", ""))
# ------------------------------------------------------------------ verdict
fail, check = [], []
if rep >= 5000:
    fail.append(f"{rep / 1000:.1f} kb repeated outside the IR (a piece placed twice)")
elif rep >= 1000:
    check.append(f"{rep / 1000:.1f} kb repeated outside the IR")
if REG:
    irl = REG["IRb"][1] - REG["IRb"][0] + 1
    if not 8000 <= irl <= 45000:
        fail.append(f"IR {irl / 1000:.1f} kb, outside 8 to 45 kb")
if not 110000 <= L <= 220000:
    fail.append(f"length {L / 1000:.1f} kb, outside 110 to 220 kb")
miss = [x for x in core if x not in found]
if len(miss) >= 3:
    fail.append(f"core genes missing: {','.join(miss)}")
elif miss:
    check.append(f"core genes missing: {','.join(miss)}")
if rep_div >= 3000:
    check.append(f"{rep_div / 1000:.1f} kb of diverged plastid-like repeats outside the IR "
                 f"(nuclear or mitochondrial copies left in, or a real dispersed repeat)")
if scaf.get("close_reference"):
    jumps = order_jumps(a.fasta, a.ref_std)
    st["order_jumps_vs_close_reference"] = jumps
    if jumps >= 2:
        check.append(f"{jumps} jumps in order or strand against a close reference "
                     f"(identity {scaf.get('reference_identity')}): a rearrangement or a misjoin")
rog = scaf.get("reference_ordered_gaps") or 0
if rog and not scaf.get("close_reference"):
    check.append(f"{rog} gap(s) where only a distant reference (identity {scaf.get('reference_identity')}) "
                 f"decided order and orientation")
if not REG:
    check.append("no IR resolved")
verdict = "fail" if fail else ("check" if check else "pass")
better = nonN - rep >= kas_called
PL = a.prior_label
use = "GapSealer" if verdict != "fail" and (not kseq or better) else (PL if kseq else "GapSealer, check by hand")
st.update(verdict=verdict, qc_flags="; ".join(fail + check), use=use, prior_file=a.prior_final if kseq else "",
          use_because=("GapSealer failed QC" if verdict == "fail" and kseq else
                       f"the {PL} plastome has more unique called bases" if use == PL else
                       f"GapSealer passes QC and has at least as many unique called bases as the {PL} plastome" if kseq else
                       "no earlier plastome to compare"))
json.dump(st, open(P + "_stats.json", "w"), indent=1)

# ------------------------------------------------------------------ coverage page
note = f"GapSealer; {len(gaps)} gaps" if gaps else "GapSealer; closed circle"
note += "; PCR duplicates removed"
W, H, ops = gs_plot.page(a.sample, seq, depth, REG, note)
json.dump([W, H, ops], open(P + "_coverage_page.json", "w"))
gs_plot.write_pdf(P + "_coverage.pdf", [(W, H, ops)])
print(json.dumps(st))
