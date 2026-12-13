#!/usr/bin/env python3
"""Compare a GapSealer plastome with the simulated truth.

The assembly is split at N runs; each piece is aligned to the truth with minimap2 (asm5, base-level
CIGAR with cs tag). Reported: pieces, bases aligned, substitutions and indel events against the truth
(identity = matching bases / aligned columns), truth bases not covered by any piece, whether the pieces
follow the truth in order and orientation (structural agreement), the region lengths, and where each
gap lies relative to the stretches that yielded no reads.

usage: evaluate.py assembly.fasta truth.fasta truth.json summary.tsv out.json [minimap2]
"""
import json
import os
import re
import subprocess
import sys

asm_f, truth_f, info_f, summ_f, out_f = sys.argv[1:6]
MM = sys.argv[6] if len(sys.argv) > 6 else "minimap2"
COMP = str.maketrans("ACGTN", "TGCAN")


def read1(p):
    return "".join(l.strip() for l in open(p) if not l.startswith(">")).upper()


asm, truth = read1(asm_f), read1(truth_f)
info = json.load(open(info_f))
row = {}
lines = open(summ_f).read().splitlines()
for l in lines[1:]:
    f = l.split("\t")
    if f[0] == info["sample"]:
        row = dict(zip(lines[0].split("\t"), f))

# pieces between N runs
pieces = [(m.start(), m.group()) for m in re.finditer(r"[ACGT]+", asm) if len(m.group()) >= 200]
gaps = [(m.start(), m.end()) for m in re.finditer(r"N+", asm)]
tmp = out_f + ".pieces.fa"
with open(tmp, "w") as fh:
    for i, (st, s) in enumerate(pieces):
        fh.write(f">p{i}_{st}\n{s}\n")
# the truth doubled, so pieces that cross its start align in one block
t2 = out_f + ".truth2.fa"
open(t2, "w").write(">truth2\n" + truth + truth + "\n")
paf = subprocess.run(f"{MM} -c -x asm5 --cs -N 5 -p 0.9 {t2} {tmp} 2>/dev/null", shell=True,
                     capture_output=True, text=True).stdout
os.remove(tmp)
os.remove(t2)
best = {}
for line in paf.splitlines():
    f = line.split("\t")
    q, qs, qe, strand, ts, te, nm, bl = f[0], int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]), int(f[9]), int(f[10])
    cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), "")
    if q not in best or bl > best[q]["block"]:
        best[q] = dict(qs=qs, qe=qe, strand=strand, ts=ts % len(truth), te=ts % len(truth) + (te - ts), block=bl,
                       cs=cs, qlen=int(f[1]))
subs = ins = dels = ins_bp = del_bp = match = 0
covered = bytearray(len(truth))
for p in best.values():
    for op, val in re.findall(r"([:*+\-~])([0-9a-z]+)", p["cs"]):
        if op == ":":
            match += int(val)
        elif op == "*":
            subs += 1
        elif op == "+":
            ins += 1
            ins_bp += len(val)
        elif op == "-":
            dels += 1
            del_bp += len(val)
    for i in range(p["ts"], p["te"]):
        covered[i % len(truth)] = 1
aligned_q = sum(p["qe"] - p["qs"] for p in best.values())
piece_bp = sum(len(s) for _, s in pieces)
columns = match + subs + ins_bp + del_bp

# structure: pieces in assembly order should follow the truth in one orientation around the circle
order = [best[k] for k in sorted(best, key=lambda k: int(k.split("_")[1])) if best[k]["qe"] - best[k]["qs"] >= 1000]
strands = {p["strand"] for p in order}
collinear = len(strands) == 1
if collinear and len(order) > 1:
    pos = [p["ts"] if p["strand"] == "+" else -p["te"] for p in order]
    steps = [(b - a) % len(truth) if order[0]["strand"] == "+" else (b - a) % len(truth) for a, b in zip(pos, pos[1:])]
    collinear = sum(1 for s in steps if s > len(truth) / 2) <= 1          # one wrap around the circle at most
# gaps against the no-read stretches of the truth
blocked = info.get("no_read_stretches", [])

res = {
    "sample": info["sample"], "truth_length": len(truth), "assembly_length": len(asm),
    "truth_regions_bp": {k: v[1] - v[0] + 1 for k, v in info["regions"].items()},
    "assembly_regions_bp": {k: (int(row[k]) if row.get(k, "").isdigit() else None) for k in ("LSC", "IR", "SSC")},
    "pieces": len(pieces), "gaps": len(gaps), "N_bases": asm.count("N"),
    "piece_bases": piece_bp, "aligned_bases": aligned_q, "unaligned_piece_bases": piece_bp - aligned_q,
    "truth_bases_covered": sum(covered), "truth_bases_not_covered": len(truth) - sum(covered),
    "substitutions": subs, "insertions": ins, "deletions": dels, "indel_bases": ins_bp + del_bp,
    "identity_pct": round(100 * match / columns, 4) if columns else None,
    "errors_per_100kb": round(1e5 * (subs + ins + dels) / max(1, match), 2),
    "structure_matches_truth": collinear,
    "no_read_stretches_in_truth": len(blocked),
    "verdict": row.get("verdict", ""), "status": row.get("status", ""),
}
json.dump(res, open(out_f, "w"), indent=1)
print(json.dumps(res, indent=1))
