"""Strict polishing from near-perfect reads only.
A read counts if it aligns over >= 50 bp with NM <= max_nm and <= max_clip soft-clipped bases.
A base is changed when >= min_depth such reads cover it and >= min_frac agree on another base.
Evidence from IRb and IRa is pooled (reverse-complemented), so both copies stay identical.
usage: gs_polish.py ref.fa out.fa regions.json bam [bam ...]   (regions.json may hold null)
Options through the environment: MAX_NM (2), MAX_CLIP (20), MIN_DEPTH (3), MIN_FRAC (0.667)."""
import collections
import json
import os
import sys

import pysam

ref_name, ref = next((r.name, r.sequence.upper()) for r in pysam.FastxFile(sys.argv[1]))
out, regf, bams = sys.argv[2], sys.argv[3], sys.argv[4:]
reg = json.load(open(regf)) if os.path.exists(regf) else None
MAX_NM = int(os.environ.get("MAX_NM", 2))
MAX_CLIP = int(os.environ.get("MAX_CLIP", 20))
MIN_D = int(os.environ.get("MIN_DEPTH", 3))
MIN_F = float(os.environ.get("MIN_FRAC", 0.667))
L = len(ref)
cnt = [collections.Counter() for _ in range(L)]
for bf in bams:
    for r in pysam.AlignmentFile(bf).fetch(until_eof=True):
        if r.is_unmapped or r.is_secondary or r.is_supplementary or r.query_alignment_length < 50:
            continue
        if r.get_tag("NM") > MAX_NM or sum(n for op, n in r.cigartuples if op == 4) > MAX_CLIP:
            continue
        q, rp, qp = r.query_sequence, r.reference_start, 0
        for op, n in r.cigartuples:
            if op in (0, 7, 8):
                for i in range(n):
                    cnt[rp + i][q[qp + i]] += 1
                rp += n
                qp += n
            elif op in (1, 4):
                qp += n
            elif op == 2:
                rp += n
comp = str.maketrans("ACGT", "TGCA")
mate = None
if reg and reg.get("IRb") and reg.get("IRa"):
    b1, b2 = reg["IRb"]
    a1, a2 = reg["IRa"]
    if b2 - b1 == a2 - a1:
        mate = lambda i: (a2 - 1) - (i - (b1 - 1))
new, changes, done = list(ref), [], set()
for i in range(L):
    if ref[i] == "N" or i in done:
        continue
    c = collections.Counter(cnt[i])
    j = None
    if mate and b1 - 1 <= i <= b2 - 1:
        j = mate(i)
        done.add(j)
        for k, v in cnt[j].items():
            c[k.translate(comp)] += v
    d = sum(c.values())
    if d < MIN_D:
        continue
    b, n = c.most_common(1)[0]
    if b != ref[i] and n / d >= MIN_F:
        new[i] = b
        changes.append((i + 1, ref[i], b, dict(c)))
        if j is not None:
            new[j] = b.translate(comp)
with open(out, "w") as o:
    o.write(f">{ref_name}\n" + "".join(new) + "\n")
for ch in changes:
    print("CHANGE", *ch)
print("changes", len(changes))
