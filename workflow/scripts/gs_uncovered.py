"""Print the contigs of a FASTA that a PAF alignment covers by less than a given fraction.
usage: gs_uncovered.py query.fa query_vs_target.paf max_fraction"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g

seqs = g.read_fasta(sys.argv[1])
cov = {n: [] for n in seqs}
for line in open(sys.argv[2]):
    f = line.split("\t")
    if len(f) > 10 and f[0] in cov:
        cov[f[0]].append((int(f[2]), int(f[3])))
mx = float(sys.argv[3])
for n, s in seqs.items():
    iv = sorted(cov[n])
    tot, cur = 0, None
    for a, b in iv:
        if cur and a <= cur[1]:
            cur[1] = max(cur[1], b)
        else:
            if cur:
                tot += cur[1] - cur[0]
            cur = [a, b]
    if cur:
        tot += cur[1] - cur[0]
    if tot / len(s) < mx:
        print(f">{n}\n{s}")
