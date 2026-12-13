"""Keep SPAdes segments (names ending _dp<depth>) whose depth is at least a fraction of the
length-weighted median depth of segments of 1 kb or more. FASTA to stdout, decisions to stderr.
usage: gs_depthfilter.py segments.fa fraction"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g

seqs = g.read_fasta(sys.argv[1])
frac = float(sys.argv[2])
dp = {n: float(m.group(1)) for n in seqs for m in [re.search(r"_dp([0-9.]+)$", n)] if m}
big = sorted((dp[n], len(s)) for n, s in seqs.items() if n in dp and len(s) >= 1000)
if not big:
    sys.stderr.write("no segment of 1 kb or more; nothing filtered\n")
    for n, s in seqs.items():
        print(f">{n}\n{s}")
    sys.exit(0)
half, acc, med = sum(l for _, l in big) / 2, 0, big[-1][0]
for d, l in big:
    acc += l
    if acc >= half:
        med = d
        break
cut = frac * med
sys.stderr.write(f"median segment depth {med:.1f}, cut-off {cut:.1f}\n")
for n, s in seqs.items():
    if n in dp and dp[n] < cut:
        sys.stderr.write(f"dropped {n} ({len(s)} bp)\n")
    else:
        print(f">{n}\n{s}")
