#!/usr/bin/env python3
"""Compare a test evaluation (evaluate.py output) with the expected outcome. Exit 1 on any difference.
usage: check_expected.py eval.json expected.json summary.tsv"""
import json
import sys

ev, ex = json.load(open(sys.argv[1])), json.load(open(sys.argv[2]))
lines = open(sys.argv[3]).read().splitlines()
row = dict(zip(lines[0].split("\t"), lines[1].split("\t"))) if len(lines) > 1 else {}
checks = [
    ("QC verdict", ev["verdict"], ex["verdict"], ev["verdict"] == ex["verdict"]),
    ("structure matches the truth", ev["structure_matches_truth"], ex["structure_matches_truth"],
     ev["structure_matches_truth"] == ex["structure_matches_truth"]),
    ("gaps", ev["gaps"], ex["gaps"], ev["gaps"] == ex["gaps"]),
    ("identity to the truth (%)", ev["identity_pct"], f">= {ex['identity_pct_min']}",
     (ev["identity_pct"] or 0) >= ex["identity_pct_min"]),
    ("assembled bases not in the truth", ev["unaligned_piece_bases"], f"<= {ex['unaligned_piece_bases_max']}",
     ev["unaligned_piece_bases"] <= ex["unaligned_piece_bases_max"]),
    ("IR length (bp)", ev["assembly_regions_bp"]["IR"], ex["IR_exact"], ev["assembly_regions_bp"]["IR"] == ex["IR_exact"]),
    ("recommended plastome", row.get("use"), ex["use"], row.get("use") == ex["use"]),
]
ok = True
for name, got, want, good in checks:
    print(f"  {'ok  ' if good else 'FAIL'}  {name:34s} {str(got):>10s}   expected {want}")
    ok &= good
sys.exit(0 if ok else 1)
