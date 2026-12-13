"""Collect the inputs of one sample: reference, seed contigs and recruitment bait.

With --ranked (the output of gs_choose_ref.py), the reference is the best-ranked candidate whose
inverted repeat can be found, and the next --ranked-extra candidates join the bait. Otherwise the
reference is the first file that exists among --reference (KASVIO's nearest.fasta, or the reference column of the sample sheet), else
--fallback-reference. It is standardised to LSC, IRb, SSC, IRa and also written without IRa (the
single-IR frame used for ordering contigs). Seeds are GetOrganelle contigs and HybPiper
supercontigs split at N runs.
"""
import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g

ap = argparse.ArgumentParser()
ap.add_argument("--sample", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--reference", nargs="*", default=[])
ap.add_argument("--fallback-reference", default="")
ap.add_argument("--getorganelle", nargs="*", default=[])
ap.add_argument("--hybpiper", nargs="*", default=[])
ap.add_argument("--extra-bait", nargs="*", default=[])
ap.add_argument("--min-seed", type=int, default=200)
ap.add_argument("--blastn", default="blastn")
ap.add_argument("--tblastn", default="tblastn")
ap.add_argument("--proteins", required=True)
ap.add_argument("--ranked", default="", help="ranked candidate references (FASTA, best first)")
ap.add_argument("--ranked-extra", type=int, default=0)
ap.add_argument("--choice", default="", help="reference_choice.json from gs_choose_ref.py")
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
info = {"sample": a.sample}

# reference
choice = json.load(open(a.choice)) if a.choice and os.path.exists(a.choice) else {}
ranked = list(g.read_fasta(a.ranked).items()) if a.ranked else []
if choice:
    info["reference_choice"] = choice.get("reason", "")
tree_extra = []
std = reg = None
ref_path = None
for k, (label, rseq) in enumerate(ranked[:3]):   # best-ranked candidate whose IR can be found
    s_, r_, n_ = g.standardise(rseq.replace("N", ""), os.path.join(a.outdir, "tmp"), a.blastn, a.tblastn, a.proteins)
    if r_:
        std, reg, note = s_, r_, n_
        ref_path, rname = a.ranked, label.split("__", 1)[-1].replace("__", "|")
        info["reference_source"] = choice.get("method", "ranked") + ("" if k == 0 else f" (rank {k + 1}; "
                                                                      "higher ranks had no detectable IR)")
        tree_extra = [sq for lb, sq in ranked if lb != label][:a.ranked_extra]
        break
    print(f"{label}: no inverted repeat found, trying the next candidate", file=sys.stderr)
if std is None:
    ref_path = next((p for p in a.reference if p and os.path.exists(p) and os.path.getsize(p) > 0), None)
    info["reference_source"] = "input_nearest" if ref_path else "fallback"
    if not ref_path:
        ref_path = a.fallback_reference
    if not ref_path or not os.path.exists(ref_path):
        sys.exit(f"{a.sample}: no reference found (looked for {a.reference} and {a.fallback_reference})")
    refs = g.read_fasta(ref_path)
    rname, rseq = max(refs.items(), key=lambda kv: len(kv[1]))
    rseq = rseq.replace("N", "")
    std, reg, note = g.standardise(rseq, os.path.join(a.outdir, "tmp"), a.blastn, a.tblastn, a.proteins)
info.update(reference_file=ref_path, reference_name=rname, reference_length=len(std),
            reference_regions=reg, reference_note=note)
g.write_fasta(os.path.join(a.outdir, "ref_std.fa"), {"ref": std})
single = std[:reg["IRa"][0] - 1] if reg else std
g.write_fasta(os.path.join(a.outdir, "ref_single.fa"), {"ref_single": single})

# seeds
seeds, counts = {}, {}
for kind, files in (("go", a.getorganelle), ("hyb", a.hybpiper)):
    n = 0
    for f in files:
        if not f or not os.path.exists(f):
            continue
        parent = os.path.basename(os.path.dirname(f))
        tag = os.path.basename(os.path.dirname(os.path.dirname(f))) if parent == a.sample else parent
        tag = tag if kind == "go" else "hyb"
        for name, s in g.read_fasta(f).items():
            for i, piece in enumerate(g.split_at_n(s, 10, a.min_seed)):
                n += 1
                seeds[f"{kind}_{tag}_{n}"] = piece
    counts[kind] = n
info["seed_counts"] = counts
info["seed_bp"] = sum(len(s) for s in seeds.values())
g.write_fasta(os.path.join(a.outdir, "seeds.fa"), seeds)

# bait: reference + extra bait + seeds
bait = {"ref": std}
for f in a.extra_bait:
    for name, s in g.read_fasta(f).items():
        bait[f"extra_{len(bait)}"] = s
for s in tree_extra:                               # next-ranked relatives join the bait
    bait[f"relative_{len(bait)}"] = s
bait.update(seeds)
g.write_fasta(os.path.join(a.outdir, "bait.fa"), bait)
json.dump(info, open(os.path.join(a.outdir, "prep.json"), "w"), indent=1)
print(json.dumps(info))
