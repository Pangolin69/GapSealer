#!/usr/bin/env python3
"""Simulate a GapSealer test sample from the Nicotiana tabacum plastome (GenBank Z00044).

Two cases are defined, each reproducible from a fixed random seed.

case1  degraded herbarium specimen, shallow genome skim
       A plastome 2% divergent from tobacco, sequenced at about 15x plastid depth from short
       fragments (log-normal, median 65 bp) with post-mortem deamination at fragment ends, 25% PCR
       duplicates, 0.1% sequencing error and adapter read-through. Three stretches of the single-copy
       regions yield no fragments at all, as where degraded DNA is lost. Reads from a nuclear genome
       (2x, carrying an 8% divergent 5 kb plastid insertion) and a mitochondrial genome (3x, carrying a
       5% divergent 2 kb plastid insertion) are mixed in. An earlier, reference-filled draft with Ns
       is supplied as the prior plastome for comparison.

case2  rearranged plastome, moderate-depth genome skim
       A plastome 4.5% divergent from tobacco, with a 22 kb inversion in the LSC and an inverted
       repeat expanded by 2.5 kb into the SSC, sequenced at about 40x from 280 bp fragments. Tobacco,
       which has neither rearrangement, is given as the reference.

usage: simulate_case.py case1|case2 OUTDIR
Writes OUTDIR/reads/<sample>_R1.fq.gz, _R2.fq.gz, OUTDIR/truth/<sample>_truth.fasta and
truth.json (region coordinates and features), OUTDIR/refs/, OUTDIR/samples.tsv.
Standard library only.
"""
import gzip
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOBACCO = os.path.join(HERE, "..", "..", "workflow", "resources", "Nicotiana_tabacum_Z00044.fasta")
# Z00044 as standardised by GapSealer: LSC 1-86686, IRb 86687-112029, SSC 112030-130600, IRa 130601-155943
LSC_END, IRB_END, SSC_END = 86686, 112029, 130600
AD1 = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACGTAGCTATCTCGTATGCCGTCTTCTGCTTG"
AD2 = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAAA"
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta(p):
    return "".join(l.strip() for l in open(p) if not l.startswith(">")).upper()


def write_fasta(p, name, s):
    with open(p, "w") as fh:
        fh.write(f">{name}\n")
        for i in range(0, len(s), 70):
            fh.write(s[i:i + 70] + "\n")


def mutate(s, div, rng, indel_share=0.08):
    """Substitutions at rate div; short indels (1 to 6 bp) at indel_share of that rate."""
    out, i = [], 0
    while i < len(s):
        r = rng.random()
        if r < div * (1 - indel_share):
            out.append(rng.choice([b for b in "ACGT" if b != s[i]]))
            i += 1
        elif r < div:
            n = rng.randint(1, 6)
            if rng.random() < 0.5:
                i += n                                     # deletion
            else:
                out.append(s[i] + "".join(rng.choice("AT" * 3 + "GC") for _ in range(n)))
                i += 1
        else:
            out.append(s[i])
            i += 1
    return "".join(out)


def random_genome(n, gc, rng):
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choices("ACGT", weights=w, k=n))


def fragments(genome, depth, mean_len, sd_log, min_len, rng, circular, blocked=()):
    """Fragments (start, length, strand) giving about the requested depth before duplication."""
    L = len(genome)
    mu = math.log(mean_len)
    total, frags = 0, []
    while total < depth * L:
        fl = max(min_len, int(rng.lognormvariate(mu, sd_log)))
        if fl >= L:
            continue
        st = rng.randrange(L if circular else L - fl)
        if any(st < e and st + fl > s for s, e in blocked):
            continue
        frags.append((st, fl, rng.random() < 0.5))
        total += fl
    return frags


def damage(seq, rng, p5, p3):
    """Deamination of a double-stranded library: C->T near the 5' end, G->A near the 3' end."""
    s = list(seq)
    for i in range(min(10, len(s))):
        if s[i] == "C" and rng.random() < p5 * math.exp(-i / 2.5):
            s[i] = "T"
        j = len(s) - 1 - i
        if s[j] == "G" and rng.random() < p3 * math.exp(-i / 2.5):
            s[j] = "A"
    return "".join(s)


def errors(seq, rate, rng):
    return "".join(rng.choice([b for b in "ACGT" if b != c]) if rng.random() < rate else c for c in seq)


def make_reads(sources, readlen, rng, dup_rate, err, p5, p3):
    """sources: list of (genome, fragment list, circular, tag). Returns read pairs."""
    pairs = []
    for genome, frags, circular, tag in sources:
        L = len(genome)
        for k, (st, fl, minus) in enumerate(frags):
            ins = (genome + genome[:fl])[st:st + fl] if circular else genome[st:st + fl]
            if minus:
                ins = rc(ins)
            ins = damage(ins, rng, p5, p3)
            copies = 1 + (1 if rng.random() < dup_rate else 0) + (1 if rng.random() < dup_rate / 4 else 0)
            for c in range(copies):
                r1 = (ins + AD1 + "G" * readlen)[:readlen]
                r2 = (rc(ins) + AD2 + "G" * readlen)[:readlen]
                pairs.append((f"{tag}_{k}_{c}", errors(r1, err, rng), errors(r2, err, rng)))
    rng.shuffle(pairs)
    return pairs


def write_reads(pairs, p1, p2):
    q = "F" * 300
    with gzip.open(p1, "wt", compresslevel=6) as f1, gzip.open(p2, "wt", compresslevel=6) as f2:
        for i, (n, r1, r2) in enumerate(pairs):
            f1.write(f"@sim{i}:{n}/1\n{r1}\n+\n{q[:len(r1)]}\n")
            f2.write(f"@sim{i}:{n}/2\n{r2}\n+\n{q[:len(r2)]}\n")


def main():
    case, out = sys.argv[1], sys.argv[2]
    for d in ("reads", "truth", "refs"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    tob = read_fasta(TOBACCO)
    lsc, ir, ssc = tob[:LSC_END], tob[LSC_END:IRB_END], tob[IRB_END:SSC_END]

    if case == "case1":
        rng = random.Random(20261213)
        sample = "Herbarium_skim"
        lsc_m, ir_m, ssc_m = mutate(lsc, 0.02, rng), mutate(ir, 0.004, rng), mutate(ssc, 0.02, rng)
        truth = lsc_m + ir_m + ssc_m + rc(ir_m)
        L = len(truth)
        a, b = len(lsc_m), len(lsc_m) + len(ir_m)
        # stretches of the single-copy regions where no fragment survived (two in the LSC, one in the SSC)
        blocked = [(21000, 21350), (61000, 61300), (b + 9000, b + 9400)]
        pt = fragments(truth, 15, 65, 0.38, 30, rng, True, blocked)
        nuc = random_genome(1_000_000, 0.36, rng)
        nupt = mutate(truth[40000:45000], 0.08, rng)
        nuc = nuc[:500000] + nupt + nuc[500000:]
        mt = random_genome(150_000, 0.44, rng)
        mtpt = mutate(truth[100000:102000], 0.05, rng)
        mt = mt[:70000] + mtpt + mt[70000:]
        src = [(truth, pt, True, "pt"),
               (nuc, fragments(nuc, 2, 65, 0.38, 30, rng, False), False, "nuc"),
               (mt, fragments(mt, 3, 65, 0.38, 30, rng, True), True, "mt")]
        pairs = make_reads(src, 150, rng, 0.25, 0.001, 0.06, 0.06)
        # the prior: a reference-filled draft, as a reference-guided consensus would leave it. Where no
        # read survived it holds tobacco sequence, and 3 kb of uncertain sequence is written as N.
        prior = list(truth)
        for s, e in blocked:
            prior[s:e] = list(tob[s:e])
        for s in (30000, 75000, b + 5000):
            prior[s:s + 1000] = ["N"] * 1000
        prior = "".join(prior)
        write_fasta(os.path.join(out, "refs", f"{sample}_prior.fasta"), f"{sample}_prior", prior)
        ref_note = "Nicotiana tabacum Z00044 (2% divergent, same structure)"
        feats = {"no_read_stretches": [[s + 1, e] for s, e in blocked], "nuclear_insertion_divergence": 0.08,
                 "mitochondrial_insertion_divergence": 0.05, "fragment_median_bp": 65, "plastid_depth": 15,
                 "duplicate_rate": 0.25}
        sheet_extra = (f"refs/Nicotiana_tabacum_Z00044.fasta", f"refs/{sample}_prior.fasta")
    elif case == "case2":
        rng = random.Random(20261214)
        sample = "Rearranged_skim"
        inv_s, inv_e = 30000, 52000
        exp = 2500
        lsc_r = lsc[:inv_s] + rc(lsc[inv_s:inv_e]) + lsc[inv_e:]
        ir_r = ir + ssc[:exp]
        ssc_r = ssc[exp:]
        lsc_m, ir_m, ssc_m = mutate(lsc_r, 0.045, rng), mutate(ir_r, 0.01, rng), mutate(ssc_r, 0.045, rng)
        truth = lsc_m + ir_m + ssc_m + rc(ir_m)
        L = len(truth)
        a, b = len(lsc_m), len(lsc_m) + len(ir_m)
        pt = fragments(truth, 40, 280, 0.25, 100, rng, True)
        nuc = random_genome(1_000_000, 0.36, rng)
        src = [(truth, pt, True, "pt"), (nuc, fragments(nuc, 1.5, 280, 0.25, 100, rng, False), False, "nuc")]
        pairs = make_reads(src, 150, rng, 0.08, 0.001, 0.0, 0.0)
        ref_note = "Nicotiana tabacum Z00044 (4.5% divergent, no inversion, IR 2.5 kb shorter)"
        feats = {"lsc_inversion_in_tobacco_coordinates": [inv_s + 1, inv_e], "ir_expansion_into_ssc_bp": exp,
                 "fragment_median_bp": 280, "plastid_depth": 40, "duplicate_rate": 0.08}
        sheet_extra = (f"refs/Nicotiana_tabacum_Z00044.fasta", "")
    else:
        sys.exit("case must be case1 or case2")

    write_fasta(os.path.join(out, "truth", f"{sample}_truth.fasta"), f"{sample}_truth", truth)
    write_fasta(os.path.join(out, "refs", "Nicotiana_tabacum_Z00044.fasta"), "Nicotiana_tabacum_Z00044", tob)
    write_reads(pairs, os.path.join(out, "reads", f"{sample}_R1.fq.gz"), os.path.join(out, "reads", f"{sample}_R2.fq.gz"))
    regions = {"LSC": [1, a], "IRb": [a + 1, b], "SSC": [b + 1, L - (b - a)], "IRa": [L - (b - a) + 1, L]}
    info = {"case": case, "sample": sample, "length": L, "regions": regions, "IR_length": b - a,
            "reference": ref_note, "read_pairs": len(pairs),
            "read_pairs_by_source": {t: sum(1 for p in pairs if p[0].startswith(t + "_")) for t in ("pt", "nuc", "mt")},
            **feats}
    json.dump(info, open(os.path.join(out, "truth", "truth.json"), "w"), indent=1)
    with open(os.path.join(out, "samples.tsv"), "w") as fh:
        fh.write("sample\tr1\tr2\tse\tseeds\treference\tprior\n")
        fh.write(f"{sample}\treads/{sample}_R1.fq.gz\treads/{sample}_R2.fq.gz\t\t\t{sheet_extra[0]}\t{sheet_extra[1]}\n")
    print(json.dumps(info))


if __name__ == "__main__":
    main()
