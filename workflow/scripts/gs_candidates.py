"""Collect candidate reference plastomes shared by all samples of a run.

Closed earlier plastomes of the run (no N, at least --min-length bp) are named prior|<sample>.
Extra references are files, or folders of files, in FASTA (.fa .fasta .fna .fas) or GenBank
(.gb .gbk .gbff .genbank) format, gzipped or not; a file may hold many records (an NCBI batch
download). Each record of at least --min-length bp becomes a candidate named by its organism, so
that it can be matched to tree tips: extra|<Genus_species>_<accession>. The organism comes from the
GenBank ORGANISM line, or from the FASTA header (NCBI style, '>NC_007898.3 Solanum lycopersicum
chloroplast, complete genome'), else the file name.
usage: gs_candidates.py --closed f1.fasta ... --extra path ... --out-fa c.fa --out-tsv c.tsv"""
import argparse
import glob
import gzip
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g

ap = argparse.ArgumentParser()
ap.add_argument("--closed", nargs="*", default=[])
ap.add_argument("--extra", nargs="*", default=[])
ap.add_argument("--min-length", type=int, default=100000)
ap.add_argument("--out-fa", required=True)
ap.add_argument("--out-tsv", required=True)
a = ap.parse_args()
FA = ("fa", "fasta", "fna", "fas")
GB = ("gb", "gbk", "gbff", "genbank")


def clean(s):
    return re.sub(r"_+", "_", re.sub(r"[^A-Za-z0-9.]+", "_", s)).strip("_")


def genbank_records(path):
    """(accession, organism, sequence) for every record of a GenBank file."""
    op = gzip.open if path.endswith(".gz") else open
    rec = None
    with op(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                f = line.split()
                rec = {"acc": f[1] if len(f) > 1 else "", "org": "", "seq": [], "inseq": False}
            elif rec is None:
                continue
            elif line.startswith("VERSION") and len(line.split()) > 1:
                rec["acc"] = line.split()[1]
            elif line.startswith("  ORGANISM"):
                rec["org"] = line[12:].strip()
            elif line.startswith("ORIGIN"):
                rec["inseq"] = True
            elif line.startswith("//"):
                yield rec["acc"], rec["org"], "".join(rec["seq"]).upper()
                rec = None
            elif rec["inseq"]:
                rec["seq"].append(re.sub(r"[^A-Za-z]", "", line))
    if rec and rec["seq"]:
        yield rec["acc"], rec["org"], "".join(rec["seq"]).upper()


def fasta_records(path):
    """(accession-like id, organism from the header if there is one, sequence)."""
    op = gzip.open if path.endswith(".gz") else open
    name, header, seq = None, "", []
    with op(path, "rt", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, header, "".join(seq).upper()
                f = line[1:].split(None, 1)
                name, header, seq = f[0], (f[1] if len(f) > 1 else ""), []
            elif line:
                seq.append(line)
    if name is not None:
        yield name, header, "".join(seq).upper()


def organism_from_header(header):
    """'Solanum lycopersicum chloroplast, complete genome' -> 'Solanum lycopersicum'."""
    h = re.split(r"\b(chloroplast|plastid|plastome|complete|partial|genome|voucher|isolate|strain)\b", header,
                 flags=re.I)[0]
    words = [w for w in re.split(r"[\s,;]+", h) if w]
    return " ".join(words[:3]) if words and words[0][:1].isupper() and words[0].isalpha() else ""


out, rows, seen = {}, [], set()
for f in a.closed:
    seqs = g.read_fasta(f)
    if not seqs:
        continue
    s = max(seqs.values(), key=len)
    name = os.path.basename(f).rsplit(".", 1)[0]
    if "N" in s or len(s) < a.min_length:
        rows.append((f"prior|{name}", "not used", len(s), s.count("N"), f))
        continue
    out[f"prior|{name}"] = s
    rows.append((f"prior|{name}", "closed plastome of this run", len(s), 0, f))

files = []
for p in a.extra:
    if os.path.isdir(p):
        for ext in FA + GB:
            files += sorted(glob.glob(os.path.join(p, f"*.{ext}")) + glob.glob(os.path.join(p, f"*.{ext}.gz")))
    elif os.path.exists(p):
        files.append(p)
    else:
        print(f"WARNING extra reference not found: {p}")
short = 0
for f in files:
    base = os.path.basename(f)[:-3] if f.endswith(".gz") else os.path.basename(f)
    ext = base.rsplit(".", 1)[-1].lower()
    stem = base.rsplit(".", 1)[0]
    if ext in GB:
        recs = ((acc, org, s) for acc, org, s in genbank_records(f))
    else:
        recs = ((acc, organism_from_header(h), s) for acc, h, s in fasta_records(f))
    for acc, org, s in recs:
        if len(s) < a.min_length:
            short += 1
            continue
        cid = "extra|" + clean(f"{org}_{acc}" if org else (stem if acc == stem else f"{stem}_{acc}"))
        if cid in seen:
            continue
        seen.add(cid)
        out[cid] = s
        rows.append((cid, "extra reference", len(s), s.count("N"), f"{f} ({acc}{'; ' + org if org else ''})"))
os.makedirs(os.path.dirname(os.path.abspath(a.out_fa)), exist_ok=True)
g.write_fasta(a.out_fa, out)
with open(a.out_tsv, "w") as o:
    o.write("candidate\tstatus\tlength\tN\tsource\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
print(f"{sum(1 for r in rows if r[1] == 'closed plastome of this run')} closed plastomes of this run, "
      f"{sum(1 for r in rows if r[1] == 'extra reference')} extra references "
      f"({len(files)} files; {short} records shorter than {a.min_length} bp skipped)")
