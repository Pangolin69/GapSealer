"""Shared helpers for GapSealer scripts (standard library only)."""
import gzip
import os
import re
import subprocess
import sys

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(_COMP)[::-1]


def read_fasta(path):
    """Return an ordered dict name -> upper-case sequence. Missing or empty file gives {}."""
    seqs, name = {}, None
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return seqs
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                base, k = name, 1
                while name in seqs:          # keep duplicate headers apart
                    k += 1
                    name = f"{base}_{k}"
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


def write_fasta(path, seqs, width=70):
    with open(path, "w") as o:
        for n, s in seqs.items():
            o.write(f">{n}\n")
            for i in range(0, len(s), width):
                o.write(s[i:i + width] + "\n")


def run(cmd, check=True, capture=True):
    """Run a shell command (bash), return stdout."""
    r = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=capture, text=True)
    if check and r.returncode != 0:
        sys.stderr.write(f"command failed ({r.returncode}): {cmd}\n{r.stderr if capture else ''}\n")
        raise SystemExit(r.returncode)
    return r.stdout if capture else ""


def split_at_n(seq, min_n=10, min_len=200):
    """Split a sequence at runs of >= min_n N; keep pieces >= min_len."""
    parts = re.split(f"N{{{min_n},}}", seq)
    return [p.strip("N") for p in parts if len(p.strip("N")) >= min_len]


def find_ir(fasta, blastn="blastn", min_len=5000, max_step=400):
    """Largest inverted repeat pair from a BLASTN self-alignment of a single sequence.
    Collinear inverted blocks separated by short breaks (an N gap inside the IR) are merged.
    Returns (irb_start, irb_end, ira_start, ira_end), 1-based inclusive, with irb before ira, or None."""
    out = run(f"{blastn} -query {fasta} -subject {fasta} -outfmt '6 pident length qstart qend sstart send' "
              f"-evalue 1e-50 -dust no", check=False)
    hits = []
    for line in out.splitlines():
        f = line.split()
        if len(f) < 6:
            continue
        ln, qs, qe, ss, se = int(f[1]), int(f[2]), int(f[3]), int(f[4]), int(f[5])
        if ln < 500 or ss < se or not qe < se:      # inverted only, query block before subject block
            continue
        hits.append([qs, qe, se, ss])                # subject runs downwards: ss > se
    hits.sort()
    merged = []
    for h in hits:
        for m in merged:
            # h continues m: query moves on, subject moves down, both within max_step
            # small overlaps are allowed too: an indel between the IR copies shifts one side only
            if h[1] > m[1] and -max_step <= h[0] - m[1] <= max_step and -max_step <= m[2] - h[3] <= max_step:
                m[1], m[2] = h[1], h[2]
                break
        else:
            merged.append(list(h))
    merged = [m for m in merged if m[1] - m[0] + 1 >= min_len and m[1] < m[2]]
    if not merged:
        return None
    qs, qe, s_lo, s_hi = max(merged, key=lambda m: m[1] - m[0])
    return qs, qe, s_lo, s_hi


def median(v):
    v = sorted(v)
    if not v:
        return 0
    m = len(v) // 2
    return v[m] if len(v) % 2 else (v[m - 1] + v[m]) / 2


def fmt_len(n):
    return f"{n:,} bp" if n < 1000 else f"{n / 1000:.1f} kb"


def gene_hit(seq, gene, tmpdir, tblastn, prot_fa):
    """(midpoint 0-based, strand) of the best tblastn hit of a reference protein, or None."""
    q = os.path.join(tmpdir, f"_{gene}.faa")
    prots = read_fasta(prot_fa)
    nd = {k: v for k, v in prots.items() if k.split("_")[0].lower() == gene.lower()}
    if not nd:
        return None
    write_fasta(q, dict(list(nd.items())[:1]))
    s = os.path.join(tmpdir, "_subj.fa")
    write_fasta(s, {"s": seq})
    out = run(f"{tblastn} -query {q} -subject {s} -outfmt '6 sstart send bitscore' -evalue 1e-10 -seg no", check=False)
    hits = sorted((float(l.split()[2]), int(l.split()[0]), int(l.split()[1])) for l in out.splitlines() if l.strip())
    if not hits:
        return None
    _, a, b = hits[-1]
    return (a + b) // 2, "+" if b > a else "-"


def ndhf_position(seq, tmpdir, tblastn, prot_fa):
    h = gene_hit(seq, "ndhF", tmpdir, tblastn, prot_fa)
    return h[0] if h else None


def standardise(seq, tmpdir, blastn="blastn", tblastn="tblastn", prot_fa=None, min_ir=5000):
    """As _standardise, and also reverse the whole circle if rbcL (in the LSC) is on the minus strand,
    the orientation of the published Solanaceae plastomes."""
    s, reg, note = _standardise(seq, tmpdir, blastn, tblastn, prot_fa, min_ir)
    if reg and prot_fa:
        h = gene_hit(s, "rbcL", tmpdir, tblastn, prot_fa)
        if h and h[1] == "-" and reg["LSC"][0] - 1 <= h[0] < reg["LSC"][1]:
            s2, reg2, note2 = _standardise(rc(s), tmpdir, blastn, tblastn, prot_fa, min_ir)
            if reg2:
                return s2, reg2, note2 + "; circle reversed (rbcL on plus strand)"
    return s, reg, note


def _standardise(seq, tmpdir, blastn="blastn", tblastn="tblastn", prot_fa=None, min_ir=5000):
    """Rotate a circular plastome to LSC, IRb, SSC, IRa and put ndhF at the IRb end of the SSC.
    Returns (seq, regions dict name -> (start, end) 1-based inclusive, note). Without an IR the
    sequence is returned unchanged with regions None."""
    os.makedirs(tmpdir, exist_ok=True)
    L = len(seq)
    tried = []
    for shift in (0, L // 2, L // 3):
        s = seq[shift:] + seq[:shift]
        p = os.path.join(tmpdir, "_ir.fa")
        write_fasta(p, {"s": s})
        ir = find_ir(p, blastn, min_ir)
        tried.append(ir)
        if ir and ir[0] > 20 and ir[3] < L - 20:
            seq = s
            break
    else:
        return seq, None, "no inverted repeat found"
    b1, b2, a1, a2 = ir
    between = a1 - b2 - 1
    other = L - a2 + b1 - 1
    if between <= other:                       # b2..a1 is the SSC
        start = a2
    else:                                      # b2..a1 is the LSC
        start = b2
    s = seq[start:] + seq[:start]
    p = os.path.join(tmpdir, "_ir.fa")
    write_fasta(p, {"s": s})
    ir = find_ir(p, blastn, min_ir)
    if not ir:
        return seq, None, "inverted repeat lost after rotation"
    b1, b2, a1, a2 = ir
    note = "rotated"
    if prot_fa:
        mid = ndhf_position(s, tmpdir, tblastn, prot_fa)
        if mid is not None and b2 < mid < a1 and mid - b2 > a1 - mid:
            s = s[:b2] + rc(s[b2:a1 - 1]) + s[a1 - 1:]
            note += "; SSC reversed (ndhF next to IRb)"
    regions = {"LSC": (1, b1 - 1), "IRb": (b1, b2), "SSC": (b2 + 1, a1 - 1), "IRa": (a1, a2)}
    if a2 < L:                                 # IRa should end the sequence; trailing bases join the LSC
        s = s[a2:] + s[:a2]
        sh = L - a2
        regions = {k: (a + sh, b + sh) for k, (a, b) in regions.items()}
        regions["LSC"] = (1, regions["IRb"][0] - 1)
    return s, regions, note
