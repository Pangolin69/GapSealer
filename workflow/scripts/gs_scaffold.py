"""Build a circular plastome from extended contigs, joining only where reads support it.

1. Contigs below --min-len, and contigs contained in a longer one, are dropped.
2. Links between contig ends: exact end overlaps, and k-mer read walks out of each
   unlinked end that reach another contig. A link is (trimL, bridge, trimR):
   joined = left[:-trimL] + bridge + right[trimR:].
3. Ends with exactly one reciprocal partner are chained, independent of any reference.
4. Chains are oriented and ordered along the reference in the single-IR frame
   (LSC, IRb, SSC). Neighbours are joined by an overlap or walk if one exists, else by N.
5. The collapsed IR is located by alignment to the reference IRb and refined at the
   step to double depth. Its reverse complement is appended as IRa, and the two IRa
   junctions are tested like any other.
Every junction is written to joins.tsv with its evidence.
"""
import argparse
import json
import os
import subprocess
import sys
import multiprocessing as _mp
Pool = _mp.get_context("fork").Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g

ap = argparse.ArgumentParser()
ap.add_argument("--sample", required=True)
ap.add_argument("--contigs", required=True)
ap.add_argument("--prep", required=True, help="prep.json")
ap.add_argument("--ref-single", required=True)
ap.add_argument("--reads", nargs="+", required=True)
ap.add_argument("--outdir", required=True)
ap.add_argument("--threads", type=int, default=2)
ap.add_argument("--min-len", type=int, default=500)
ap.add_argument("--min-overlap", type=int, default=20)
ap.add_argument("--walk-max", type=int, default=1500)
ap.add_argument("--walk-k", type=int, default=31)
ap.add_argument("--walk-min-reads", type=int, default=2)
ap.add_argument("--gap-n", type=int, default=100)
ap.add_argument("--ir-window", type=int, default=3000)
ap.add_argument("--refs", nargs="*", default=None,
                help="reference plastomes for the plastid test (default: --ref-single)")
ap.add_argument("--foreign-depth", type=float, default=0.4,
                help="unaligned stretches below this fraction of the plastid depth are foreign")
ap.add_argument("--repeat-depth", type=float, default=1.5,
                help="unaligned contigs above this multiple of the plastid depth are kept (tandem repeats)")
ap.add_argument("--close-identity", type=float, default=0.97,
                help="reference identity from which the reference decides order and orientation")
ap.add_argument("--minimap2", default="minimap2")
ap.add_argument("--samtools", default="samtools")
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
OUT = lambda f: os.path.join(a.outdir, f)
LOG = open(OUT("scaffold.log"), "w")


def log(*x):
    msg = " ".join(str(i) for i in x)
    print(msg, flush=True)
    LOG.write(msg + "\n")
    LOG.flush()


K = a.walk_k
SEED = 150
prep = json.load(open(a.prep))
REG = prep.get("reference_regions")

# ------------------------------------------------------------------ reads as plain text for walks
READS = OUT("reads.txt")
g.run("(" + "; ".join(f"[ -s {r} ] && gzip -cd {r} | awk 'NR%4==2' || true" for r in a.reads) + f") > {READS}")
log("reads for walks:", sum(1 for _ in open(READS)))


def walk(seed, maxlen=a.walk_max, mind=a.walk_min_reads):
    """Extend seed to the right with reads holding its terminal k-mer. Returns (sequence, stop reason)."""
    s = seed
    while len(s) - len(seed) < maxlen:
        k = s[-K:]
        if "N" in k:
            return s, "N_in_seed"
        out = subprocess.run(["grep", "-F", "-e", k, "-e", g.rc(k), READS], capture_output=True, text=True,
                             env={**os.environ, "LC_ALL": "C"}).stdout.split()
        tails = []
        for r in out:
            if k not in r:
                r = g.rc(r)
            i = r.find(k)
            up = r[:i + K]
            n = min(len(up), len(s))
            mm = sum(1 for x, y in zip(up[-n:], s[-n:]) if x != y)
            if mm > max(2, 0.03 * n):
                continue
            t = r[i + K:]
            if len(t) >= 5:
                tails.append(t)
        if len(tails) < mind:
            return s, "no_reads"
        ext = []
        for j in range(max(map(len, tails))):
            col = [t[j] for t in tails if len(t) > j]
            if len(col) < mind:
                break
            c = {}
            for b in col:
                c[b] = c.get(b, 0) + 1
            b, n = max(c.items(), key=lambda kv: kv[1])
            if len(col) >= 2 and n / len(col) < 0.8:
                if ext:
                    s += "".join(ext)
                return s, "conflict"
            ext.append(b)
        if not ext:
            return s, "no_extension"
        s += "".join(ext)
    return s, "max_length"


# ------------------------------------------------------------------ contigs
raw = {n: s for n, s in g.read_fasta(a.contigs).items() if len(s.replace("N", "")) >= a.min_len}
log("contigs >= min length:", len(raw))
if not raw:
    json.dump({"status": "no_contigs"}, open(OUT("scaffold.json"), "w"))
    g.write_fasta(OUT("scaffold.fasta"), {})
    open(OUT("joins.tsv"), "w").write("junction\tleft\tright\ttype\tdetail\tposition\n")
    sys.exit(0)
g.write_fasta(OUT("contigs_in.fa"), raw)


CLIPS, TAILS = {}, {}


def depth_of(seqs, tag, clips=False):
    """Read depth at every base of seqs (primary alignments of all reads). With clips, also count
    reads soft-clipped by 20 bp or more at each position into CLIPS[name] = (starts, ends)."""
    fa = OUT(f"{tag}.fa")
    g.write_fasta(fa, seqs)
    rd = [r for r in a.reads if os.path.exists(r) and os.path.getsize(r) > 0]
    parts = []
    for k_, grp in enumerate([rd[:2]] + [[r] for r in rd[2:]]):
        bam = OUT(f"{tag}_{k_}.bam")
        g.run(f"{a.minimap2} -t {a.threads} -ax sr {fa} {' '.join(grp)} 2>/dev/null"
              f" | {a.samtools} view -b -F 0x904 -o {bam} -")
        parts.append(bam)
    g.run(f"{a.samtools} cat {' '.join(parts)} | {a.samtools} sort -o {OUT(tag + '.bam')} - 2>/dev/null")
    dep = {n: [0] * len(s) for n, s in seqs.items()}
    for line in g.run(f"{a.samtools} depth -a {OUT(tag + '.bam')}").splitlines():
        c_, p_, v_ = line.split()
        dep[c_][int(p_) - 1] = int(v_)
    if clips:
        import re as _rc
        for n_ in seqs:
            CLIPS[n_] = ({}, {})
            TAILS[n_] = ({}, {})
        sam = subprocess.Popen([a.samtools, "view", OUT(tag + ".bam")], stdout=subprocess.PIPE, text=True)
        for line in sam.stdout:
            f = line.split("\t", 10)
            cig = _rc.findall(r"(\d+)([MIDNSHP=X])", f[5])
            if not cig:
                continue
            st_, en_ = CLIPS[f[2]]
            ts_, te_ = TAILS[f[2]]
            p0 = int(f[3]) - 1
            if cig[0][1] == "S" and int(cig[0][0]) >= 20:
                st_[p0] = st_.get(p0, 0) + 1
                if len(ts_.setdefault(p0, [])) < 30:
                    ts_[p0].append(f[9][:int(cig[0][0])])
            if cig[-1][1] == "S" and int(cig[-1][0]) >= 20:
                e_ = p0 + sum(int(n) for n, op in cig if op in "MDN=X")
                en_[e_] = en_.get(e_, 0) + 1
                if len(te_.setdefault(e_, [])) < 30:
                    te_[e_].append(f[9][-int(cig[-1][0]):])
        sam.wait()
    for f_ in parts + [OUT(tag + ".bam"), fa]:
        if os.path.exists(f_):
            os.remove(f_)
    return dep


def ref_cover(seqs, tag):
    """1 at every base of seqs that aligns (150 bp or more, asm20) to any reference plastome."""
    fa = OUT(f"{tag}.fa")
    g.write_fasta(fa, seqs)
    cov = {n: bytearray(len(s)) for n, s in seqs.items()}
    for ref in REFS:
        for line in g.run(f"{a.minimap2} -x asm20 -t {a.threads} {ref} {fa} 2>/dev/null", check=False).splitlines():
            f = line.split("\t")
            if int(f[10]) >= 150:
                qs, qe = int(f[2]), int(f[3])
                cov[f[0]][qs:qe] = b"\x01" * (qe - qs)
    os.remove(fa)
    return cov


def mean(v):
    return sum(v) / len(v) if len(v) else 0


REFS = [r for r in (a.refs or [a.ref_single]) if os.path.exists(r) and os.path.getsize(r) > 0]

# ------------------------------------------------------------------ plastid test
# A contig is plastid when it aligns to a reference plastome, or when its depth is well above the
# plastid median (a tandem repeat such as the Goetzeoideae accD domain, which aligns to nothing).
# Stretches of 800 bp or more that align to no reference AND sit below 0.4 of the plastid depth are
# foreign sequence that SPAdes joined to a plastid contig (nuclear rDNA, mitochondrial DNA, often
# through a short plastid-like insert); they are cut out. Contigs that are mostly unaligned and not
# deep are kept only if reads link them to plastid contigs at both ends (checked below).
DEP = depth_of(raw, "plastid_test")
COV = ref_cover(raw, "plastid_test_ref")
pos = [DEP[n][i] for n, s in raw.items() if len(s) >= 2000 for i in range(len(s)) if COV[n][i]]
PMED = g.median(pos) or g.median([v for n in raw for v in DEP[n]]) or 1
log(f"plastid median depth {PMED} (reference-aligned bases of contigs of 2 kb or more)")
foreign, doubtful, pieces = {}, set(), {}
import re as _re0
for n, s in raw.items():
    d, c, L = DEP[n], COV[n], len(s)
    cuts, i = [], 0
    while i < L:
        if not c[i]:
            j = i
            while j < L and not c[j]:
                j += 1
            if j - i >= 800 and mean(d[i:j]) < a.foreign_depth * PMED:
                cuts.append((i, j))
            i = j
        else:
            i += 1
    if not cuts:
        pieces[n] = s
    else:
        m_ = _re0.match(r"^(.*?)(_dp[0-9.]+)?$", n)
        base, dps = m_.group(1), m_.group(2) or ""
        bounds = [0] + [x for cc in cuts for x in cc] + [L]
        for k_, (x, y) in enumerate(zip(bounds[::2], bounds[1::2])):
            if y - x < a.min_len or (y - x < 2000 and mean(d[x:y]) < a.foreign_depth * PMED):
                if y > x:
                    foreign[f"{base}_rest{k_ + 1}{dps}"] = s[x:y]
                continue
            nm = f"{base}p{k_ + 1}{dps}"
            pieces[nm] = s[x:y]
            DEP[nm], COV[nm] = d[x:y], c[x:y]
        for x, y in cuts:
            foreign[f"{base}_{x + 1}_{y}{dps}"] = s[x:y]
        log(f"{n}: cut out {', '.join(f'{x + 1}-{y}' for x, y in cuts)} (aligns to no plastome, depth "
            f"{', '.join(f'{mean(d[x:y]) / PMED:.2f}' for x, y in cuts)} of the plastid median)")
# SPAdes k-mer depth (the _dp suffix) comes from the plastid-recruited reads only, the read depth above
# from all reads. A plastid tandem repeat is deep in both; a nuclear repeat is deep only in the second.
def kdp(n):
    m_ = _re0.search(r"_dp([0-9.]+)$", n)
    return float(m_.group(1)) if m_ else None


_kw = sorted((kdp(n), len(s)) for n, s in pieces.items() if kdp(n) is not None and len(s) >= 2000
             and mean(COV[n]) >= 0.5)
KMED, _acc = (_kw[-1][0] if _kw else 0), 0
for d_, l_ in _kw:
    _acc += l_
    if _acc >= sum(l for _, l in _kw) / 2:
        KMED = d_
        break
for n, s in pieces.items():
    fr, md = mean(COV[n]), mean(DEP[n])
    deep = md >= a.repeat_depth * PMED and (kdp(n) is None or not KMED or kdp(n) >= a.repeat_depth * KMED)
    if fr < 0.5 and not deep:
        doubtful.add(n)
    elif fr < 0.5:
        log(f"{n} ({len(s)} bp) aligns to no plastome but is deep in plastid and all reads "
            f"(read depth {md / PMED:.1f}, k-mer depth {(kdp(n) or 0) / max(KMED, 0.01):.1f} of the plastid median): "
            f"kept as a plastid tandem repeat")
log(f"plastid test: {len(raw)} contigs, {len(foreign)} foreign stretches cut out, {len(doubtful)} contigs "
    f"mostly unaligned at plastid depth or below (kept only if reads link them at both ends)")

# ------------------------------------------------------------------ redundant contigs
# A contig is redundant when longer contigs cover 90% of it at 97% identity or more, together
# (partial overlaps add up, so an IR piece or a fragment repeated in a seed contig is removed too).
g.write_fasta(OUT("contigs_in.fa"), pieces)
paf = g.run(f"{a.minimap2} -x asm10 -X -N 50 -p 0.1 -t {a.threads} {OUT('contigs_in.fa')} {OUT('contigs_in.fa')}"
            f" 2>/dev/null", check=False)
covd = {n: bytearray(len(s)) for n, s in pieces.items()}
for line in paf.splitlines():
    f = line.split("\t")
    q, ql, qs, qe, t, tl = f[0], int(f[1]), int(f[2]), int(f[3]), f[5], int(f[6])
    match, blen = int(f[9]), int(f[10])
    if q == t or blen < 100 or match < 0.97 * blen:
        continue
    if ql < tl or (ql == tl and q > t):
        covd[q][qs:qe] = b"\x01" * (qe - qs)
drop = set()
for n in sorted(pieces, key=lambda n: len(pieces[n])):
    if sum(covd[n]) >= 0.9 * len(pieces[n]):
        drop.add(n)
S = {n: s for n, s in pieces.items() if n not in drop}
log("redundant contigs removed (90% covered by longer contigs):", len(drop), "kept:", len(S))


def out_end(e):          # end as string, outward direction at the right
    c, side = e
    return S[c] if side == "R" else g.rc(S[c])


def in_end(e):           # string entering the contig through this end
    c, side = e
    return S[c] if side == "L" else g.rc(S[c])


def overlap_link(left, right, window=800, minov=None):
    """Longest exact suffix/prefix overlap of left and right (right searched within window)."""
    minov = minov or a.min_overlap
    kk = min(25, minov)
    tail = left[-kk:]
    best = None
    win = right[:window]
    i = win.find(tail)
    while i != -1:
        ov = i + kk
        if ov >= minov and ov <= len(left) and left[-ov:] == right[:ov]:
            best = ov
        i = win.find(tail, i + 1)
    return (0, "", best) if best else None


def walk_link(w, right):
    """Join through walk w (which starts with the last SEED bases of left) into right."""
    for i in range(0, max(0, min(len(right), 500) - K), 15):
        km = right[i:i + K]
        if "N" in km:
            continue
        p = w.find(km)
        if p < 0:
            continue
        n = min(len(w) - p, len(right) - i, 300)
        same = sum(1 for x, y in zip(w[p:p + n], right[i:i + n]) if x == y)
        if n >= K and same >= 0.95 * n:
            return (min(SEED, len(w)), w[:p], i)
    return None


def walk_kind(lk, why, who=""):
    """Type and description of a join found through a walk: if the match lies inside the walk seed,
    the two ends simply overlap with a mismatch or two; otherwise reads supply the bridge."""
    bridge = len(lk[1]) - SEED
    if bridge <= 0:
        return "near_overlap", f"{SEED - len(lk[1]) + lk[2]} bp overlap at >=95% identity, not exact{who}"
    return "walk", f"read walk adds {bridge} bp beyond the contig end{who} ({why})"


def apply(left, right, link):
    tl, mid, tr = link
    return left[:len(left) - tl] + mid + right[tr:]


def flip(link):          # the same link seen from the other side
    tl, mid, tr = link
    return (tr, g.rc(mid), tl)


ENDS = [(c, s) for c in S for s in "LR"]
links = {}               # (X, Y) -> (link, type, detail), X outward end, Y inward end
for X in ENDS:
    for Y in ENDS:
        if X[0] == Y[0]:
            continue
        lk = overlap_link(out_end(X), in_end(Y))
        if lk:
            links[(X, Y)] = (lk, "overlap", f"{lk[2]} bp exact overlap")
            links[(Y, X)] = (flip(lk), "overlap", f"{lk[2]} bp exact overlap")
log("exact overlap links:", len(links) // 2)

WALKS = {}


def _walk_job(X):
    return X, walk(out_end(X)[-SEED:])


todo = [X for X in ENDS if not any(k[0] == X for k in links)]
log("walking out of", len(todo), "unlinked ends with", a.threads, "processes")
with Pool(max(1, a.threads)) as pool:
    for X, res in pool.imap_unordered(_walk_job, todo):
        WALKS[X] = res
for X, (w, why) in WALKS.items():
    for Y in ENDS:
        if Y[0] == X[0] or (X, Y) in links:
            continue
        lk = walk_link(w, in_end(Y))
        if lk:
            t, d = walk_kind(lk, why)
            links[(X, Y)] = (lk, t, d)
            links[(Y, X)] = (flip(lk), t, d)
log("links after walks:", len(links) // 2)

# doubtful contigs (mostly unaligned, not deep) stay only when reads link both their ends to plastid contigs
good = set(S) - doubtful
rescued = set()
changed = True
while changed:
    changed = False
    for n in doubtful - rescued:
        ends_ok = all(any(Y[0] in good | rescued for (X, Y) in links if X == (n, side)) for side in "LR")
        if ends_ok:
            rescued.add(n)
            changed = True
for n in sorted(doubtful - rescued):
    foreign[n] = S.pop(n)
    log(f"{n} ({len(foreign[n])} bp, {mean(COV[n]):.0%} aligned to a plastome, depth "
        f"{mean(DEP[n]) / PMED:.2f} of the plastid median, not linked at both ends): set aside as non-plastid")
for n in sorted(rescued):
    log(f"{n} is mostly unaligned but reads link it to plastid contigs at both ends: kept")
links = {k: v for k, v in links.items() if k[0][0] in S and k[1][0] in S}
WALKS = {X: v for X, v in WALKS.items() if X[0] in S}
ENDS = [(c, s_) for c in S for s_ in "LR"]
g.write_fasta(OUT("foreign.fa"), foreign)

# ------------------------------------------------------------------ chains from unique reciprocal links
partners = {}
for (X, Y) in links:
    partners.setdefault(X, set()).add(Y)
uniq = {X: next(iter(P)) for X, P in partners.items() if len(P) == 1 and len(partners.get(next(iter(P)), ())) == 1}
used, chains = set(), []


def right_end(c, o):
    return (c, "R") if o == "+" else (c, "L")


def entering(e):         # orientation of a contig entered through end e
    return "+" if e[1] == "L" else "-"


for c in S:
    if c in used:
        continue
    path, circular = [(c, "+")], False
    used.add(c)
    while True:                                    # extend to the right
        X = right_end(*path[-1])
        Y = uniq.get(X)
        if not Y:
            break
        if Y[0] == path[0][0]:
            circular = True
            break
        if Y[0] in used:
            break
        path.append((Y[0], entering(Y)))
        used.add(Y[0])
    if not circular:                               # extend to the left
        while True:
            fc, fo = path[0]
            X = (fc, "L") if fo == "+" else (fc, "R")
            Y = uniq.get(X)
            if not Y or Y[0] in used:
                break
            o = "-" if Y[1] == "L" else "+"        # entered from the right side
            path.insert(0, (Y[0], o))
            used.add(Y[0])
    chains.append({"path": path, "circular": circular})


def oriented(c, o):
    return S[c] if o == "+" else g.rc(S[c])


def chain_seq(ch):
    seq = oriented(*ch["path"][0])
    joins, segs = [], [(ch["path"][0][0], 0, len(seq))]
    for (c1, o1), (c2, o2) in zip(ch["path"], ch["path"][1:]):
        X, Y = right_end(c1, o1), ((c2, "L") if o2 == "+" else (c2, "R"))
        lk, typ, det = links[(X, Y)]
        pos = len(seq) - lk[0]
        off = len(seq) - lk[0] + len(lk[1]) - lk[2]
        seq = apply(seq, oriented(c2, o2), lk)
        joins.append([c1, c2, typ, det, pos])
        segs.append((c2, off, off + len(S[c2])))
    return seq, joins, segs


def flip_chain(ch):
    L = len(ch["seq"])
    ch["seq"] = g.rc(ch["seq"])
    ch["segs"] = [(c, L - e, L - s_) for c, s_, e in ch["segs"]]
    ch["joins"] = [[j[1], j[0], j[2], j[3], L - j[4]] for j in ch["joins"]][::-1]


for i, ch in enumerate(chains):
    ch["name"] = f"chain{i + 1}"
    ch["seq"], ch["joins"], ch["segs"] = chain_seq(ch)
log("chains:", len(chains), "from", len(S), "contigs;",
    sum(len(ch["path"]) > 1 for ch in chains), "multi-contig chains")

# ------------------------------------------------------------------ place chains on the reference (single-IR frame)
def align_chains(chs):
    g.write_fasta(OUT("chains.fa"), {ch["name"]: ch["seq"] for ch in chs})
    paf = g.run(f"{a.minimap2} -x asm20 -t {a.threads} {a.ref_single} {OUT('chains.fa')} 2>/dev/null", check=False)
    blocks = {}
    for line in paf.splitlines():
        f = line.split("\t")
        q, ql, qs, qe, st, ts, te, blen = f[0], int(f[1]), int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]), int(f[10])
        if blen >= 300:
            blocks.setdefault(q, []).append((qs, qe, st, ts, te, blen, ql, int(f[9])))
    return blocks


def split_ir_chains(chs, blocks):
    """A chain holding the collapsed IR plus single-copy flanks may read the IRa way round
    (SSC, IRa, LSC start), which has no place in the single-IR frame. Such chains are cut at the
    IR edges into pieces that overlap by 200 bp, so pieces that belong together rejoin by overlap."""
    if not REG:
        return chs, 0
    rb1, rb2 = REG["IRb"]
    out, n = [], 0
    with_ir = {}
    for ch in chs:
        irb = []
        for b in blocks.get(ch["name"], []):
            qs, qe, st, ts, te = b[0], b[1], b[2], b[3], b[4]
            lo, hi = max(ts, rb1 - 1), min(te, rb2)
            if hi - lo < 3000:
                continue
            # only the part of the block that lies in the reference IRb, in chain coordinates
            f0, f1 = (lo - ts) / max(1, te - ts), (hi - ts) / max(1, te - ts)
            if st == "+":
                irb.append((int(qs + f0 * (qe - qs)), int(qs + f1 * (qe - qs))))
            else:
                irb.append((int(qe - f1 * (qe - qs)), int(qe - f0 * (qe - qs))))
        if irb:
            with_ir[ch["name"]] = irb
    # the IR edges in the sample can lie kilobases away from the reference ones (IR expansion or
    # contraction): each edge is moved to the step between single-copy and double depth nearby
    cdep = depth_of({n_: ch["seq"] for ch in chs for n_ in [ch["name"]] if n_ in with_ir}, "ir_edges", clips=True) \
        if with_ir else {}

    KM = 25
    kset = set()
    for sq in [ch["seq"] for ch in chs] + [x for r_ in REFS for x in g.read_fasta(r_).values()]:
        for i_ in range(0, len(sq) - KM + 1):
            kset.add(sq[i_:i_ + KM])

    def plastid_tails(tl):
        """Half or more of the clipped tails (adapter removed, 30 bp or more) share a 25-mer with the
        assembly or a reference: the reads run on into plastid sequence, not adapter or foreign DNA."""
        ok = n_ = 0
        for t in tl:
            k_ = t.find("AGATCGGAAGAGC")
            t = t[:k_] if k_ >= 0 else t
            k_ = t.find(g.rc("AGATCGGAAGAGC"))
            t = t[k_ + 13:] if k_ >= 0 else t
            if len(t) < 30:
                continue
            n_ += 1
            if any(t[i_:i_ + KM] in kset or g.rc(t[i_:i_ + KM]) in kset for i_ in range(0, len(t) - KM + 1, 3)):
                ok += 1
        return n_ >= 2 and ok >= 0.5 * n_

    def ir_edge(name, dep, c, up, win=20000):
        """Edge of the IR near the reference-derived position c (up: the IR starts here, else ends).
        At a true IR edge, reads from the other IR copy run on into different sequence, so they align
        up to the edge and are soft-clipped there: a pile of clipped read starts (IR start) or ends
        (IR end). Candidates need such a pile, double depth on their IR side, and no matching pile in
        the opposite direction close by (a local artefact or duplicate stack makes both). Among them
        the pile size, discounted with distance from c, decides. Without a candidate: a nearby depth
        step, else double depth beyond c means the IR runs on to the chain end, else c stays."""
        L_ = len(dep)
        cs_ = [0]
        for v in dep:
            cs_.append(cs_[-1] + v)
        mn = lambda x, y: (cs_[max(0, min(L_, y))] - cs_[max(0, min(L_, x))]) / max(1, min(L_, y) - max(0, x))
        starts, ends = CLIPS.get(name, ({}, {}))
        same, other = (starts, ends) if up else (ends, starts)
        tails = TAILS.get(name, ({}, {}))[0 if up else 1]
        dbg = os.environ.get("GAPSEALER_DEBUG")
        cands = []
        for p, n_ in same.items():
            if abs(p - c) > win or n_ < max(4, 0.12 * PMED):
                continue
            mirror = max([m for q, m in other.items() if abs(q - p) <= 300] or [0])
            irside = mn(p, p + 3000) if up else mn(p - 3000, p)
            tl_ok = plastid_tails(tails.get(p, []))
            if dbg:
                log(f"  edge candidate {p} ({n_} reads): mirror {mirror}, IR side {irside / PMED:.2f}, plastid tails {tl_ok}")
            if mirror >= 0.8 * n_ or irside < 1.5 * PMED or not tl_ok:
                continue
            cands.append((p, n_))
        # which side of c may the edge lie on? near c either side; further away only where depth says
        # the IR goes on (outer side already double) or stops short (inner side not double)
        outer = mn(c - 2000, c) if up else mn(c, c + 2000)
        inner = mn(c, c + 2000) if up else mn(c - 2000, c)
        if outer >= 1.6 * PMED:
            side = "out"
        elif inner < 1.5 * PMED:
            side = "in"
        else:
            side = "both"
        is_out = lambda p: (p < c) if up else (p > c)
        ok_ = [(p, n_) for p, n_ in cands if abs(p - c) <= 1500 or side == "both"
               or (side == "out" and is_out(p)) or (side == "in" and not is_out(p))]
        if ok_:
            bp = max(ok_, key=lambda x: x[1] * 2.718 ** (-abs(x[0] - c) / 8000))[0]
            return bp, f"clipped reads ({same[bp]})"
        if side == "out":
            return (0 if up else L_), "double depth to the chain end"
        W = 400
        for p in sorted(range(max(W, c - 1500), min(L_ - W, c + 1500), 25), key=lambda p: abs(p - c)):
            l_, r_ = mn(p - W, p), mn(p, p + W)
            hi_, lo_ = (r_, l_) if up else (l_, r_)
            if hi_ >= 1.6 * PMED and lo_ <= 1.35 * PMED and hi_ >= 1.4 * max(lo_, 0.1):
                return p, "depth step"
        outer = mn(c - 2000, c) if up else mn(c, c + 2000)
        if outer >= 1.6 * PMED:
            return (0 if up else L_), "double depth to the chain end"
        return None, ""

    for ch in chs:
        irb = with_ir.get(ch["name"])
        L = len(ch["seq"])
        if not irb:
            out.append(ch)
            continue
        q0, q1 = min(b[0] for b in irb), max(b[1] for b in irb)
        d_ = cdep.get(ch["name"])
        if d_:
            e0, h0 = ir_edge(ch["name"], d_, q0, True) if q0 >= 1000 else (None, "")
            e1, h1 = ir_edge(ch["name"], d_, q1, False) if q1 <= L - 1000 else (None, "")
            if e0 is not None or e1 is not None:
                log(f"{ch['name']}: IR edges from the reference {q0}-{q1}; from the reads "
                    f"{e0 if e0 is not None else '-'} ({h0 or 'kept'}) to {e1 if e1 is not None else '-'} ({h1 or 'kept'})")
            q0 = e0 if e0 is not None else q0
            q1 = e1 if e1 is not None else q1
        cuts = [c for c in (q0, q1) if 1000 <= c <= L - 1000]
        if not cuts:
            out.append(ch)
            continue
        # single-copy pieces keep up to 1 kb of IR at the cut, the IR piece keeps none, so a flank
        # rejoins the IR (or its IRa copy) by exact overlap and no flank sequence sits beside the wrong copy
        m = min(1000, (q1 - q0) // 4)
        bounds = [0] + cuts + [L]
        for k, (x, y) in enumerate(zip(bounds, bounds[1:])):
            is_ir = x >= q0 - 1 and y <= q1 + 1
            x2 = x if (is_ir or x == 0) else max(0, x - m)
            y2 = y if (is_ir or y == L) else min(L, y + m)
            piece = {"name": f"{ch['name']}{'abc'[k]}", "path": ch["path"], "circular": False,
                     "seq": ch["seq"][x2:y2], "ir_piece": is_ir, "cut_left": x > 0, "cut_right": y < L,
                     "segs": [(c, max(s_, x2) - x2, min(e, y2) - x2) for c, s_, e in ch["segs"] if e > x2 and s_ < y2],
                     "joins": [[j[0], j[1], j[2], j[3], j[4] - x2] for j in ch["joins"] if x <= j[4] < y]}
            out.append(piece)
        n += 1
        log(f"{ch['name']} holds the IR and single-copy flanks; cut at {', '.join(str(c) for c in cuts)}")
    return out, n


blocks = align_chains(chains)
chains, nsplit = split_ir_chains(chains, blocks)
if nsplit:
    blocks = align_chains(chains)
placed, unplaced = [], []
for ch in chains:
    bl = blocks.get(ch["name"])
    if bl:
        qs, qe, st, ts, te, blen, ql, _m = max(bl, key=lambda b: b[5])
        ch["strand"], ch["aligned"] = st, blen
        ch["anchor"] = ts - qs if st == "+" else ts - (ql - qe)
        if st == "-":
            flip_chain(ch)
        placed.append(ch)
    else:
        unplaced.append(ch)
placed.sort(key=lambda ch: ch["anchor"])
log("chains placed on reference:", len(placed), "unplaced:", len(unplaced))
# how close is the reference? identity of the longest block of each placed chain, weighted by length
_m = _n = 0
for line in g.run(f"{a.minimap2} -x asm20 -c -t {a.threads} {a.ref_single} {OUT('chains.fa')} 2>/dev/null",
                  check=False).splitlines():
    f = line.split("\t")
    if int(f[10]) >= 1000:
        _m, _n = _m + int(f[9]), _n + int(f[10])
REF_IDENT = _m / max(1, _n)
CLOSE = REF_IDENT >= a.close_identity
log(f"identity to the reference {REF_IDENT:.3f}: " + (
    "close reference, chains are ordered and oriented by it and read links only join neighbours"
    if CLOSE else "distant reference, read links decide the order and the reference only fills in"))
if not placed:                      # nothing aligns: keep the longest chains in length order
    placed = sorted(chains, key=lambda ch: -len(ch["seq"]))
    for ch in placed:
        ch.update(strand="+", anchor=len(placed) - placed.index(ch), aligned=0)
    unplaced = []
    log("WARNING no chain aligned to the reference; chains joined in length order")

# ------------------------------------------------------------------ links between chain ends
CH = {ch["name"]: ch for ch in placed + unplaced}
WALK_BY_SEED = {out_end(X)[-SEED:]: res for X, res in WALKS.items()}
WALK_CACHE = {}


def c_out(e):
    s_ = CH[e[0]]["seq"]
    return s_ if e[1] == "R" else g.rc(s_)


def c_in(e):
    s_ = CH[e[0]]["seq"]
    return s_ if e[1] == "L" else g.rc(s_)


clinks = {}
CENDS = [(n, side) for n in CH for side in "LR"]
for X in CENDS:
    for Y in CENDS:
        if X[0] == Y[0] or (X, Y) in clinks:
            continue
        lk = overlap_link(c_out(X), c_in(Y), window=a.ir_window)
        if lk:
            clinks[(X, Y)] = (lk, "overlap", f"{lk[2]} bp exact overlap")
            clinks[(Y, X)] = (flip(lk), "overlap", f"{lk[2]} bp exact overlap")
            continue
        wr = WALK_BY_SEED.get(c_out(X)[-SEED:])
        if wr:
            lk = walk_link(wr[0], c_in(Y))
            if lk:
                t, d = walk_kind(lk, wr[1])
                clinks[(X, Y)] = (lk, t, d)
                clinks[(Y, X)] = (flip(lk), t, d)
log("links between chain ends:", len(clinks) // 2)

# a placed chain that no read links to anything and whose reference span other chains already cover
# is a redundant or plastid-like copy (nuclear or mitochondrial); it goes to unplaced.fa
spans = {}
for ch in placed:
    bl = blocks.get(ch["name"], [])
    spans[ch["name"]] = [(b[3], b[4]) for b in bl]


def covered(name):
    own = spans.get(name, [])
    tot = sum(e - s_ for s_, e in own)
    if not tot:
        return 0
    others = [iv for n, ivs in spans.items() if n != name and len(CH[n]["seq"]) > len(CH[name]["seq"]) for iv in ivs]
    cov = 0
    for s_, e in own:
        pts = sorted((max(s_, x), min(e, y)) for x, y in others if min(e, y) > max(s_, x))
        cur = s_
        for x, y in pts:
            if y > cur:
                cov += y - max(x, cur)
                cur = y
    return cov / tot


linked = {X[0] for X, _ in clinks}
redundant = [ch["name"] for ch in placed if ch["name"] not in linked and len(placed) > 1 and covered(ch["name"]) >= 0.8]
for n in redundant:
    log(f"{n} ({len(CH[n]['seq'])} bp) has no read link and its reference span is covered by longer chains; "
        f"set aside as redundant or plastid-like copy")
placed = [ch for ch in placed if ch["name"] not in redundant]
info_redundant = len(redundant)


def end_link(left, right, lname, rname):
    """Overlap, else walk from left, else walk back from right. Returns (link, type, detail)."""
    lk = overlap_link(left, right, window=a.ir_window)
    if lk:
        return lk, "overlap", f"{lk[2]} bp exact overlap"
    seed = left[-SEED:]
    if seed not in WALK_CACHE:
        WALK_CACHE[seed] = WALK_BY_SEED.get(seed) or walk(seed)
    w, why = WALK_CACHE[seed]
    lk = walk_link(w, right)
    if lk:
        return (lk,) + walk_kind(lk, why, f" (from {lname})")
    seed2 = g.rc(right[:SEED])
    if seed2 not in WALK_CACHE:
        WALK_CACHE[seed2] = WALK_BY_SEED.get(seed2) or walk(seed2)
    w2, why2 = WALK_CACHE[seed2]
    lk2 = walk_link(w2, g.rc(left))
    if lk2:
        return (flip(lk2),) + walk_kind(lk2, why2, f" (from {rname})")
    return (0, "N" * a.gap_n, 0), "gap", f"no read joins {lname} to {rname} ({why}; {why2})"


def finish(circ, joins, info):
    name = f"{a.sample}_GapSealer"
    g.write_fasta(OUT("scaffold.fasta"), {name: circ})
    with open(OUT("joins.tsv"), "w") as o:
        o.write("junction\tleft\tright\ttype\tdetail\tposition_approx\n")
        for i, j in enumerate(joins, 1):
            o.write(f"{i}\t{j[0]}\t{j[1]}\t{j[2]}\t{j[3]}\t{j[4] + 1}\n")
    with open(OUT("layout.tsv"), "w") as o:
        o.write("chain\tstatus\tlength\tcontigs\tstrand\treference_anchor\taligned_bp\n")
        for ch in placed + unplaced:
            st = "placed" if ch in placed else "unplaced"
            o.write(f"{ch['name']}\t{st}\t{len(ch['seq'])}\t{','.join(c + o_ for c, o_ in ch['path'])}\t"
                    f"{ch.get('strand', '.')}\t{ch.get('anchor', '.')}\t{ch.get('aligned', 0)}\n")
    types = [j[2] for j in joins]
    info.update(reference_identity=round(REF_IDENT, 3), close_reference=CLOSE, plastid_median_depth=PMED,
                foreign_stretches_removed=len(foreign), redundant_contigs_removed=len(drop),
                reference_ordered_gaps=sum(1 for j in joins if j[2] == "gap" and "ordered by the reference" in j[3]))
    info.update(length=len(circ), n_bases=circ.count("N"), gaps=types.count("gap"),
                joins_overlap=types.count("overlap"), joins_near_overlap=types.count("near_overlap"),
                joins_walk=types.count("walk"))
    json.dump(info, open(OUT("scaffold.json"), "w"), indent=1)
    for f in ("reads.txt", "single.bam", "plastid_test.fa", "ir_edges.fa"):
        if os.path.exists(OUT(f)):
            os.remove(OUT(f))
    log(json.dumps(info))
    sys.exit(0)


# ------------------------------------------------------------------ circle built around the IR chain
REFLEN = len(next(iter(g.read_fasta(a.ref_single).values())))


def find_ir_chain():
    """The one chain that is the collapsed IR: 5 kb or more, cut out as an IR piece or aligned
    mostly (70%) inside the reference IRb. None if there is no such chain or more than one."""
    if not REG:
        return None
    rb1, rb2 = REG["IRb"]
    bl_now = align_chains(placed)
    cands = []
    for ch in placed:
        if len(ch["seq"]) < 5000:
            continue
        bl = bl_now.get(ch["name"], [])
        tot = sum(b[4] - b[3] for b in bl) or 1
        inir = sum(min(b[4], rb2) - max(b[3], rb1 - 1) for b in bl if min(b[4], rb2) > max(b[3], rb1 - 1))
        if ch.get("ir_piece") or inir / tot >= 0.7:
            cands.append(ch["name"])
    # a piece cut out at IR edges found in the reads beats one that merely lies in the reference IR
    # (a reference with an expanded IR also covers single-copy genes of the sample)
    cut = [n for n in cands if CH[n].get("ir_piece")]
    if len(cut) == 1:
        return cut[0]
    return cands[0] if len(cands) == 1 else None


def oriented_chain(n, o):
    ch = dict(CH[n])
    if o == "-":
        flip_chain(ch)
    return ch


def traverse(names, start_end, end_end, inc=None):
    """Walk one single-copy region from start_end (entered from the IR) to end_end (left towards the IR).
    Read links decide the next chain; reference order (in the walking direction) only where none exists."""
    names = set(names)
    if not names:
        return None
    if start_end and start_end[0] in names:
        cur, o = start_end[0], ("+" if start_end[1] == "L" else "-")
    else:
        cur, o = min(names, key=lambda n: CH[n].get("anchor", 0)), "+"
    if inc is None:                      # direction along the reference: given, or from the first chain
        inc = o == "+"
    reserved = end_end[0] if end_end and end_end[0] in names and end_end[0] != cur else None
    ch = oriented_chain(cur, o)
    seq, jn, sg = ch["seq"], [list(j) for j in ch["joins"]], list(ch["segs"])
    used, order = {cur}, [(cur, o, "from IR")]

    def dist(x, y):
        d = fwd(CH[x].get("anchor", 0), CH[y].get("anchor", 0))
        return d if inc else (REFLEN - d) % max(REFLEN, 1)

    while True:
        left = [n for n in names if n not in used]
        if not left:
            break
        X = (cur, "R") if o == "+" else (cur, "L")
        pool_ = [n for n in left if n != reserved] or left
        cands = [(Y, v) for (X2, Y), v in clinks.items() if X2 == X and Y[0] in pool_]
        if CLOSE and cands:              # with a close reference, a link may only reach the next chain on it
            nearest = min(pool_, key=lambda n: dist(cur, n))
            dn = dist(cur, nearest)
            cands = [c for c in cands if dist(cur, c[0][0]) <= dn + 3000
                     and (("+" if c[0][1] == "L" else "-") == "+") == inc]
        if cands:
            Y, (lk, typ, det) = min(cands, key=lambda c: ((("+" if c[0][1] == "L" else "-") == "+") != inc,
                                                          dist(cur, c[0][0])))
            nxt, no, how = Y[0], ("+" if Y[1] == "L" else "-"), "read link"
        else:
            if pool_ == [reserved]:
                nxt, no = reserved, ("+" if end_end[1] == "R" else "-")
            else:
                nxt = min(pool_, key=lambda n: dist(cur, n))
                no = "+" if inc else "-"
            lk = typ = det = None
            how = "reference order"
        nch = oriented_chain(nxt, no)
        if lk is None:
            lk, typ, det = end_link(seq, nch["seq"], cur, nxt)
        off = len(seq) - lk[0] + len(lk[1]) - lk[2]
        jn.append([cur, nxt, typ, det + ("" if how == "read link" else "; pieces ordered by the reference"),
                   len(seq) - lk[0]])
        seq = apply(seq, nch["seq"], lk)
        jn += [[j[0], j[1], j[2], j[3], j[4] + off] for j in nch["joins"]]
        sg += [(c, s_ + off, e + off) for c, s_, e in nch["segs"]]
        used.add(nxt)
        order.append((nxt, no, how))
        cur, o = nxt, no
    return seq, jn, sg, order


def fwd(a_, b_):                   # distance along the reference from anchor a_ to anchor b_
    return (b_ - a_) % max(REFLEN, 1)


irn = find_ir_chain()
if irn:
    ir_ch = CH[irn]
    irseq = ir_ch["seq"]
    if ir_ch.get("cut_left"):            # a cut made from the reference alignment is approximate:
        irseq = irseq[150:]              # keep only certain IR, the flank pieces carry the rest
    if ir_ch.get("cut_right"):
        irseq = irseq[:-150]
    others = [ch["name"] for ch in placed if ch["name"] != irn]
    others += [ch["name"] for ch in unplaced if ch["name"] in linked]
    # IR chain ends at single-copy depth are flank, not IR (a reference-based cut can leave them in,
    # where the IR boundary of the sample and the reference differ). They are trimmed off and become
    # flank chains that carry 1 kb of IR, so they rejoin the IR by exact overlap.
    tmpf = OUT("ir_check.fa")
    g.write_fasta(tmpf, {"IRCHAIN": irseq, **{f"o_{n}": CH[n]["seq"] for n in others}})
    rd = [r for r in a.reads if os.path.exists(r) and os.path.getsize(r) > 0]
    parts = []
    for k_, grp in enumerate([rd[:2]] + [[r] for r in rd[2:]]):
        bam = OUT(f"ir_check_{k_}.bam")
        g.run(f"{a.minimap2} -t {a.threads} -ax sr {tmpf} {' '.join(grp)} 2>/dev/null | {a.samtools} view -b -F 0x904 -o {bam} -")
        parts.append(bam)
    g.run(f"{a.samtools} cat {' '.join(parts)} | {a.samtools} sort -o {OUT('ir_check.bam')} - 2>/dev/null")
    irdep, scdep = [0] * len(irseq), []
    for line in g.run(f"{a.samtools} depth -a {OUT('ir_check.bam')}").splitlines():
        c_, p_, v_ = line.split()
        if c_ == "IRCHAIN":
            irdep[int(p_) - 1] = int(v_)
        else:
            scdep.append(int(v_))
    for f_ in parts + [OUT("ir_check.bam"), tmpf]:
        if os.path.exists(f_):
            os.remove(f_)
    scmed = g.median([v for v in scdep if v > 0]) or 1
    HW = 250
    csum = [0]
    for v in irdep:
        csum.append(csum[-1] + v)
    sm = lambda i: (csum[min(len(irdep), i + HW)] - csum[max(0, i - HW)]) / max(1, min(len(irdep), i + HW) - max(0, i - HW))
    cutL, cutR = 0, len(irseq)
    while cutL < len(irseq) // 3 and sm(cutL) < 1.25 * scmed:
        cutL += 50
    while cutR > 2 * len(irseq) // 3 and sm(cutR - 1) < 1.25 * scmed:
        cutR -= 50
    cutL = cutL if cutL >= 1000 else 0
    cutR = cutR if len(irseq) - cutR >= 1000 else len(irseq)
    log(f"IR chain depth check: single-copy median {scmed}, IR chain mean {sum(irdep) / max(1, len(irdep)):.1f}; "
        f"trimmed {cutL} bp at the left end and {len(irseq) - cutR} bp at the right end")
    new_flanks = []
    if cutR < len(irseq):
        fl = {"name": f"{irn}_flankR", "path": [], "circular": False, "seq": irseq[max(0, cutR - 1000):],
              "segs": [], "joins": [], "anchor": CH[irn].get("anchor", 0) + cutR, "strand": "+"}
        new_flanks.append((fl, "R"))
    if cutL > 0:
        fl = {"name": f"{irn}_flankL", "path": [], "circular": False, "seq": irseq[:cutL + 1000],
              "segs": [], "joins": [], "anchor": CH[irn].get("anchor", 0), "strand": "+"}
        new_flanks.append((fl, "L"))
    if new_flanks:
        irseq = irseq[cutL:cutR]
        CH[irn] = dict(CH[irn], seq=irseq)
        for fl, side in new_flanks:
            CH[fl["name"]] = fl
            others.append(fl["name"])
            # the far end of the flank inherits the IR chain's links on that side; its IR end overlaps the IR
            far = (fl["name"], side)
            for (X, Y), v in list(clinks.items()):
                if X == (irn, side) and Y[0] != irn:
                    clinks[(far, Y)] = v
                    clinks[(Y, far)] = (flip(v[0]), v[1], v[2])
                    del clinks[(X, Y)]
                    clinks.pop((Y, X), None)
            near = (fl["name"], "L" if side == "R" else "R")
            Xir = (irn, side)
            lk = overlap_link(c_out(Xir), c_in(near), window=a.ir_window)
            if lk:
                clinks[(Xir, near)] = (lk, "overlap", f"{lk[2]} bp exact overlap")
                clinks[(near, Xir)] = (flip(lk), "overlap", f"{lk[2]} bp exact overlap")
            linked.add(fl["name"])

    # IR that reads do not hold in one piece: a chain that starts (or ends) with a contig of 1 kb or
    # more at about double depth, next to the IR on the reference, carries part of the IR. That part
    # is moved to the IR (joined by overlap, walk or gap) so that both IR copies hold it.
    import re as _re

    def dpv(c):
        m_ = _re.search(r"_dp([0-9.]+)$", c)
        return float(m_.group(1)) if m_ else None

    ws = sorted((dpv(c), e - s_) for ch in placed for c, s_, e in ch["segs"] if dpv(c) is not None and e - s_ >= 1000)
    mdp, acc = (ws[-1][0] if ws else 0), 0
    for d_, l_ in ws:
        acc += l_
        if acc >= sum(l for _, l in ws) / 2:
            mdp = d_
            break
    ext = {"L": [], "R": []}
    ir_a0 = CH[irn].get("anchor", 0)
    ir_a1 = ir_a0 + len(irseq)
    for n in list(others):
        ch = CH[n]
        sg = sorted(ch["segs"], key=lambda x: x[1])
        if len(sg) < 2 or not mdp:
            continue
        a0 = ch.get("anchor", 0)
        if abs(a0 - ir_a1) < abs(a0 + len(ch["seq"]) - ir_a0):
            side, seg = "R", sg[0]           # chain begins where the IR ends
        else:
            side, seg = "L", sg[-1]          # chain ends where the IR begins
        d_ = dpv(seg[0])
        near_ir = min(abs(a0 - ir_a1), abs(a0 + len(ch["seq"]) - ir_a0)) < 5000
        if not d_ or not 1.5 * mdp <= d_ <= 3.0 * mdp or seg[2] - seg[1] < 1000 or not near_ir:
            continue
        L_ = len(ch["seq"])
        new = dict(ch)
        if side == "R":
            cut = max(0, min(seg[2], L_))
            part, keep0 = ch["seq"][:cut], max(0, cut - 1000)
            new["seq"] = ch["seq"][keep0:]
            new["segs"] = [(c, max(0, s_ - keep0), e - keep0) for c, s_, e in ch["segs"] if e > keep0]
            new["joins"] = [[j[0], j[1], j[2], j[3], j[4] - keep0] for j in ch["joins"] if j[4] >= cut]
            ext["R"].append((n, part))
        else:
            cut = max(0, seg[1])
            part, keep1 = ch["seq"][cut:], min(L_, cut + 1000)
            new["seq"] = ch["seq"][:keep1]
            new["segs"] = [(c, s_, min(e, keep1)) for c, s_, e in ch["segs"] if s_ < keep1]
            new["joins"] = [j for j in ch["joins"] if j[4] < cut]
            ext["L"].append((n, part))
        CH[n] = new
        log(f"{n}: its {'first' if side == 'R' else 'last'} contig {seg[0]} ({len(part)} bp) is at IR depth; "
            f"moved to the IR {'right' if side == 'R' else 'left'} end")
    ir_joins = []
    for n, part in ext["R"]:
        lk, typ, det = end_link(irseq, part, f"{irn}_end", f"{n}_IR_part")
        ir_joins.append([f"{irn}_end", f"{n}_IR_part", typ, det, len(irseq) - lk[0]])
        irseq = apply(irseq, part, lk)
    for n, part in ext["L"]:
        lk, typ, det = end_link(part, irseq, f"{n}_IR_part", f"{irn}_start")
        off = len(part) - lk[0] + len(lk[1]) - lk[2]
        ir_joins = [[j[0], j[1], j[2], j[3], j[4] + off] for j in ir_joins]
        ir_joins.insert(0, [f"{n}_IR_part", f"{irn}_start", typ, det, len(part) - lk[0]])
        irseq = apply(part, irseq, lk)
    ira_joins = [[j[1], j[0], j[2], j[3], len(irseq) - j[4]] for j in ir_joins][::-1]
    PL = [Y for (X, Y) in clinks if X == (irn, "L") and Y[0] in others]
    PR = [Y for (X, Y) in clinks if X == (irn, "R") and Y[0] in others]
    # regions: chains connected by read links share a region; a component touching the IR's left
    # end is the LSC, one touching its right end the SSC; the rest go by their reference position
    adj = {n: set() for n in others}
    for (X, Y) in clinks:
        if X[0] in adj and Y[0] in adj:
            adj[X[0]].add(Y[0])
    comp, k = {}, 0
    for n in others:
        if n in comp:
            continue
        k += 1
        stack = [n]
        while stack:
            x = stack.pop()
            if x in comp:
                continue
            comp[x] = k
            stack += list(adj[x])
    lscL, sscL = REG["LSC"], REG["SSC"]
    region = {}
    for c in set(comp.values()):
        mem = [n for n in others if comp[n] == c]
        touchL = any(Y[0] in mem for Y in PL)
        touchR = any(Y[0] in mem for Y in PR)
        if touchL != touchR:
            r = "LSC" if touchL else "SSC"
        else:
            mid = sum((CH[n].get("anchor", 0) + len(CH[n]["seq"]) / 2) * len(CH[n]["seq"]) for n in mem) / \
                sum(len(CH[n]["seq"]) for n in mem)
            r = "SSC" if sscL[0] <= mid <= sscL[1] or mid > (REG["IRb"][0] + REG["IRb"][1]) / 2 else "LSC"
        for n in mem:
            region[n] = r
    lsc = [n for n in others if region[n] == "LSC"]
    ssc = [n for n in others if region[n] == "SSC"]
    pick = lambda P, names: sorted([Y for Y in P if Y[0] in names], key=lambda Y: (Y[1] != "L", -len(CH[Y[0]]["seq"])))
    pl, pr = pick(PL, lsc), pick(PR, ssc)
    # LSC: start after IRa at the IR-linked chain that lies earlier on the reference, end before IRb at
    # the other; it is walked in the reference direction, whatever the orientation of its first chain
    # (in Goetzeoideae that chain is the inverted trnQ-rpoB block)
    pl = sorted(pl, key=lambda Y: CH[Y[0]].get("anchor", 0))
    L_start = pl[0] if pl else None
    L_end = next((Y for Y in pl[1:] if Y[0] != L_start[0]), None) if pl else None
    S_start = pr[0] if pr else None
    S_end = next((Y for Y in pr[1:] if Y[0] != S_start[0]), None) if pr else None
    # One chain linked to an IR end fits two places: next to IRb in one orientation or next to IRa
    # in the other. It goes where its orientation agrees with the reference (chains are stored in
    # reference orientation): entered at its right end from the IR's left end, it precedes IRb.
    if pl and len({Y[0] for Y in pl}) == 1:
        Y = next((y for y in pl if y[1] == "R"), pl[0])
        L_start, L_end = (None, Y) if Y[1] == "R" else (Y, None)
    if pr and len({Y[0] for Y in pr}) == 1:
        Y = next((y for y in pr if y[1] == "L"), pr[0])
        S_start, S_end = (Y, None) if Y[1] == "L" else (None, Y)
    log(f"IR chain {irn} ({len(irseq)} bp); LSC chains {len(lsc)}, SSC chains {len(ssc)}; "
        f"IR left end links {[Y[0] for Y in PL]}, right end links {[Y[0] for Y in PR]}")
    T_L = traverse(lsc, L_start, L_end, inc=True)
    T_S = traverse(ssc, S_start, S_end)
    pieces = []
    if T_L:
        pieces.append(("LSC", T_L))
    pieces.append(("IRb", (irseq, ir_joins, [], [(irn, "+", "IR")])))
    if T_S:
        pieces.append(("SSC", T_S))
    pieces.append(("IRa", (g.rc(irseq), ira_joins, [], [(irn, "-", "IR copy")])))
    seq, joins = pieces[0][1][0], [list(j) for j in pieces[0][1][1]]
    prev = pieces[0][0]
    for nm, (pseq, pj, ps, po) in pieces[1:]:
        lk, typ, det = end_link(seq, pseq, f"{prev}_end", f"{nm}_start")
        off = len(seq) - lk[0] + len(lk[1]) - lk[2]
        joins.append([f"{prev}_end", f"{nm}_start", typ, det, len(seq) - lk[0]])
        seq = apply(seq, pseq, lk)
        joins += [[j[0], j[1], j[2], j[3], j[4] + off] for j in pj]
        prev = nm
    circ = seq
    lk, typ, det = end_link(circ, circ[:5000], "IRa_end", f"{pieces[0][0]}_start")
    if typ == "gap":
        joins.append(["IRa_end", f"{pieces[0][0]}_start", "gap", det, len(circ)])
        circ = circ + lk[1]
    else:
        tl, mid, tr = lk
        circ = (circ[:len(circ) - tl] + mid)[tr:]
        joins.append(["IRa_end", f"{pieces[0][0]}_start", typ, det, len(circ) - len(mid)])
    for n in others:
        CH[n]["status"] = f"placed_{region[n]}"
    CH[irn]["status"] = "placed_IR"
    order_txt = " | ".join(f"{nm}: " + " ".join(f"{n}{o}({h})" for n, o, h in pc[3]) for nm, pc in pieces)
    log("circle built around the IR:", len(circ), "bp,", circ.count("N"), "N; order:", order_txt)
    info = {"status": "ok", "method": "IR-centred", "chains": len(chains), "placed": len(placed),
            "unplaced": len([n for n in CH if n not in others and n != irn]),
            "redundant_set_aside": info_redundant, "contigs": len(S), "contained_removed": len(drop),
            "ir_chain": irn, "ir_left_boundary": "IR chain", "ir_right_boundary": "IR chain"}
    unplaced = [CH[n] for n in CH if n not in others and n != irn]
    g.write_fasta(OUT("unplaced.fa"), {ch["name"]: ch["seq"] for ch in unplaced})
    finish(circ, joins, info)
log("no single IR chain; building in the single-IR frame instead")

# ------------------------------------------------------------------ walk the chains: read links first, reference order second
REFLEN = len(next(iter(g.read_fasta(a.ref_single).values())))
pl_names = [ch["name"] for ch in placed]


def fwd(a_, b_):                   # distance along the reference from anchor a_ to anchor b_
    return (b_ - a_) % max(REFLEN, 1)


cur = placed[0]["name"]
used = {cur}
seq = CH[cur]["seq"]
joins = [list(j) for j in CH[cur]["joins"]]
segs = list(CH[cur]["segs"])
order = [(cur, "+", "start")]
cur_o = "+"
while True:
    X = (cur, "R") if cur_o == "+" else (cur, "L")
    cands = [(Y, v) for (X2, Y), v in clinks.items() if X2 == X and Y[0] not in used]
    rest_ = [n for n in pl_names if n not in used]
    if CLOSE and cands and rest_:        # with a close reference, a link may only reach the next chain on it
        dn = min(fwd(CH[cur].get("anchor", 0), CH[n]["anchor"]) for n in rest_)
        cands = [c for c in cands if c[0][0] in pl_names and c[0][1] == "L"
                 and fwd(CH[cur].get("anchor", 0), CH[c[0][0]]["anchor"]) <= dn + 3000]
    if cands:
        def score(c):
            Y = c[0]
            o = "+" if Y[1] == "L" else "-"
            return (0 if o == "+" else 1, fwd(CH[cur].get("anchor", 0), CH[Y[0]].get("anchor", 0)))
        Y, (lk, typ, det) = min(cands, key=score)
        nxt, o = Y[0], ("+" if Y[1] == "L" else "-")
        how = "read link"
    else:
        rest = [n for n in pl_names if n not in used]
        if not rest:
            break
        nxt = min(rest, key=lambda n: fwd(CH[cur].get("anchor", 0), CH[n]["anchor"]))
        o, how = "+", "reference order"
        lk = typ = det = None
    ch = dict(CH[nxt])
    if o == "-":
        flip_chain(ch)                 # a flipped copy; link keys keep the stored orientation
    if lk is None:
        lk, typ, det = end_link(seq, ch["seq"], cur, nxt)
    off = len(seq) - lk[0] + len(lk[1]) - lk[2]
    joins.append([cur, nxt, typ, det + ("" if how == "read link" else "; pieces ordered by the reference"), len(seq) - lk[0]])
    seq = apply(seq, ch["seq"], lk)
    joins += [[j[0], j[1], j[2], j[3], j[4] + off] for j in ch["joins"]]
    segs += [(c, s_ + off, e + off) for c, s_, e in ch["segs"]]
    order.append((nxt, o, how))
    used.add(nxt)
    cur, cur_o = nxt, o
unplaced = [CH[n] for n in CH if n not in used]
g.write_fasta(OUT("unplaced.fa"), {ch["name"]: ch["seq"] for ch in unplaced})
single = seq
log("single-IR scaffold:", len(single), "bp,", single.count("N"), "N; order:",
    " ".join(f"{n}{o}({h})" for n, o, h in order))

# ------------------------------------------------------------------ IR: locate, refine by depth, copy
info = {"status": "ok", "chains": len(chains), "placed": len(placed), "unplaced": len(unplaced),
        "redundant_set_aside": info_redundant,
        "contigs": len(S), "contained_removed": len(drop)}
ir = None
if REG:
    g.write_fasta(OUT("single.fa"), {"single": single})
    paf = g.run(f"{a.minimap2} -x asm20 -c {a.ref_single} {OUT('single.fa')} 2>/dev/null", check=False)
    rb1, rb2 = REG["IRb"]
    lo, hi = None, None
    for line in paf.splitlines():
        f = line.split("\t")
        qs, qe, st, ts, te = int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8])
        if st != "+" or te < rb1 or ts > rb2:
            continue
        s1 = qs + max(0, rb1 - 1 - ts)
        s2 = qe - max(0, te - rb2)
        lo = s1 if lo is None else min(lo, s1)
        hi = s2 if hi is None else max(hi, s2)
    # the collapsed IR is the long contig at about twice the depth of the others (SPAdes _dp names)
    import re as _re
    dps = [(float(m.group(1)), e - s_, c, s_, e) for c, s_, e in segs
           for m in [_re.search(r"_dp([0-9.]+)$", c)] if m]
    ir_src = "reference alignment"
    if dps:
        tot = sorted((d, l) for d, l, *_ in dps if l >= 1000)
        acc, mdp = 0, (tot[-1][0] if tot else 0)
        for d, l in tot:
            acc += l
            if acc >= sum(l for _, l in tot) / 2:
                mdp = d
                break
        hc = [x for x in dps if x[1] >= 3000 and 1.5 * mdp <= x[0] <= 3.0 * mdp]
        if hc:
            x = max(hc, key=lambda x: x[1])
            lo, hi, ir_src = max(0, x[3]), min(len(single), x[4]), f"high-depth contig {x[2]}"
            log(f"IR candidate from contig depth: {x[2]} at {lo + 1}-{hi} (contig depth {x[0]}, median {mdp})")
    if lo is not None and hi - lo > 1000:
        # depth on the single-IR scaffold: the collapsed IR should sit at about twice the single-copy depth
        rd = [r for r in a.reads if os.path.exists(r) and os.path.getsize(r) > 0]
        groups = [rd[:2]] + [[r] for r in rd[2:]]          # the pair, then unpaired reads on their own
        parts = []
        for k, grp in enumerate(groups):
            bam = OUT(f"single_{k}.bam")
            g.run(f"{a.minimap2} -t {a.threads} -ax sr {OUT('single.fa')} {' '.join(grp)} 2>/dev/null"
                  f" | {a.samtools} view -b -F 0x904 -o {bam} -")
            parts.append(bam)
        g.run(f"{a.samtools} cat {' '.join(parts)} | {a.samtools} sort -o {OUT('single.bam')} - 2>/dev/null")
        for p_ in parts:
            os.remove(p_)
        dep = [0] * len(single)
        for line in g.run(f"{a.samtools} depth -a {OUT('single.bam')}").splitlines():
            _, p, v = line.split()
            dep[int(p) - 1] = int(v)
        sc = [d for i, d in enumerate(dep) if (i < lo or i >= hi) and single[i] != "N"]
        med = g.median(sc) or 1
        W = 400

        def mean(x, y):
            v = [dep[i] for i in range(max(0, x), min(len(dep), y)) if single[i] != "N"]
            return sum(v) / len(v) if len(v) > W // 2 else None

        # The run of about double depth that overlaps the candidate is the IR. This also finds the IR
        # when SPAdes merged it with single-copy sequence into one contig.
        n = len(single)
        cs, cn = [0], [0]
        for i in range(n):
            okb = single[i] != "N"
            cs.append(cs[-1] + (dep[i] if okb else 0))
            cn.append(cn[-1] + okb)
        H, B = 250, 50

        def smooth(i):
            x, y = max(0, i - H), min(n, i + H)
            k = cn[y] - cn[x]
            return (cs[y] - cs[x]) / k if k > H // 2 else None

        bins = [(smooth(i) or 0) >= 1.5 * med for i in range(0, n, B)]
        druns, i = [], 0
        while i < len(bins):
            if bins[i]:
                j = i
                while j < len(bins) and bins[j]:
                    j += 1
                if druns and i - druns[-1][1] <= 1500 // B:     # bridge short dips
                    druns[-1][1] = j
                else:
                    druns.append([i, j])
                i = j
            else:
                i += 1
        druns = [(x * B, min(n, y * B)) for x, y in druns if (y - x) * B >= 5000]
        ov = [(min(hi, y) - max(lo, x), x, y) for x, y in druns if min(hi, y) > max(lo, x)]
        if ov:
            _, x, y = max(ov)
            log(f"double-depth run {x + 1}-{y} overlaps the IR candidate {lo + 1}-{hi}")
            lo, hi, ir_src = x, y, "double-depth run"

        def step(c, up, win=1000):
            bestp, bests = c, 0
            for p in range(max(W, c - win), min(len(dep) - W, c + win), 20):
                l, r = mean(p - W, p), mean(p, p + W)
                if l is None or r is None:
                    continue
                sc_ = (r - l) if up else (l - r)
                if sc_ > bests:
                    bests, bestp = sc_, p
            l, r = mean(bestp - W, bestp), mean(bestp, bestp + W)
            ok = l is not None and r is not None and (
                (up and r >= 1.5 * med and r >= 1.4 * max(l, 0.1)) or (not up and l >= 1.5 * med and l >= 1.4 * max(r, 0.1)))
            return (bestp, "depth step") if ok else (c, ir_src)
        s1, how1 = step(lo, True)
        s2, how2 = step(hi, False)
        ir = (s1, s2)
        if not 5000 <= s2 - s1 <= 40000:
            log(f"WARNING IR length {s2 - s1} bp is outside 5-40 kb; check the IR boundaries")
            info["ir_warning"] = f"IR length {s2 - s1} bp outside 5-40 kb"
        info.update(ir_single_frame=[s1 + 1, s2], ir_left_boundary=how1, ir_right_boundary=how2,
                    single_copy_median_depth=med, ir_mean_depth=round(sum(dep[s1:s2]) / max(1, s2 - s1), 1))
        log(f"IR in single-IR scaffold {s1 + 1}-{s2} (left from {how1}, right from {how2}); "
            f"single-copy median depth {med}, IR mean depth {info['ir_mean_depth']}")
    else:
        log("WARNING reference IRb not found in the scaffold; no IR copy made")
        info["ir_note"] = "IRb not found in scaffold"
else:
    info["ir_note"] = "reference has no inverted repeat"

if ir:
    ira = g.rc(single[ir[0]:ir[1]])
    lk, typ, det = end_link(single, ira, "SSC_end", "IRa_start")
    joins.append(["SSC_end", "IRa_start", typ, det, len(single) - lk[0]])
    circ = apply(single, ira, lk)
    closing_left, lname = circ, "IRa_end"
else:
    circ, lname = single, "scaffold_end"
# circle closure: the end of the sequence back to its start
lk, typ, det = end_link(circ, circ[:5000], lname, "scaffold_start")
if typ == "gap":
    circ = circ + lk[1]
    joins.append([lname, "scaffold_start", "gap", det, len(circ) - len(lk[1])])
else:
    tl, mid, tr = lk
    circ = circ[:len(circ) - tl] + mid
    circ = circ[tr:]                           # the start already holds the rest
    joins.append([lname, "scaffold_start", typ, det, len(circ) - len(mid)])

finish(circ, joins, info)
