"""Choose the reference plastome for one sample from several candidates.

Candidates: the sample's nearest reference (from KASVIO or the sample sheet), the closed plastomes of
the same run (optional),
and any extra plastomes given in the config. The choice, in order:
  1. tree (optional): by default the candidate in the smallest clade shared with the sample (a
     sister before a cousin; rearrangements are inherited along the tree), ties by patristic
     distance; or patristic distance alone. Names are matched to tree tips by species, then by
     genus, allowing misspellings; a map file can name a sample's tip outright.
  2. Mash: the candidate whose k-mers the sample's reads contain at the highest identity
     (also breaks ties left by the tree, e.g. several candidates of one genus).
  3. the sample's own nearest reference when nothing else decides.
Writes the chosen FASTA, the top candidates in rank order (the next ones are tried when the
first has no detectable IR, and join the bait), a ranking table and a JSON record.
Standard library only (Mash is called if given)."""
import argparse
import difflib
import json
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g

QUALIFIERS = {"sp", "spp", "cf", "aff", "var", "subsp", "ssp", "f", "forma", "x", "nr", "hybrid", "s", "l", "str"}


# ------------------------------------------------------------------ names
def tokens(name):
    name = re.sub(r"\.(fa|fasta|fna|fas|gb|gbk)(\.gz)?$", "", name, flags=re.I)
    out = []
    for t in re.split(r"[^A-Za-z0-9]+", name):
        if not t or any(ch.isdigit() for ch in t):
            continue                       # sample codes: S34, PAFTOL123, 2019
        if len(t) > 1 and t.isupper():
            continue                       # herbarium and project codes: PAFTOL, BR, MO
        if t.lower() in QUALIFIERS:
            continue
        out.append(t.lower())
    return out


def parse_name(name, aliases):
    t = tokens(name)
    if not t:
        return None, None
    genus = aliases.get(t[0], t[0])
    epithet = t[1] if len(t) > 1 else None
    return genus, epithet


def lev(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        prev = cur
    return prev[-1]


def sim(a, b):
    if not a or not b:
        return 0.0
    return max(difflib.SequenceMatcher(None, a, b).ratio(), 1 - lev(a, b) / max(len(a), len(b)))


def match_name(name, tips, aliases, cutoff):
    """Tips matching a name, the level reached and the similarity:
    exact > species > genus > fuzzy genus (check) > none."""
    genus, epithet = parse_name(name, aliases)
    if genus is None:
        return [], "none", 0.0
    parsed = {t: parse_name(t, aliases) for t in tips}
    if epithet:
        exact = [t for t, (gg, ee) in parsed.items() if gg == genus and ee == epithet]
        if exact:
            return exact, "species", 1.0
        best = max(((sim(genus + " " + epithet, f"{gg} {ee}"), t) for t, (gg, ee) in parsed.items() if gg and ee),
                   default=(0, None))
        if best[0] >= max(cutoff, 0.9):
            return [best[1]], "species (spelling)", round(best[0], 3)
    genera = {}
    for t, (gg, _) in parsed.items():
        if gg:
            genera.setdefault(gg, []).append(t)
    if genus in genera:
        return genera[genus], "genus", 1.0
    ranked = sorted(((sim(genus, gg), gg) for gg in genera), reverse=True)
    if not ranked:
        return [], "none", 0.0
    s1, g1 = ranked[0]
    s2 = ranked[1][0] if len(ranked) > 1 else 0.0
    if s1 >= cutoff:
        return genera[g1], f"genus (spelling: {g1})", round(s1, 3)
    if s1 >= 0.65 and genus[:3] == g1[:3] and s1 - s2 >= 0.1:
        return genera[g1], f"genus (fuzzy, check: {g1})", round(s1, 3)
    return [], "none", round(s1, 3)


# ------------------------------------------------------------------ trees
def read_tree_text(path):
    txt = open(path, errors="replace").read()
    if txt.lstrip().upper().startswith("#NEXUS"):
        m = re.search(r"begin\s+trees\s*;(.*?)end\s*;", txt, flags=re.I | re.S)
        if not m:
            sys.exit(f"{path}: NEXUS file without a trees block")
        block = m.group(1)
        trans = {}
        tm = re.search(r"translate(.*?);", block, flags=re.I | re.S)
        if tm:
            for item in tm.group(1).split(","):
                parts = item.strip().split(None, 1)
                if len(parts) == 2:
                    trans[parts[0]] = parts[1].strip().strip("'\"")
        tr = re.search(r"tree\s+[^=]+=\s*(.*?;)", block[tm.end() if tm else 0:], flags=re.I | re.S)
        if not tr:
            sys.exit(f"{path}: no tree found in the NEXUS trees block")
        return tr.group(1), trans
    first = txt.find("(")
    end = txt.find(";", first)
    if first < 0:
        sys.exit(f"{path}: no Newick tree found")
    return txt[first:end + 1 if end > 0 else len(txt)], {}


def parse_newick(s, trans):
    """Returns (parent, length, label) dicts over integer node ids; tips have labels."""
    s = re.sub(r"\[[^\]]*\]", "", s).strip().rstrip(";")
    parent, length, label, children = {}, {}, {}, {0: []}
    stack, cur, nid, i = [], 0, 0, 0
    lengths_seen = False

    def read_label(i):
        if i < len(s) and s[i] in "'\"":
            q = s[i]
            j = s.index(q, i + 1)
            return s[i + 1:j], j + 1
        j = i
        while j < len(s) and s[j] not in ",():;":
            j += 1
        return s[i:j].strip(), j

    while i < len(s):
        c = s[i]
        if c == "(":                    # a new internal node and its first child
            nid += 1
            inner = nid
            parent[inner], children[inner] = cur, []
            children[cur].append(inner)
            stack.append(inner)
            nid += 1
            parent[nid], children[nid] = inner, []
            children[inner].append(nid)
            cur = nid
            i += 1
        elif c == ",":                  # the next child of the open internal node
            up = stack[-1]
            nid += 1
            parent[nid], children[nid] = up, []
            children[up].append(nid)
            cur = nid
            i += 1
        elif c == ")":
            cur = stack.pop()
            i += 1
        elif c == ":":
            j = i + 1
            while j < len(s) and s[j] not in ",();":
                j += 1
            try:
                length[cur] = float(s[i + 1:j])
                lengths_seen = True
            except ValueError:
                pass
            i = j
        else:
            lab, i = read_label(i)
            if lab:
                label[cur] = lab
    tips = {n: trans.get(label[n], label[n]).replace("_", " ") for n in children if not children[n] and n in label}
    if not lengths_seen:
        length = {n: 1.0 for n in parent}
    return parent, length, tips, lengths_seen


def patristic(parent, length):
    depth, anc = {}, {}

    def dep(n):
        if n in depth:
            return depth[n]
        d = 0.0 if n not in parent else dep(parent[n]) + length.get(n, 0.0)
        depth[n] = d
        return d

    def ancestors(n):
        if n not in anc:
            a, x = [], n
            while x in parent:
                a.append(x)
                x = parent[x]
            a.append(x)
            anc[n] = a
        return anc[n]

    def dist(a, b):
        """(edges from a up to the common ancestor, patristic distance)"""
        aa = ancestors(a)
        sa = {x: k for k, x in enumerate(aa)}
        lca = next(x for x in ancestors(b) if x in sa)
        return sa[lca], dep(a) + dep(b) - 2 * dep(lca)
    return dist


# ------------------------------------------------------------------ main
ap = argparse.ArgumentParser()
ap.add_argument("--sample", required=True)
ap.add_argument("--nearest", nargs="*", default=[])
ap.add_argument("--candidates", default="", help="FASTA of shared candidate plastomes")
ap.add_argument("--tree", default="")
ap.add_argument("--name-match", type=float, default=0.8)
ap.add_argument("--aliases", default="{}", help="JSON map misspelled or old genus -> genus")
ap.add_argument("--reads", nargs="*", default=[])
ap.add_argument("--mash", default="")
ap.add_argument("--metric", default="clade", choices=["clade", "patristic"])
ap.add_argument("--map", default="", help="TSV: name (sample or candidate) <tab> tree tip label")
ap.add_argument("--ranked-n", type=int, default=5)
ap.add_argument("--threads", type=int, default=2)
ap.add_argument("--outdir", required=True)
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
aliases = {k.lower(): v.lower() for k, v in json.loads(a.aliases).items()}

cands = {}                                       # id -> (name used for matching, source, sequence)
for p in a.nearest:
    if p and os.path.exists(p) and os.path.getsize(p):
        n, sq = max(g.read_fasta(p).items(), key=lambda kv: len(kv[1]))
        cands["nearest"] = (n, "nearest reference (input)", sq)
        break
own = set(tokens(a.sample))
for n, sq in g.read_fasta(a.candidates).items():
    src, _, nm = n.partition("|")
    if src == "prior" and nm == a.sample:
        continue                                 # never the sample's own plastome
    cands[n] = (nm, "closed plastome of this run" if src == "prior" else "extra reference", sq)
rows = {cid: {"candidate": cid, "name": nm, "source": src, "length": len(sq)} for cid, (nm, src, sq) in cands.items()}
decision = {"sample": a.sample, "candidates": len(cands)}

# tree distances
if a.tree and os.path.exists(a.tree) and cands:
    text, trans = read_tree_text(a.tree)
    parent, length, tips, has_len = parse_newick(text, trans)
    dist = patristic(parent, length)
    tipnames = list(tips.values())
    byname = {}
    for n, t in tips.items():
        byname.setdefault(t, []).append(n)
    tmap = {}
    if a.map and os.path.exists(a.map):
        for line in open(a.map):
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] and not f[0].startswith("#"):
                tmap[f[0].strip()] = f[1].strip().replace("_", " ")

    def find(name):
        if name in tmap and tmap[name] in byname:
            return [tmap[name]], "map file", 1.0
        return match_name(name, tipnames, aliases, a.name_match)

    s_tips, s_level, s_sim = find(a.sample)
    decision.update(tree=os.path.basename(a.tree), tree_tips=len(tips), branch_lengths=has_len,
                    sample_match=s_level, sample_match_similarity=s_sim, sample_tips=s_tips[:5])
    s_nodes = [n for t in s_tips for n in byname[t]]
    for cid, (nm, src, sq) in cands.items():
        c_tips, c_level, c_sim = find(nm)
        rows[cid].update(tree_match=c_level, tree_match_similarity=c_sim)
        c_nodes = [n for t in c_tips for n in byname[t]]
        if s_nodes and c_nodes:
            up, d_ = min(dist(x, y) for x in s_nodes for y in c_nodes)
            rows[cid]["tree_clade_steps"] = up
            rows[cid]["tree_distance"] = round(d_, 6)

# Mash screen of the sample's reads against every candidate
if a.mash and cands and a.reads:
    fa = os.path.join(a.outdir, "candidates_for_mash.fa")
    g.write_fasta(fa, {cid: sq for cid, (nm, src, sq) in cands.items()})
    msh = os.path.join(a.outdir, "candidates")
    r = subprocess.run(f"{a.mash} sketch -i -k 21 -s 5000 -o {msh} {fa}", shell=True, capture_output=True, text=True)
    if r.returncode == 0:
        reads = " ".join(x for x in a.reads if os.path.exists(x) and os.path.getsize(x))
        out = subprocess.run(f"{a.mash} screen -p {a.threads} {msh}.msh {reads}", shell=True, capture_output=True,
                             text=True).stdout
        for line in out.splitlines():
            f = line.split("\t")
            if len(f) >= 5 and f[4] in rows:
                rows[f[4]]["mash_identity"] = float(f[0])
                rows[f[4]]["mash_shared_hashes"] = f[1]
        decision["mash"] = "used"
    else:
        decision["mash"] = f"failed: {r.stderr.strip()[:200]}"
    for f_ in (fa, msh + ".msh"):
        if os.path.exists(f_):
            os.remove(f_)


def key(r):
    td = r.get("tree_distance")
    clade = r.get("tree_clade_steps", 0) if a.metric == "clade" else 0
    return (0 if td is not None else 1, clade, td if td is not None else 0.0, -r.get("mash_identity", -1.0),
            0 if r["source"] == "closed plastome of this run" else 1)


ranked = sorted(rows.values(), key=key)
if not ranked:
    decision.update(chosen=None, reason="no candidate; the fallback reference will be used")
    open(os.path.join(a.outdir, "chosen_reference.fasta"), "w").close()
    open(os.path.join(a.outdir, "ranked_candidates.fa"), "w").close()
else:
    best = ranked[0]
    if best.get("tree_distance") is not None:
        tied = [r for r in ranked if r.get("tree_distance") == best["tree_distance"]
                and r.get("tree_clade_steps") == best.get("tree_clade_steps")]
        reason = (f"smallest shared clade ({best['tree_clade_steps']} steps up), " if a.metric == "clade" else "") + \
            f"tree distance {best['tree_distance']}" + (
            f" (tie of {len(tied)} broken by Mash identity)" if len(tied) > 1 and "mash_identity" in best else "")
        method = "tree"
    elif "mash_identity" in best:
        reason, method = f"Mash identity {best['mash_identity']:.4f} to the sample's reads", "mash"
    else:
        reason, method = "nearest reference given as input (nothing else to decide by)", "input_nearest"
    nm, src, sq = cands[best["candidate"]]
    g.write_fasta(os.path.join(a.outdir, "chosen_reference.fasta"), {best["candidate"].replace("|", "__"): sq})
    g.write_fasta(os.path.join(a.outdir, "ranked_candidates.fa"),
                  {f"{i + 1}__{r['candidate'].replace('|', '__')}": cands[r["candidate"]][2]
                   for i, r in enumerate(ranked[:a.ranked_n])})
    decision.update(chosen=best["candidate"], chosen_name=nm, chosen_source=src, method=method, reason=reason)
cols = ["rank", "candidate", "name", "source", "length", "tree_match", "tree_match_similarity", "tree_clade_steps",
        "tree_distance",
        "mash_identity", "mash_shared_hashes"]
with open(os.path.join(a.outdir, "reference_ranking.tsv"), "w") as o:
    o.write("\t".join(cols) + "\n")
    for i, r in enumerate(ranked, 1):
        r["rank"] = i
        o.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
json.dump(decision, open(os.path.join(a.outdir, "reference_choice.json"), "w"), indent=1)
print(json.dumps(decision))
