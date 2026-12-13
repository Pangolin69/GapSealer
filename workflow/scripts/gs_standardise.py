"""Rotate and orient a circular plastome (LSC, IRb, SSC, IRa; ndhF next to IRb; rbcL on the plus strand).
usage: gs_standardise.py in.fasta out.fasta regions.json blastn tblastn proteins.fa"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gs_lib as g

inp, out, regf, blastn, tblastn, prot = sys.argv[1:7]
seqs = g.read_fasta(inp)
if not seqs:
    sys.exit("empty scaffold")
name, seq = next(iter(seqs.items()))
tmp = os.path.join(os.path.dirname(os.path.abspath(out)), "tmp_std")
std, reg, note = g.standardise(seq, tmp, blastn, tblastn, prot)
if reg is None:
    std = seq
g.write_fasta(out, {name: std})
json.dump({"IRb": reg["IRb"], "IRa": reg["IRa"], "LSC": reg["LSC"], "SSC": reg["SSC"], "note": note} if reg
          else {"note": note}, open(regf, "w"), indent=1)
print(name, len(std), reg, note)
