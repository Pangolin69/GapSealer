"""Extend contig ends by the consensus of reads soft-clipped at each end.
usage: gs_extend.py contigs.fa reads.bam out.fa report.tsv [mindepth]
A base is added while at least mindepth reads cover it and 75% agree."""
import sys,pysam,collections
fa,bam,out,rep=sys.argv[1:5]; mind=int(sys.argv[5]) if len(sys.argv)>5 else 2
seqs={r.name:r.sequence.upper() for r in pysam.FastxFile(fa)}
ov={c:{'L':[], 'R':[]} for c in seqs}
b=pysam.AlignmentFile(bam)
for a in b.fetch(until_eof=True):
    if a.is_unmapped or a.is_secondary: continue
    c=a.reference_name; L=len(seqs[c]); q=a.query_sequence
    if q is None: continue
    cig=a.cigartuples; alen=a.query_alignment_length
    if alen<40: continue
    nm=a.get_tag('NM') if a.has_tag('NM') else 0
    if nm>0.04*alen+1: continue
    # right end
    if cig[-1][0]==4 and a.reference_end>=L-3 and cig[-1][1]>=10:
        oh=q[a.query_alignment_end:]
        # pad if alignment stopped short of end: take ref-consistent part
        skip=L-a.reference_end
        ov[c]['R'].append(oh[skip:])
    if cig[0][0]==4 and a.reference_start<=2 and cig[0][1]>=10:
        oh=q[:a.query_alignment_start]
        skip=a.reference_start
        oh=oh[:len(oh)-skip] if skip else oh
        ov[c]['L'].append(oh[::-1])   # store reversed: grows outward
def cons(lst):
    s=[];depths=[]
    for i in range(max((len(x) for x in lst),default=0)):
        col=[x[i] for x in lst if len(x)>i]
        if len(col)<mind: break
        cnt=collections.Counter(col); base,n=cnt.most_common(1)[0]
        if n/len(col)<0.75 or base=='N': break
        s.append(base); depths.append(len(col))
    return ''.join(s),depths
o=open(out,'w'); r=open(rep,'w')
for c,s in seqs.items():
    R,dr=cons(ov[c]['R']); Lr,dl=cons(ov[c]['L']); Ls=Lr[::-1]
    r.write(f"{c}\tL+{len(Ls)}\t{min(dl) if dl else 0}\tR+{len(R)}\t{min(dr) if dr else 0}\tnL={len(ov[c]['L'])}\tnR={len(ov[c]['R'])}\n")
    o.write(f">{c}\n{Ls+s+R}\n")
