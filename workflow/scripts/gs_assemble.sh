#!/bin/bash
# Recruit plastid reads, assemble them twice with SPAdes, keep plastid graph segments,
# add seed contigs not already covered, then extend all contig ends from soft-clipped reads.
#
# usage: gs_assemble.sh outdir R1 R2 SE bait.fa seeds.fa threads mem_gb kmers ext_rounds ext_mindepth min_seg min_depth_fraction
# tools come from the environment: MINIMAP2 SPADES SAMTOOLS SEQKIT PY SCRIPTS
set -euo pipefail
trap 'echo "gs_assemble.sh stopped at line $LINENO: $BASH_COMMAND" >&2' ERR
OUT=$1; R1=$2; R2=$3; SE=$4; BAIT=$5; SEEDS=$6; T=$7; MEM=$8; KMERS=$9; ROUNDS=${10}; MIND=${11}; MINSEG=${12}; MINDF=${13:-0.25}
mkdir -p "$OUT"; cd "$OUT"
log(){ echo "[$(date +%T)] $*"; }
HAVE_SE=0; if [ -s "$SE" ] && [ "$(gzip -cd "$SE" | head -c 1 | wc -c)" -gt 0 ]; then HAVE_SE=1; fi

# SPAdes k-mers must fit the reads. Degraded DNA gives short reads after trimming and merging, so the
# largest k is held below 0.9 of the median read length (pairs and merged or unpaired reads together).
RL=$( { (gzip -cd "$R1" 2>/dev/null | head -40000) || true; [ $HAVE_SE = 1 ] && { (gzip -cd "$SE" | head -40000) || true; }; } \
      | awk 'NR%4==2{print length($0)}' | sort -n | awk '{v[NR]=$1} END{print NR ? v[int((NR+1)/2)] : 0}')
K=$(echo "$KMERS" | tr ',' '\n' | awk -v m="$RL" '$1 < 0.9*m' | paste -sd, -)
[ -n "$K" ] || K=21
log "median read length $RL bp, SPAdes k-mers $K"

# read IDs as minimap2 reports them: the first word, without an old-style /1 or /2 suffix
IDRX='^(\S+?)(?:/[12])?(?:\s|$)'
recruit(){ ref=$1; o=$2
  $MINIMAP2 -t $T -ax sr "$ref" "$R1" "$R2" 2>/dev/null | $SAMTOOLS view -F 0x904 - | cut -f1 | sed -E 's,/[12]$,,' | sort -u > $o.pe.ids
  $SEQKIT grep -j $T --id-regexp "$IDRX" -f $o.pe.ids "$R1" -o $o.1.fq.gz 2>/dev/null
  $SEQKIT grep -j $T --id-regexp "$IDRX" -f $o.pe.ids "$R2" -o $o.2.fq.gz 2>/dev/null
  if [ $HAVE_SE = 1 ]; then
    $MINIMAP2 -t $T -ax sr "$ref" "$SE" 2>/dev/null | $SAMTOOLS view -F 0x904 - | cut -f1 | sed -E 's,/[12]$,,' | sort -u > $o.se.ids
    $SEQKIT grep -j $T --id-regexp "$IDRX" -f $o.se.ids "$SE" -o $o.se.fq.gz 2>/dev/null
  else : > $o.se.ids; fi
  log "$o: recruited $(wc -l < $o.pe.ids) pairs and $(wc -l < $o.se.ids) unpaired reads"; }

spades(){ o=$1; r=$2
  # short herbarium inserts are mostly merged by fastp, so pairs can be few: pairs are used when there
  # are 50 or more, and merged or unpaired reads whenever there are any
  local npe nse LIBS=""
  npe=$(wc -l < $r.pe.ids); nse=$(wc -l < $r.se.ids)
  [ "$npe" -ge 50 ] && LIBS="-1 $r.1.fq.gz -2 $r.2.fq.gz"
  [ "$nse" -gt 0 ] && LIBS="$LIBS -s $r.se.fq.gz"
  if [ $((npe + nse)) -lt 50 ] || [ -z "$LIBS" ]; then log "$o: too few reads for SPAdes"; return 1; fi
  $SPADES --isolate -t $T -m $MEM -k $K $LIBS -o $o > $o.log 2>&1 \
    || { log "$o: SPAdes failed (see $OUT/$o.log)"; return 1; }
  [ -s $o/contigs.fasta ] || { log "$o: SPAdes produced no contigs"; return 1; }
  log "$o: $(grep -c '>' $o/contigs.fasta) contigs, $(grep -v '>' $o/contigs.fasta | tr -d '\n' | wc -c) bp"; }

: > segments.fa
recruit "$BAIT" rc1
if spades sp1 rc1; then
  $SEQKIT seq -m 200 sp1/contigs.fasta > bait2.fa 2>/dev/null
  cat "$SEEDS" >> bait2.fa
  recruit bait2.fa rc2
  if spades sp2 rc2; then
    G=sp2/assembly_graph_with_scaffolds.gfa
    awk '$1=="S"{dp=0; for(i=4;i<=NF;i++) if($i~/^DP:f:/) dp=substr($i,6); print ">"$2"_dp"sprintf("%.1f",dp)"\n"$3}' $G > seg_all.fa
    $MINIMAP2 -x asm20 "$BAIT" seg_all.fa 2>/dev/null | awk '$11>=300{print $1}' | sort -u > seg_pt.ids
    $SEQKIT grep -f seg_pt.ids seg_all.fa 2>/dev/null | $SEQKIT seq -m $MINSEG 2>/dev/null | sed 's/^>/>s/' > seg_pt.fa || true
    # drop low-depth segments (nuclear or mitochondrial plastid-like copies): below MINDF x the
    # length-weighted median depth of the plastid segments of 1 kb or more
    $PY -I $SCRIPTS/gs_depthfilter.py seg_pt.fa $MINDF > segments.fa 2> depthfilter.log
    log "plastid graph segments: $(grep -c '>' segments.fa || true) kept, $(grep -c 'dropped' depthfilter.log || true) dropped for low depth ($(head -1 depthfilter.log)); links in graph: $(grep -c '^L' $G || true)"
  fi
fi

# seed contigs (GetOrganelle, HybPiper) that the SPAdes segments do not already cover
if [ -s "$SEEDS" ]; then
  if [ -s segments.fa ]; then
    $MINIMAP2 -x asm10 segments.fa "$SEEDS" 2>/dev/null > seeds_vs_seg.paf || true
    $PY -I $SCRIPTS/gs_uncovered.py "$SEEDS" seeds_vs_seg.paf 0.5 > seeds_new.fa
  else
    cp "$SEEDS" seeds_new.fa
  fi
  log "seed contigs added: $(grep -c '>' seeds_new.fa || true)"
  cat segments.fa seeds_new.fa > ext_it0.fa
else
  cp segments.fa ext_it0.fa
fi
if [ ! -s ext_it0.fa ]; then log "no plastid contigs for this sample"; : > extended.fa; exit 0; fi

for i in $(seq 1 $ROUNDS); do p=$((i-1))
  $MINIMAP2 -t $T -ax sr ext_it$p.fa "$R1" "$R2" 2>/dev/null | $SAMTOOLS view -b -F 0x904 -o it$p.pe.bam -
  if [ $HAVE_SE = 1 ]; then
    $MINIMAP2 -t $T -ax sr ext_it$p.fa "$SE" 2>/dev/null | $SAMTOOLS view -b -F 0x904 -o it$p.se.bam -
    $SAMTOOLS cat -o it$p.bam it$p.pe.bam it$p.se.bam
  else mv it$p.pe.bam it$p.bam; fi
  $PY -I $SCRIPTS/gs_extend.py ext_it$p.fa it$p.bam ext_it$i.fa ext_rep$i.tsv $MIND
  rm -f it$p.pe.bam it$p.se.bam it$p.bam
  log "extension round $i: $(awk '{split($2,a,"+");split($4,b,"+");s+=a[2]+b[2]} END{print s+0}' ext_rep$i.tsv) bp added"
done
cp ext_it$ROUNDS.fa extended.fa
rm -rf sp1/K* sp2/K* sp1/misc sp2/misc sp1/tmp sp2/tmp rc1.*.fq.gz
log "done: $(grep -c '>' extended.fa) contigs, $(grep -v '>' extended.fa | tr -d '\n' | wc -c) bp"
