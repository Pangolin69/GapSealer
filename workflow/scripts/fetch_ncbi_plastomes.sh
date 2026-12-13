#!/bin/bash
# Download complete plastomes of a taxon from NCBI as GenBank files, for GapSealer's
# reference_choice: plastomes: setting. Uses NCBI E-utilities with curl; run it on a login node.
#
#   bash fetch_ncbi_plastomes.sh                                  Solanaceae, all GenBank records
#   bash fetch_ncbi_plastomes.sh Solanaceae ../NCBI_Solanaceae    taxon and output folder
#   REFSEQ=1 bash fetch_ncbi_plastomes.sh                         RefSeq only (about one per species)
#   COUNT_ONLY=1 bash fetch_ncbi_plastomes.sh                     just print how many records match
#   NCBI_API_KEY=xxxx bash fetch_ncbi_plastomes.sh                faster with an NCBI API key
#
# Records: <taxon>[Organism], chloroplast or plastid, "complete genome" in the title, 100 to 250 kb.
# Written in batches of 200 records per file; a batch already downloaded is skipped on a rerun.
set -euo pipefail
TAXON=${1:-Solanaceae}
OUT=${2:-../NCBI_${TAXON}}
E=https://eutils.ncbi.nlm.nih.gov/entrez/eutils
KEYARG=${NCBI_API_KEY:+&api_key=$NCBI_API_KEY}
TERM="${TAXON}[Organism] AND (chloroplast[filter] OR plastid[filter]) AND \"complete genome\"[Title] AND 100000:250000[SLEN]"
[ "${REFSEQ:-0}" = 1 ] && TERM="$TERM AND srcdb_refseq[PROP]"
echo "query: $TERM"

R=$(curl -sS -G "$E/esearch.fcgi" --data-urlencode "db=nuccore" --data-urlencode "term=$TERM" \
        --data-urlencode "usehistory=y" --data-urlencode "retmax=0" ${NCBI_API_KEY:+--data-urlencode "api_key=$NCBI_API_KEY"})
COUNT=$(echo "$R" | grep -o '<Count>[0-9]*' | head -1 | cut -d'>' -f2)
WEBENV=$(echo "$R" | grep -o '<WebEnv>[^<]*' | head -1 | cut -d'>' -f2)
QKEY=$(echo "$R" | grep -o '<QueryKey>[^<]*' | head -1 | cut -d'>' -f2)
if [ -z "$COUNT" ]; then echo "NCBI did not answer as expected:"; echo "$R" | head -20; exit 1; fi
echo "$COUNT records match"
[ "${COUNT_ONLY:-0}" = 1 ] && exit 0
[ "$COUNT" -eq 0 ] && exit 0

mkdir -p "$OUT"
for ((s = 0; s < COUNT; s += 200)); do
    f="$OUT/${TAXON}_plastomes_$(printf %05d "$s").gb"
    if [ -s "$f" ] && [ "$(tail -c 3 "$f" | tr -d '\n')" = "//" ]; then
        echo "  $f already complete, skipped"; continue
    fi
    for try in 1 2 3; do
        curl -sS "$E/efetch.fcgi?db=nuccore&query_key=$QKEY&WebEnv=$WEBENV&retstart=$s&retmax=200&rettype=gb&retmode=text$KEYARG" \
            -o "$f" && [ "$(tail -c 3 "$f" | tr -d '\n')" = "//" ] && break
        echo "  retry $try for records $s.."; sleep 5
    done
    echo "  $f: $(grep -c '^LOCUS' "$f") records"
    sleep 1
done
echo "done: $(cat "$OUT"/*.gb | grep -c '^LOCUS') records, $(cat "$OUT"/*.gb | grep '^  ORGANISM' | sort -u | wc -l) species, in $OUT"
echo "set in config.yaml:  reference_choice:  plastomes: $OUT"
