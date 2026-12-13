#!/bin/bash
# GapSealer test cases: run GapSealer on simulated samples and compare the plastomes with the truth.
#
#   gapsealer test              both cases          gapsealer test case1    one case
#   GAPSEALER_TEST_CORES=8 gapsealer test           more cores (default 2)
#   gapsealer test --simulate   regenerate the reads from tests/simulate/simulate_case.py first
#
# Each case runs in tests/work/<case>/ (deleted and rebuilt at every test). About 1 minute per
# case on two cores and 6 GB of memory.
set -euo pipefail
T=$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)
GS=$(dirname "$T")
CORES=${GAPSEALER_TEST_CORES:-2}
SIM=0; WHICH=()
for a in "$@"; do case $a in --simulate) SIM=1 ;; case1|case2) WHICH+=("$a") ;; all) ;; *) echo "unknown: $a"; exit 1 ;; esac; done
[ ${#WHICH[@]} -eq 0 ] && WHICH=(case1 case2)
declare -A DIR=([case1]=case1_herbarium_skim [case2]=case2_rearranged)
declare -A SAMPLE=([case1]=Herbarium_skim [case2]=Rearranged_skim)
TB=$(awk '/^tool_bin:/ {gsub(/"/, "", $2); print $2}' "$T/case1_herbarium_skim/config.yaml")
[ -n "$TB" ] && export PATH="$TB:$PATH"
status=0
for c in "${WHICH[@]}"; do
    d=$T/${DIR[$c]}; s=${SAMPLE[$c]}; w=$T/work/${DIR[$c]}
    echo "== $c (${DIR[$c]})"
    if [ $SIM = 1 ]; then
        tmp=$(mktemp -d); python3 "$T/simulate/simulate_case.py" "$c" "$tmp" > /dev/null
        cp -r "$tmp"/reads "$tmp"/refs "$tmp"/truth "$tmp"/samples.tsv "$d"/; rm -rf "$tmp"
    fi
    rm -rf "$w"; mkdir -p "$w"
    for x in reads refs truth samples.tsv config.yaml; do ln -s "$d/$x" "$w/$x"; done
    ( cd "$w" && GAPSEALER_COLOR=0 "$GS/gapsealer" run -j "$CORES" > run.log 2>&1 ) || { echo "  GapSealer failed, see $w/run.log"; status=1; continue; }
    R=$w/GapSealer_Results
    python3 "$T/evaluate.py" "$R/final/${s}_GapSealer.fasta" "$d/truth/${s}_truth.fasta" "$d/truth/truth.json" \
        "$R/summary/GapSealer_summary.tsv" "$w/evaluation.json" > /dev/null
    if python3 "$T/check_expected.py" "$w/evaluation.json" "$d/expected/expected.json" "$R/summary/GapSealer_summary.tsv"; then
        echo "  PASSED"
    else
        echo "  FAILED (details in $w/evaluation.json)"; status=1
    fi
done
exit $status
