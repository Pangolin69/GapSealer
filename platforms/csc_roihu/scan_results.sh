#!/bin/bash
# GapSealer, KASVIO mode: scan a KASVIO run and write the sample list GapSealer can run from.
#
#   bash scan_results.sh                          scans kasvio_results from ./config.yaml
#   bash scan_results.sh ../Results_2             scans another KASVIO run
#   bash scan_results.sh ../Results_2 my_list.txt writes to another file
#
# Run it in your GapSealer run folder. The list (gapsealer_list.txt by default) has one line per
# sample with KASVIO's status; lines without # are the samples GapSealer would run. Edit it, then set
#   sample_list:
#     use: true
# in config.yaml, and GapSealer runs exactly those samples. Needs only python3.
set -euo pipefail
HERE=$(cd "$(dirname "$(readlink -f "$0")")" && pwd)
VERSION=$(cat "$HERE/../../VERSION" 2>/dev/null || echo "?")
KAS=${1:-$(awk '/^kasvio_results:/ {print $2}' config.yaml)}
OUTF=${2:-$(grep -A3 -E '^sample_list:' config.yaml | awk '/^[[:space:]]+file:/ {print $2}')}
OUTF=${OUTF:-gapsealer_list.txt}
python3 "$HERE/../../workflow/scripts/gs_scan.py" "$KAS" "$OUTF" "$VERSION"
