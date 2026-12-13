#!/bin/bash
# GapSealer on CSC Roihu: one-off installation on a login node.
#
#   bash platforms/csc_roihu/install_roihu.sh project_2010900
#
# Builds one Tykky (containerised conda) environment with every tool GapSealer calls, under
# /projappl/<project>/gapsealer_env, and prints the tool_bin line for config.yaml. Snakemake itself
# comes from CSC's module (loaded by run_gapsealer_roihu.sh), so it is not in this environment.
set -euo pipefail
PROJECT=${1:?give your CSC project, e.g. project_2010900}
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ENV=/projappl/$PROJECT/gapsealer_env
module purge
module load tykky
# Tykky refuses to build while another Tykky environment (KASVIO's, for example) is on PATH
export PATH=$(echo "$PATH" | tr ':' '\n' | grep -v '^/projappl/' | paste -sd: -)
conda-containerize new --mamba --prefix "$ENV" "$HERE/gapsealer_tykky.yml"
"$ENV/bin/python3" -c "import pysam, numpy; print('pysam', pysam.__version__, 'numpy', numpy.__version__)"
for t in fastp minimap2 spades.py samtools seqkit bwa blastn tblastn mash; do
    printf '%-10s ' "$t"; [ -x "$ENV/bin/$t" ] && echo ok || echo MISSING
done
echo
echo "Set in your config.yaml:   tool_bin: $ENV/bin"
