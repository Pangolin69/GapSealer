#!/bin/bash
#SBATCH --job-name=gapsealer
#SBATCH --account=project_2010900
#SBATCH --partition=small
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --output=logs/gapsealer_%j.out
#
# GapSealer on CSC Roihu, inside one allocation: Snakemake runs every step on the cores of this job
# and runs samples side by side (with 8 threads per step and 32 cores, four samples at a time).
#
#   sbatch run_gapsealer_roihu.sh                         uses ./config.yaml
#   sbatch run_gapsealer_roihu.sh -c config_kasvio.yaml   another config
#   sbatch run_gapsealer_roihu.sh -n                      dry run; any other option goes to Snakemake
#
# Submit from your run folder (where config.yaml and, in sheet mode, samples.tsv are).
# Follow the run with:   gapsealer status -w   (login node), or   tail -f logs/gapsealer_<jobid>.out
#
# Sizing: the request above is a starting point. After the first run, check what the job used with
#   seff <jobid>
# and lower --cpus-per-task, --mem and --time to that use plus a margin, so CSC job efficiency stays high.
set -euo pipefail
module load snakemake/9.14.0
GS=${GAPSEALER_HOME:-$(cd "$(dirname "$(readlink -f "$0")")/../.." 2>/dev/null && pwd)}
# sbatch copies the script to a spool folder, so GAPSEALER_HOME (or gapsealer on PATH) tells it where GapSealer is
if [ ! -x "$GS/gapsealer" ]; then GS=$(dirname "$(readlink -f "$(command -v gapsealer)")"); fi
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs
"$GS/gapsealer" run -j "${SLURM_CPUS_PER_TASK:-8}" "$@"
