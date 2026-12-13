#!/bin/bash
#SBATCH --job-name=gapsealer
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=YOUR_PARTITION
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --output=logs/gapsealer_%j.out
#
# GapSealer on any Slurm cluster, inside one allocation (the simplest and most efficient way for
# tens of samples): Snakemake packs the per-sample steps onto the cores of this job.
#
#   sbatch run_gapsealer_slurm.sh                 uses ./config.yaml
#   sbatch run_gapsealer_slurm.sh -c other.yaml   another config; any further option goes to gapsealer run
#
# Edit the #SBATCH lines for your site. GapSealer is found through GAPSEALER_HOME or on PATH, and its
# tools through the conda environment named below (or tool_bin in config.yaml).
set -euo pipefail
ENV_NAME=${GAPSEALER_ENV:-gapsealer}
if command -v conda >/dev/null 2>&1; then
    eval "$(conda shell.bash hook)"; conda activate "$ENV_NAME"
elif command -v micromamba >/dev/null 2>&1; then
    eval "$(micromamba shell hook -s bash)"; micromamba activate "$ENV_NAME"
fi
GS=${GAPSEALER_HOME:-$(dirname "$(readlink -f "$(command -v gapsealer)")")}
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs
"$GS/gapsealer" run -j "${SLURM_CPUS_PER_TASK:-8}" "$@"
