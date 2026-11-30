#!/bin/bash -l
# SLURM batch job: run score_self_imputed.sh (concat + resolve + plink2 --score)
# non-interactively, after run_extract.sbatch has finished all 22 chromosomes.
#
# Parameterize per run with --export, do not hardcode a cohort's paths into this file:
#   sbatch --export=ALL,BASE=/scratch/users/k26145364/varsha_analysis,DIR=/scratch/users/k26145364/varsha_analysis/self_imputed_joe_full \
#     --partition=interruptible_cpu scripts/run_score.sbatch
#
# SLURM size tiers (starting points -- refine after the first real GLACIER run):
#   small  (<=100 samples):  --mem=8G  --time=00:15:00
#   medium (<=500 samples):  --mem=16G --time=00:30:00
#   large  (>500 samples, i.e. full ICICLE/GLACIER): --mem=16G --time=01:00:00
# The defaults below are the "large" tier.

#SBATCH --job-name=prs313_score
#SBATCH --partition=interruptible_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=run_score_%j.out
#SBATCH --error=run_score_%j.err

set -euo pipefail

BASE=${BASE:?set BASE (--export=ALL,BASE=...) to this pipeline HPC base directory}
DIR=${DIR:?set DIR (--export=ALL,DIR=...) to the cohort working directory}
WEIGHTS=${WEIGHTS:-$BASE/reference/PRS313_weights_GRCh38.csv}

echo "job started: $(date), host=$(hostname)"

module load bcftools
module load plink2/2.00a5.10-gcc-13.2.0
command -v Rscript >/dev/null 2>&1 || module load r

BASE="$BASE" DIR="$DIR" WEIGHTS="$WEIGHTS" bash "$BASE/scripts/score_self_imputed.sh"
status=$?

echo "job finished: $(date) (exit code $status)"
exit $status
