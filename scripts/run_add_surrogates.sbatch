#!/bin/bash -l
# SLURM batch job: run add_surrogates.sh (dynamic surrogate intersection + rescore)
# non-interactively, after run_score.sbatch has completed and produced
# $DIR/extracted/unmatched_weights.csv + $DIR/extracted/resolved.vcf.gz.
#
# This step is OPTIONAL and requires your own surrogate lookup file (LOOKUP) -- see
# "Optional: LD-Proxy Surrogates" in README.md. No default path is assumed.
#
# Parameterize per run with --export, do not hardcode a cohort's paths into this file:
#   sbatch --export=ALL,BASE=/path/to/prs313_pipeline,DIR=/path/to/cohort_dir,LOOKUP=/path/to/your_lookup.tsv \
#     --partition=interruptible_cpu scripts/run_add_surrogates.sbatch
#
# SLURM size tiers (starting points -- refine after the first real GLACIER run):
#   small  (<=100 samples):  --mem=8G  --time=00:15:00
#   medium (<=500 samples):  --mem=16G --time=00:30:00
#   large  (>500 samples, i.e. full ICICLE/GLACIER): --mem=16G --time=01:00:00
# The defaults below are the "large" tier.

#SBATCH --job-name=prs313_add_surrogates
#SBATCH --partition=interruptible_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=run_add_surrogates_%j.out
#SBATCH --error=run_add_surrogates_%j.err

set -euo pipefail

BASE=${BASE:?set BASE (--export=ALL,BASE=...) to this pipeline HPC base directory}
DIR=${DIR:?set DIR (--export=ALL,DIR=...) to the cohort working directory}
LOOKUP=${LOOKUP:?set LOOKUP (--export=ALL,LOOKUP=...) to the path of your surrogate lookup file}
WEIGHTS_SURR=${WEIGHTS_SURR:-$BASE/reference/PRS313_weights_with_surrogates.csv}

echo "job started: $(date), host=$(hostname)"

module load bcftools
module load plink2
command -v Rscript >/dev/null 2>&1 || module load r

BASE="$BASE" DIR="$DIR" LOOKUP="$LOOKUP" WEIGHTS_SURR="$WEIGHTS_SURR" \
  bash "$BASE/scripts/add_surrogates.sh"
status=$?

echo "job finished: $(date) (exit code $status)"
exit $status
