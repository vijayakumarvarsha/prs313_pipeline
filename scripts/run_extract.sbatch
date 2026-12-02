#!/bin/bash -l
# SLURM array job: run extract_chr.sh once per chromosome (1-22; chrX is not part of the
# PRS313 scoring positions, so it is not included in this array -- all PRS313 weighted
# positions are autosomal).
#
# Parameterize per run with --export, do not hardcode a cohort's paths into this file:
#   sbatch --array=1-22 \
#     --export=ALL,BASE=/path/to/prs313_pipeline,DIR=/path/to/cohort_dir \
#     scripts/run_extract.sbatch
#
# To also extract the 17 LD-proxy surrogate positions (optional; requires your own
# surrogate lookup file to have already been built into reference/PRS313_ranges_with_surrogates.txt
# via build_weights_and_ranges.R --lookup ...), add WITH_SURROGATES=true to --export:
#   sbatch --array=1-22 \
#     --export=ALL,BASE=...,DIR=...,WITH_SURROGATES=true \
#     scripts/run_extract.sbatch
#
# Test ONE chromosome first:
#   sbatch --array=1 --export=ALL,BASE=...,DIR=... scripts/run_extract.sbatch
#   cat run_extract_<jobid>_1.out
# Then run the rest:
#   sbatch --array=2-22 --export=ALL,BASE=...,DIR=... scripts/run_extract.sbatch
#
# SLURM size tiers (starting points -- refine after the first real GLACIER run, which is
# the first time this pipeline will see a >500-sample cohort end to end):
#   small  (<=100 samples):  --mem=8G  --time=00:15:00
#   medium (<=500 samples):  --mem=16G --time=00:30:00
#   large  (>500 samples, i.e. full ICICLE/GLACIER): --mem=16G --time=01:00:00
# The defaults below are the "large" tier; pass --mem=/--time= overrides on the sbatch
# command line for smaller cohorts rather than editing this file.

#SBATCH --job-name=prs313_extract
#SBATCH --partition=cpu
#SBATCH --array=1-22
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=run_extract_%A_%a.out
#SBATCH --error=run_extract_%A_%a.err

set -euo pipefail

BASE=${BASE:?set BASE (--export=ALL,BASE=...) to this pipeline HPC base directory}
DIR=${DIR:?set DIR (--export=ALL,DIR=...) to the Helmholtz download folder for this cohort}
WITH_SURROGATES=${WITH_SURROGATES:-false}
if [[ "$WITH_SURROGATES" == "true" ]]; then
  RANGES=${RANGES:-$BASE/reference/PRS313_ranges_with_surrogates.txt}
else
  RANGES=${RANGES:-$BASE/reference/PRS313_ranges_GRCh38.txt}
fi
ZIPPASS_FILE=${ZIPPASS_FILE:-$DIR/.helmholtz_zip_password}

CHR_LIST=(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22)
CHR=${CHR_LIST[$((SLURM_ARRAY_TASK_ID-1))]}

echo "job started: $(date), chr=$CHR, host=$(hostname)"

module load bcftools 2>&1
module load p7zip 2>&1

BASE="$BASE" DIR="$DIR" WITH_SURROGATES="$WITH_SURROGATES" RANGES="$RANGES" ZIPPASS_FILE="$ZIPPASS_FILE" \
  bash "$BASE/scripts/extract_chr.sh" "$CHR"
status=$?

echo "job finished: $(date) (exit code $status)"
exit $status
