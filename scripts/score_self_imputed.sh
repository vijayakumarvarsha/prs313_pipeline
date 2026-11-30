#!/usr/bin/env bash
# Concatenate the 22 per-chromosome extracts, resolve duplicate/ambiguous positions against
# the weights file, filter to the resolved set, and score with plink2.
# Run this interactively on a compute node (srun --pty bash, or an interactive session),
# AFTER run_extract.sbatch has finished all 22 chromosomes -- or via run_score.sbatch.
#
# module load bcftools
# module load plink2/2.00a5.10-gcc-13.2.0   (adjust version if needed)
#
# Settings (env vars):
#   BASE      this pipeline's base directory on HPC (default below; override per-run)
#   DIR       the cohort's working directory (same DIR used for run_extract.sbatch) --
#             must contain DIR/extracted/extract_chr{1..22}.vcf.gz
#   WEIGHTS   PRS313 weights CSV. Defaults to this pipeline's own
#             reference/PRS313_weights_GRCh38.csv -- the PLAIN 313-position weights, not
#             the with_surrogates file. This is deliberate: PRS313_weights_with_surrogates.csv
#             carries an extra weight row for each of the 17 surrogate positions IN ADDITION
#             TO the original position it stands in for. If this primary pass scored against
#             the with_surrogates weights and a cohort happened to have genotype calls at
#             BOTH an original position and its surrogate, both would resolve and both would
#             get scored -- double-counting one biological signal. Surrogates must only be
#             added for positions confirmed missing here (see add_surrogates.sh), never
#             scored unconditionally alongside the position they're a backup for.
#
# Output (load-bearing for add_surrogates.sh):
#   $OUT/unmatched_weights.csv  -- positions genuinely missing (no usable genotype) for
#                                  THIS cohort's run. Produced by resolve_duplicate_variants.R.

set -euo pipefail
BASE=${BASE:-/scratch/users/k26145364/varsha_analysis}
DIR=${DIR:?set DIR to the cohort working directory}
WEIGHTS=${WEIGHTS:-$BASE/reference/PRS313_weights_GRCh38.csv}
OUT="$DIR/extracted"

command -v bcftools >/dev/null || { echo "STOP: module load bcftools first"; exit 1; }
command -v plink2   >/dev/null || { echo "STOP: module load plink2 first"; exit 1; }
command -v Rscript  >/dev/null || { echo "STOP: module load r first"; exit 1; }
[[ -r "$WEIGHTS" ]] || { echo "STOP: cannot read WEIGHTS $WEIGHTS"; exit 1; }

cd "$OUT"
missing=0
for c in $(seq 1 22); do
  [[ -s "extract_chr$c.vcf.gz" ]] || { echo "MISSING extract_chr$c.vcf.gz"; missing=1; }
done
[[ $missing -eq 0 ]] || { echo "STOP: not all 22 chromosomes extracted yet."; exit 1; }

echo "concatenating 22 chromosomes..."
bcftools concat -Oz -o all_313_positions.vcf.gz extract_chr{1..22}.vcf.gz
bcftools index -t all_313_positions.vcf.gz
echo "total raw records: $(bcftools view -H all_313_positions.vcf.gz | wc -l) (of the weighted positions in $WEIGHTS -- includes noise from indel padding windows)"

echo "resolving duplicate/ambiguous positions against the weights file..."
bcftools view -H all_313_positions.vcf.gz > all_313_positions.tsv
Rscript "$BASE/scripts/resolve_duplicate_variants.R" \
  --weights "$WEIGHTS" \
  --vcf-tsv all_313_positions.tsv \
  --keep-out keep_list.tsv \
  --unmatched-out unmatched_weights.csv \
  --ambiguous-out ambiguous_positions.csv

echo "filtering to the resolved one-record-per-position set..."
bcftools view -h all_313_positions.vcf.gz > resolved.vcf
awk -F'\t' 'NR==FNR{keep[$1":"$2":"$3":"$4]=1; next}
            ($1":"$2":"$4":"$5) in keep' keep_list.tsv \
  <(bcftools view -H all_313_positions.vcf.gz) >> resolved.vcf
bgzip -f resolved.vcf
bcftools index -t resolved.vcf.gz
echo "resolved records: $(bcftools view -H resolved.vcf.gz | wc -l) (should equal the 'kept' count above)"

echo "importing into plink2 (dosage-aware) ..."
plink2 --vcf resolved.vcf.gz dosage=DS \
       --set-all-var-ids '@:#' --new-id-max-allele-len 23 missing \
       --make-pgen --out all_313_positions

if [[ ! -f "$DIR/prs313_score_file.txt" ]]; then
  echo "building plink2 score file from weights..."
  bash "$BASE/scripts/make_plink_score_file.sh" "$WEIGHTS" > "$DIR/prs313_score_file.txt"
fi

echo "scoring..."
plink2 --pfile all_313_positions \
       --score "$DIR/prs313_score_file.txt" 1 2 3 header cols=+scoresums \
       --out prs313_self_imputed_scores

echo
echo "done. Per-person scores (SCORE1_SUM is the weighted sum):"
echo "  $OUT/prs313_self_imputed_scores.sscore"
echo "unmatched positions for this cohort (feeds add_surrogates.sh): $OUT/unmatched_weights.csv"
