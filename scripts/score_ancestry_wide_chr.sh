#!/usr/bin/env bash
# Score ONE chromosome of a Helmholtz-imputed dose VCF against a genome-wide PGS Catalog
# weight file (e.g. PGS005349 for Asian-ancestry-evaluated, PGS005379 for African-ancestry
# breast cancer risk). Unlike PRS313's targeted 313 positions, these scores have
# hundreds of thousands to millions of variants spread across the whole genome, so we score
# per chromosome against the FULL dose VCF (no position-range extraction) and sum across
# chromosomes afterwards with sum_ancestry_scores.R.
#
# Settings (env vars):
#   DIR            folder with chr_N.zip + results.md5 (the Helmholtz download)
#   SCORE_FILE     genome-wide weight file: ID(chr:pos) A1 WEIGHT, tab-sep, header row
#                  (e.g. asian_PGS005349_score_file.txt / black_PGS005379_score_file.txt)
#   ZIPPASS_FILE   file containing ONLY the zip password
#   OUT_PREFIX     prefix for this chromosome's .sscore output
#   SAMPLES        (optional) keep-list of just the ethnicity-matched samples (CA#####_CA#####,
#                  one per line, no header). Score only this ethnicity's people against this
#                  ethnicity's PRS -- don't waste compute (or risk confusion) scoring everyone
#                  against every PRS and discarding the irrelevant half downstream.

set -euo pipefail
umask 077

CHR=${1:?usage: score_ancestry_wide_chr.sh <chromosome number, e.g. 1>}
DIR=${DIR:?set DIR to the Helmholtz download folder}
SCORE_FILE=${SCORE_FILE:?set SCORE_FILE to the genome-wide weight file}
ZIPPASS_FILE=${ZIPPASS_FILE:?set ZIPPASS_FILE}
OUT_PREFIX=${OUT_PREFIX:?set OUT_PREFIX}
SAMPLES=${SAMPLES:-}
[[ -z "$SAMPLES" || -r "$SAMPLES" ]] || { echo "STOP: cannot read SAMPLES file $SAMPLES"; exit 1; }
# WORK is keyed by OUT_PREFIX's basename too, not just CHR -- two scorers (e.g. Asian PGS005349
# and Black PGS005379) sharing the same DIR and running concurrently for the same chromosome
# would otherwise collide on the same decrypted VCF / work files.
WORK="$DIR/work_wide_chr${CHR}_$(basename "$OUT_PREFIX")"

[[ -r "$DIR/chr_$CHR.zip" ]] || { echo "STOP: cannot read $DIR/chr_$CHR.zip"; exit 1; }
[[ -r "$SCORE_FILE" ]]       || { echo "STOP: cannot read $SCORE_FILE"; exit 1; }
[[ -r "$ZIPPASS_FILE" ]]     || { echo "STOP: cannot read $ZIPPASS_FILE"; exit 1; }
command -v 7z      >/dev/null || { echo "STOP: 7z not found. module load p7zip first"; exit 1; }
command -v bcftools>/dev/null || { echo "STOP: bcftools not found. module load bcftools first"; exit 1; }
command -v plink2  >/dev/null || { echo "STOP: plink2 not found. module load plink2 first"; exit 1; }

mkdir -p "$WORK"
cd "$WORK"
trap 'rm -rf "$WORK"' EXIT

PASS=$(cat "$ZIPPASS_FILE")

echo "chr$CHR: extracting dose VCF from zip..."
7z x -p"$PASS" -y "$DIR/chr_$CHR.zip" "chr$CHR.dose.vcf.gz" >/dev/null

echo "chr$CHR: renaming chr-prefixed contig to plain number (weight file IDs use plain chr:pos, same convention as extract_chr.sh)..."
bcftools index -ft "chr$CHR.dose.vcf.gz"
printf 'chr%s\t%s\n' "$CHR" "$CHR" > rename_map.txt
bcftools annotate --rename-chrs rename_map.txt "chr$CHR.dose.vcf.gz" -Oz -o "renamed_chr$CHR.vcf.gz"
mv "renamed_chr$CHR.vcf.gz" "chr$CHR.dose.vcf.gz"
rm -f "chr$CHR.dose.vcf.gz.tbi"  # stale index from before the rename -- re-index below against the renamed content

echo "chr$CHR: subsetting the weight file to this chromosome..."
awk -F'\t' -v chr="$CHR" 'NR==1 || $1 ~ "^"chr":"' "$SCORE_FILE" > chr_weights.txt
n_weights=$(($(wc -l < chr_weights.txt) - 1))
echo "chr$CHR: $n_weights weighted variants on this chromosome"
if [[ "$n_weights" -eq 0 ]]; then
  echo "chr$CHR: no weighted variants on this chromosome, skipping score (this chromosome contributes 0 to the total)"
  exit 0
fi

echo "chr$CHR: filtering the dose VCF down to just the weighted positions before import (same reasoning as extract_chr.sh -- scoring hundreds of thousands of positions out of tens of millions of imputed sites per chromosome shouldn't require importing all of them)..."
awk -F'\t' 'NR>1{split($1,a,":"); print a[1]"\t"a[2]}' chr_weights.txt | sort -k1,1 -k2,2n -u > positions.txt
bcftools index -ft "chr$CHR.dose.vcf.gz"
if [[ -n "$SAMPLES" ]]; then
  echo "chr$CHR: also subsetting to the $(wc -l < "$SAMPLES") ethnicity-matched samples in $SAMPLES..."
  bcftools view -R positions.txt -S "$SAMPLES" "chr$CHR.dose.vcf.gz" -Oz -o "raw_filtered_chr$CHR.vcf.gz"
else
  bcftools view -R positions.txt "chr$CHR.dose.vcf.gz" -Oz -o "raw_filtered_chr$CHR.vcf.gz"
fi

echo "chr$CHR: dropping any position with more than one VCF record (multi-allelic/indel representation at the same position -- --set-all-var-ids keys on position only, so these would otherwise collide into a duplicate ID and make plink2 refuse to score. Same policy as this project's PRS313 pipeline: stop and exclude rather than guess on a genuine tie)..."
bcftools query -f '%CHROM\t%POS\n' "raw_filtered_chr$CHR.vcf.gz" | sort | uniq -c | awk '$1>1{print $2"\t"$3}' > dup_positions.txt
n_dup=$(wc -l < dup_positions.txt)
if [[ "$n_dup" -gt 0 ]]; then
  echo "chr$CHR: $n_dup position(s) have multiple VCF records -- excluding from both the VCF and the weight file"
  bcftools view -T ^dup_positions.txt "raw_filtered_chr$CHR.vcf.gz" -Oz -o "filtered_chr$CHR.vcf.gz"
  awk -F'\t' 'NR==FNR{dup[$1":"$2]=1; next} FNR==1{print; next} {split($1,a,":"); if (!(a[1]":"a[2] in dup)) print}' \
      dup_positions.txt chr_weights.txt > chr_weights_dedup.txt
  mv chr_weights_dedup.txt chr_weights.txt
else
  mv "raw_filtered_chr$CHR.vcf.gz" "filtered_chr$CHR.vcf.gz"
fi
n_weights_final=$(($(wc -l < chr_weights.txt) - 1))
n_filtered=$(bcftools view -H "filtered_chr$CHR.vcf.gz" | wc -l)
echo "chr$CHR: $n_filtered of $n_weights_final weighted positions scored (of $n_weights originally, $n_dup dropped as ambiguous)"

echo "chr$CHR: scoring (dose-aware, 'missing' allows weight-file rows absent from this VCF)..."
plink2 --vcf "filtered_chr$CHR.vcf.gz" dosage=DS \
       --set-all-var-ids '@:#' --new-id-max-allele-len 23 missing \
       --score chr_weights.txt 1 2 3 header cols=+scoresums \
       --out "${OUT_PREFIX}_chr${CHR}"

echo "chr$CHR done -> ${OUT_PREFIX}_chr${CHR}.sscore"
