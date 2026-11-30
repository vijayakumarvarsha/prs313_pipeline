#!/usr/bin/env bash
# Extract the PRS313 (surrogate-inclusive) positions for ONE chromosome from a
# Helmholtz-imputed dose VCF. Called per chromosome by run_extract.sbatch's array, or
# directly for a one-off test (sbatch --array=1 ... first, before the full array).
#
# Needs 7z (p7zip) to open the zip: Info-ZIP's `unzip` cannot decrypt AES-256 zips.
#
# Settings (env vars):
#   BASE           this pipeline's base directory on HPC (default below; override per-run,
#                  never hardcode a different value into this script)
#   DIR            folder with chr_N.zip + results.md5 (the Helmholtz download)
#   RANGES         ranges file (chr, start, end; 1-based; plain chromosome numbers).
#                  Defaults to this pipeline's own reference/PRS313_ranges_with_surrogates.txt
#                  -- always the surrogate-inclusive ranges; there is no plain-313 variant
#                  in this pipeline.
#   ZIPPASS_FILE   file containing ONLY the zip password, chmod 600, no trailing newline

set -euo pipefail
umask 077

CHR=${1:?usage: extract_chr.sh <chromosome number, e.g. 1>}
BASE=${BASE:-/scratch/users/k26145364/varsha_analysis}
DIR=${DIR:-$BASE/self_imputed_run_helmholtz}
RANGES=${RANGES:-$BASE/reference/PRS313_ranges_with_surrogates.txt}
ZIPPASS_FILE=${ZIPPASS_FILE:-$BASE/.helmholtz_zip_password}
OUT="$DIR/extracted"
WORK="$DIR/work_chr$CHR"

[[ -r "$DIR/chr_$CHR.zip" ]] || { echo "STOP: cannot read $DIR/chr_$CHR.zip"; exit 1; }
[[ -r "$RANGES" ]]          || { echo "STOP: cannot read $RANGES"; exit 1; }
[[ -r "$ZIPPASS_FILE" ]]    || { echo "STOP: cannot read $ZIPPASS_FILE (create it: umask 077; printf '%s' 'the-password' > $ZIPPASS_FILE)"; exit 1; }
command -v 7z      >/dev/null || { echo "STOP: 7z not found. module load p7zip (or equivalent) first"; exit 1; }
command -v bcftools>/dev/null || { echo "STOP: bcftools not found. module load bcftools first"; exit 1; }

mkdir -p "$OUT" "$WORK"
cd "$WORK"
trap 'rm -rf "$WORK"' EXIT

PASS=$(cat "$ZIPPASS_FILE")

echo "chr$CHR: extracting dose VCF from zip..."
7z x -p"$PASS" -y "$DIR/chr_$CHR.zip" "chr$CHR.dose.vcf.gz" >/dev/null

echo "chr$CHR: indexing..."
bcftools index -t "chr$CHR.dose.vcf.gz"

echo "chr$CHR: subsetting to the PRS313 (surrogate-inclusive) positions..."
# RANGES uses plain chromosome numbers (1, 2, ...) but the dose VCF is chr-prefixed
# (chr1, chr2, ... -- confirmed hg38 output). Filter with a chr-prefixed copy of RANGES
# against the already-indexed dose VCF directly, THEN rename the (small) result back to
# plain numbers to match the weights file / existing convention.
awk 'BEGIN{OFS="\t"}{$1="chr"$1; print}' "$RANGES" > chr_ranges.txt
printf 'chr%s\t%s\n' "$CHR" "$CHR" > rename_map.txt
bcftools view -R chr_ranges.txt "chr$CHR.dose.vcf.gz" -Ou \
  | bcftools annotate --rename-chrs rename_map.txt -Oz -o "$OUT/extract_chr$CHR.vcf.gz"
bcftools index -t "$OUT/extract_chr$CHR.vcf.gz"

n=$(bcftools view -H "$OUT/extract_chr$CHR.vcf.gz" | wc -l)
if [[ "$n" -eq 0 ]]; then
  echo "chr$CHR: STOP: 0 variants extracted -- check chromosome naming / RANGES before trusting this chromosome"
  exit 2
fi
echo "chr$CHR done: $n variant(s) extracted -> $OUT/extract_chr$CHR.vcf.gz"
