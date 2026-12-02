#!/usr/bin/env bash
# Step 0: subset a per-chromosome source VCF directory (the combined
# glacier_icicle_gsa_chr{1-22,X}.vcf.gz set) down to one cohort's samples, by keep-list,
# per chromosome. Run this BEFORE submitting to the Helmholtz imputation server -- the
# server should only ever see the samples you actually want imputed/scored.
#
# Settings (env vars):
#   KEEP_LIST   path to a canonical keep-list: ONE column, doubled sample IDs
#               (e.g. CA1393_CA1393), no header, one per line. Any other shape (e.g. a
#               second whitespace-separated column, as plink2 --keep files use) is
#               rejected loudly below -- this pipeline standardizes on the single-column
#               doubled-ID form because that's the actual VCF sample-name convention.
#   SRC_DIR     directory containing <name>_chr{1..22,X}.vcf.gz(.tbi) -- the combined
#               source genotype VCFs. For local/interactive testing this can point at a
#               small reference copy; a real HPC run should point at its own staged copy
#               under scratch, not a local reference copy.
#   OUT_DIR     directory to write the subsetted per-chromosome VCFs to
#   SRC_PREFIX  (optional) basename prefix of the source files before "_chr<N>.vcf.gz",
#               e.g. "glacier_icicle_gsa" for glacier_icicle_gsa_chr1.vcf.gz (default)
#
# Usage:
#   KEEP_LIST=reference/keep_lists/icicle_full.keep \
#   SRC_DIR=/scratch/.../glacier_icicle_geno_vcfs \
#   OUT_DIR=/scratch/.../icicle_full_cohort_only \
#   bash scripts/subset_cohort.sh

set -euo pipefail

KEEP_LIST=${KEEP_LIST:?set KEEP_LIST to a canonical single-column doubled-ID keep-list}
SRC_DIR=${SRC_DIR:?set SRC_DIR to the combined source VCF directory}
OUT_DIR=${OUT_DIR:?set OUT_DIR to the output directory for the cohort subsetted VCFs}
SRC_PREFIX=${SRC_PREFIX:-glacier_icicle_gsa}

command -v bcftools >/dev/null || { echo "STOP: bcftools not found. module load bcftools first"; exit 1; }
command -v tabix    >/dev/null || { echo "STOP: tabix not found. module load htslib (or bcftools's bundled tabix) first"; exit 1; }
[[ -r "$KEEP_LIST" ]] || { echo "STOP: cannot read KEEP_LIST $KEEP_LIST"; exit 1; }

# --- validate keep-list shape: exactly one column, every line CA..._CA... (doubled ID) ---
n_lines=$(grep -c . "$KEEP_LIST" || true)
n_bad_cols=$(awk '{print NF}' "$KEEP_LIST" | grep -cv '^1$' || true)
n_not_doubled=$(awk -F'_' '{if (NF!=2 || $1!=$2) c++} END{print c+0}' "$KEEP_LIST")
if [[ "$n_bad_cols" -ne 0 ]]; then
  echo "STOP: $KEEP_LIST is not single-column ($n_bad_cols of $n_lines line(s) have more/fewer than 1 whitespace-separated field)."
  echo "      Canonical format is ONE column of doubled sample IDs (e.g. CA1393_CA1393), no header -- fix the keep-list, don't guess which column to use."
  exit 1
fi
if [[ "$n_not_doubled" -ne 0 ]]; then
  echo "STOP: $KEEP_LIST has $n_not_doubled of $n_lines line(s) that aren't a doubled ID of the form X_X (e.g. CA1393_CA1393)."
  echo "      This doesn't match the VCF sample-name convention used by this pipeline -- fix the keep-list, don't guess."
  exit 1
fi
echo "keep-list OK: $KEEP_LIST, $n_lines sample(s), single-column doubled-ID format"

mkdir -p "$OUT_DIR"

for CHR in $(seq 1 22) X; do
  SRC="$SRC_DIR/${SRC_PREFIX}_chr${CHR}.vcf.gz"
  [[ -r "$SRC" ]] || { echo "STOP: cannot read $SRC"; exit 1; }
  OUT="$OUT_DIR/${SRC_PREFIX}_chr${CHR}.subset.vcf.gz"

  echo "chr$CHR: subsetting $SRC -> $OUT ..."
  bcftools view -S "$KEEP_LIST" --force-samples "$SRC" -Oz -o "$OUT"
  tabix -f -p vcf "$OUT"

  n_requested=$n_lines
  n_found=$(bcftools query -l "$OUT" | wc -l | tr -d ' ')
  echo "chr$CHR: found $n_found of $n_requested requested samples"
  if [[ "$n_found" -eq 0 ]]; then
    echo "chr$CHR: STOP: 0 samples found in $SRC for this keep-list -- check sample-ID convention before trusting this chromosome"
    exit 2
  fi
  if [[ "$n_found" -ne "$n_requested" ]]; then
    echo "chr$CHR: WARNING: $((n_requested - n_found)) requested sample(s) not found in $SRC (--force-samples continued anyway)"
  fi
done

echo "done: subsetted VCFs for $n_lines requested sample(s) written to $OUT_DIR"
