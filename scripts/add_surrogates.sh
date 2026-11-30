#!/usr/bin/env bash
# Dynamically add LD-proxy surrogate positions to a cohort's PRS313 score, for whichever
# of this run's genuinely-missing positions actually have a known surrogate.
#
# CORRECTNESS NOTE (this replaces a real bug in the old per-cohort scripts, not just a
# refactor): the old add_surrogates_joe*.sh scripts hardcoded "the 5 surrogates" as a
# constant. That number was never universal -- joe_topmed_lookup.tsv actually has 17 rows
# with a usable topmed_surrogate, and "5" was just how many of those 17 candidates happened
# to still be unresolved for the specific small cohorts (93/303-sample) tested so far. A
# cohort with a different missing-position set (e.g. GLACIER, which has never been run
# through this pipeline before) could need a different number, fewer or more. This script
# determines the right set dynamically, every run, from:
#   1. $DIR/extracted/unmatched_weights.csv -- the positions genuinely missing for THIS
#      cohort's run (written by score_self_imputed.sh / resolve_duplicate_variants.R).
#   2. The 17 joe_topmed_lookup.tsv rows that have a usable topmed_surrogate.
# Only the INTERSECTION of those two sets gets a surrogate added. If this run's missing set
# doesn't match what a previous cohort saw, that's fine -- that's exactly the case this
# rewrite exists to handle correctly instead of silently reusing someone else's 5 positions.
#
# Run this AFTER score_self_imputed.sh (via run_score.sbatch) has completed and produced
# $DIR/extracted/resolved.vcf.gz + $DIR/extracted/unmatched_weights.csv + $DIR/prs313_score_file.txt.
#
# Settings (env vars):
#   BASE      this pipeline's base directory on HPC (default below; override per-run)
#   DIR       the cohort's working directory (same DIR used for score_self_imputed.sh)
#   LOOKUP    joe_topmed_lookup.tsv. Defaults to this pipeline's own reference copy.
#   WEIGHTS_SURR   PRS313_weights_with_surrogates.csv (the ONLY place a surrogate's own
#                  weight/effect-allele live -- never retype these by hand). Defaults to
#                  this pipeline's own reference copy.

set -euo pipefail
umask 077

BASE=${BASE:-/scratch/users/k26145364/varsha_analysis}
DIR=${DIR:?set DIR to the cohort working directory}
LOOKUP=${LOOKUP:-$BASE/reference/joe_topmed_lookup.tsv}
WEIGHTS_SURR=${WEIGHTS_SURR:-$BASE/reference/PRS313_weights_with_surrogates.csv}
EXTRACTED="$DIR/extracted"
UNMATCHED="$EXTRACTED/unmatched_weights.csv"
RESOLVED="$EXTRACTED/resolved.vcf.gz"
SCORE_FILE="$DIR/prs313_score_file.txt"

command -v bcftools >/dev/null || { echo "STOP: bcftools not found. module load bcftools first"; exit 1; }
command -v plink2   >/dev/null || { echo "STOP: plink2 not found. module load plink2 first"; exit 1; }
command -v Rscript  >/dev/null || { echo "STOP: Rscript not found. module load r first"; exit 1; }
[[ -r "$LOOKUP" ]]       || { echo "STOP: cannot read LOOKUP $LOOKUP"; exit 1; }
[[ -r "$WEIGHTS_SURR" ]] || { echo "STOP: cannot read WEIGHTS_SURR $WEIGHTS_SURR"; exit 1; }
[[ -r "$RESOLVED" ]]     || { echo "STOP: cannot read $RESOLVED -- run score_self_imputed.sh first"; exit 1; }
[[ -r "$SCORE_FILE" ]]   || { echo "STOP: cannot read $SCORE_FILE -- run score_self_imputed.sh first"; exit 1; }

if [[ ! -s "$UNMATCHED" ]]; then
  echo "no unmatched_weights.csv (or it's empty) at $UNMATCHED -- nothing was unmatched for this cohort, so there are no surrogates to add. Nothing to do."
  exit 0
fi

echo "== 1. intersecting this run's unmatched positions against the 17 known-surrogate rows =="
MATCHED_TSV="$EXTRACTED/surrogates_to_add.tsv"
Rscript - "$UNMATCHED" "$LOOKUP" "$WEIGHTS_SURR" "$MATCHED_TSV" <<'REOF'
options(scipen = 999)
args <- commandArgs(trailingOnly = TRUE)
unmatched_path <- args[1]
lookup_path <- args[2]
weights_surr_path <- args[3]
out_path <- args[4]

# This run's genuinely-missing (chr, pos) positions.
unmatched_df <- read.csv(
  unmatched_path,
  colClasses = "character",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  comment.char = ""
)
missing_keys <- unique(paste(trimws(unmatched_df$chr), trimws(unmatched_df$pos), sep = ":"))

# All 17 candidates with a usable topmed_surrogate, keyed by the ORIGINAL (chr, pos).
lookup_df <- read.delim(
  lookup_path,
  sep = "\t",
  colClasses = "character",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  quote = "",
  comment.char = ""
)

cand_keys <- character(0)
cand_vals <- list()
for (i in seq_len(nrow(lookup_df))) {
  surr <- trimws(lookup_df$topmed_surrogate[i])
  if (!nzchar(surr)) next
  chrom <- trimws(lookup_df$chr[i])
  pos <- trimws(lookup_df$pos_b38[i])
  parts <- strsplit(surr, ":", fixed = TRUE)[[1L]]
  if (length(parts) != 4L) {
    cat(sprintf("STOP: malformed topmed_surrogate '%s' for %s:%s in %s\n", surr, chrom, pos, lookup_path), file = stderr())
    quit(save = "no", status = 1L)
  }
  surr_chr <- sub("^chr", "", parts[1L])
  key <- paste(chrom, pos, sep = ":")
  cand_keys <- c(cand_keys, key)
  cand_vals[[key]] <- list(
    orig_chr = chrom, orig_pos = pos,
    surr_chr = surr_chr, surr_pos = parts[2L],
    surr_ref = parts[3L], surr_alt = parts[4L]
  )
}

cat(sprintf("candidates with a usable surrogate in %s: %d (expect 17)\n", lookup_path, length(cand_vals)), file = stderr())

matched_keys <- cand_keys[cand_keys %in% missing_keys]
cat(sprintf("this run's unmatched positions: %d\n", length(missing_keys)), file = stderr())
cat(sprintf("intersection (surrogates to add THIS run): %d\n", length(matched_keys)), file = stderr())

# Surrogate's own weight/effect-allele, from the authoritative weights file.
weights_df <- read.csv(
  weights_surr_path,
  colClasses = "character",
  stringsAsFactors = FALSE,
  check.names = FALSE,
  comment.char = ""
)
surr_keys <- paste(trimws(weights_df$chr), trimws(weights_df$pos), sep = ":")
surr_idx <- setNames(seq_len(nrow(weights_df)), surr_keys)

out_lines <- "orig_chr\torig_pos\tsurr_chr\tsurr_pos\tsurr_ref\tsurr_alt\teffect_allele\tother_allele\tweight"
for (k in matched_keys) {
  cinfo <- cand_vals[[k]]
  skey <- paste(cinfo$surr_chr, cinfo$surr_pos, sep = ":")
  idx <- surr_idx[[skey]]
  if (is.null(idx) || is.na(idx)) {
    cat(
      sprintf(
        "STOP: surrogate %s:%s (for missing %s:%s) has no matching row in %s -- the with-surrogates weights file should carry a weight row for every one of the 17 surrogate positions themselves.\n",
        cinfo$surr_chr, cinfo$surr_pos, cinfo$orig_chr, cinfo$orig_pos, weights_surr_path
      ),
      file = stderr()
    )
    quit(save = "no", status = 1L)
  }
  w <- weights_df[idx, , drop = FALSE]
  out_lines <- c(
    out_lines,
    paste(
      cinfo$orig_chr, cinfo$orig_pos,
      cinfo$surr_chr, cinfo$surr_pos, cinfo$surr_ref, cinfo$surr_alt,
      w$effect_allele, w$other_allele, w$weight,
      sep = "\t"
    )
  )
}

writeLines(out_lines, con = out_path)
cat(sprintf("wrote %s: %d surrogate(s) to add\n", out_path, length(matched_keys)), file = stderr())
REOF

n_matched=$(( $(wc -l < "$MATCHED_TSV") - 1 ))
echo "surrogates to add this run: $n_matched"
if [[ "$n_matched" -eq 0 ]]; then
  echo "no surrogate in joe_topmed_lookup.tsv covers any of this run's unmatched positions -- nothing to add. Those positions stay unmatched."
  exit 0
fi

echo "== 2. pulling each matched surrogate's genotype record from its already-extracted chromosome file =="
: > "$EXTRACTED/surrogates_raw.vcf"
tail -n +2 "$MATCHED_TSV" | while IFS=$'\t' read -r orig_chr orig_pos surr_chr surr_pos surr_ref surr_alt effect other weight; do
  SRC="$EXTRACTED/extract_chr${surr_chr}.vcf.gz"
  [[ -r "$SRC" ]] || { echo "STOP: expected $SRC (surrogate for missing $orig_chr:$orig_pos) but it doesn't exist -- was chr$surr_chr extracted by run_extract.sbatch?"; exit 1; }
  n=$(bcftools view -H -r "${surr_chr}:${surr_pos}" "$SRC" | wc -l | tr -d ' ')
  if [[ "$n" -ne 1 ]]; then
    echo "STOP: expected exactly 1 VCF record for surrogate chr${surr_chr}:${surr_pos} (standing in for missing $orig_chr:$orig_pos), got $n. Ambiguous or missing -- not guessing, fix the ranges/extraction before continuing."
    exit 1
  fi
  rec=$(bcftools view -H -r "${surr_chr}:${surr_pos}" "$SRC")
  ref=$(echo "$rec" | cut -f4)
  alt=$(echo "$rec" | cut -f5)
  # allele-set check: same discipline as resolve_duplicate_variants.R -- the VCF record's
  # {REF,ALT} must equal the lookup's {surr_ref,surr_alt}, or this STOPs rather than guesses.
  if [[ "$(printf '%s\n%s' "$ref" "$alt" | sort)" != "$(printf '%s\n%s' "$surr_ref" "$surr_alt" | sort)" ]]; then
    echo "STOP: surrogate chr${surr_chr}:${surr_pos} VCF alleles ($ref/$alt) don't match the expected {$surr_ref,$surr_alt} from joe_topmed_lookup.tsv."
    exit 1
  fi
  echo "$rec" >> "$EXTRACTED/surrogates_raw.vcf"
  echo "chr${surr_chr}:${surr_pos} (surrogate for missing $orig_chr:$orig_pos): OK, 1 record"
done
n_pulled=$(wc -l < "$EXTRACTED/surrogates_raw.vcf" | tr -d ' ')
echo "surrogate records pulled: $n_pulled (expect $n_matched)"
[[ "$n_pulled" -eq "$n_matched" ]] || { echo "STOP: pulled $n_pulled surrogate record(s) but expected $n_matched -- see STOP messages above"; exit 1; }

echo "== 3. appending to the resolved VCF and re-sorting =="
cd "$EXTRACTED"
bcftools view -h resolved.vcf.gz > merged_with_surrogates.vcf
bcftools view -H resolved.vcf.gz >> merged_with_surrogates.vcf
cat surrogates_raw.vcf >> merged_with_surrogates.vcf
bgzip -f merged_with_surrogates.vcf
bcftools sort merged_with_surrogates.vcf.gz -Oz -o merged_with_surrogates_sorted.vcf.gz
bcftools index -t merged_with_surrogates_sorted.vcf.gz
n_final=$(bcftools view -H merged_with_surrogates_sorted.vcf.gz | wc -l)
echo "final position count: $n_final"

echo "== 4. extending the score file with the matched surrogate entries (weights pulled from $WEIGHTS_SURR, not retyped) =="
cp "$SCORE_FILE" "$EXTRACTED/prs313_score_file_with_surrogates.txt"
tail -n +2 "$MATCHED_TSV" | while IFS=$'\t' read -r orig_chr orig_pos surr_chr surr_pos surr_ref surr_alt effect other weight; do
  printf '%s:%s\t%s\t%s\n' "$surr_chr" "$surr_pos" "$effect" "$weight" >> "$EXTRACTED/prs313_score_file_with_surrogates.txt"
done
echo "score file entries: $(($(wc -l < "$EXTRACTED/prs313_score_file_with_surrogates.txt") - 1))"

echo "== 5. importing + scoring =="
cd "$EXTRACTED"
plink2 --vcf merged_with_surrogates_sorted.vcf.gz dosage=DS \
       --set-all-var-ids '@:#' --new-id-max-allele-len 23 missing \
       --make-pgen --out merged_prs313_with_surrogates

plink2 --pfile merged_prs313_with_surrogates \
       --score prs313_score_file_with_surrogates.txt 1 2 3 header cols=+scoresums \
       --out prs313_final_scores_with_surrogates

echo
echo "done. $n_matched of 17 candidate surrogates applied this run (not a fixed constant --"
echo "recompute for every new cohort). Final scores: $EXTRACTED/prs313_final_scores_with_surrogates.sscore"
echo "still-unmatched positions with no surrogate available: see $UNMATCHED"
