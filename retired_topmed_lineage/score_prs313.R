# Calculate PRS313 from the small VCF files produced by extract_prs313_variants.sh
#
# Run:   Rscript score_prs313.R <folder_with_vcfs> <weights_csv> <output_prefix> [keep_file]
# e.g.   Rscript score_prs313.R prs313_vcf PRS313_weights_GRCh38.csv prs313_run1 keep303.txt
#
# Needs only the data.table package:  install.packages("data.table")
#
# What it does, in plain terms:
#  1. Reads every extracted variant and every person's dosage (0 to 2 copies of the ALT letter).
#  2. Matches each variant to the weights file by chromosome + position + letters.
#  3. Works out each person's dosage of the EFFECT allele (the letter the weight applies to).
#  4. Score = sum over variants of (weight x effect-allele dosage).
#  5. Writes a per-variant report, a per-person score file, and a list of weights that were
#     NOT used (with how much weight is missing).
#  6. Checks the letters line up by comparing the effect-allele frequency in the whole cohort
#     (from the .afreq files, if present) with the published frequency.
#
# Status: logic tested on made-up data (15 Oct 2026). NOT yet run on the real data.
#         The made-up test only proves the arithmetic is internally consistent. It does not
#         prove PLINK's real output looks like the test files.
#
# By design this script STOPS (rather than guesses) when:
#   - the same position appears twice in the matched variants
#   - any person has a missing dosage (set ALLOW_NA=1 to override and just report)
#   - chunks do not contain the same people in the same order
#   - the number of people differs from the keep file (when given)

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
vcf_dir  <- if (length(args) >= 1) args[1] else "prs313_vcf"
w_file   <- if (length(args) >= 2) args[2] else "PRS313_weights_GRCh38.csv"
out_pref <- if (length(args) >= 3) args[3] else "prs313_run"
keep_f   <- if (length(args) >= 4) args[4] else NA_character_
allow_na <- identical(Sys.getenv("ALLOW_NA"), "1")

# ---- 1. weights -------------------------------------------------------------
w <- fread(w_file)
w[, chr := as.character(chr)]
w[, ambiguous_AT_CG := trimws(ambiguous_AT_CG)]
cat("weights:", nrow(w), "variants (", sum(w$variant_type == "SNP"), "SNPs,",
    sum(w$variant_type == "indel"), "indels )\n")

# ---- 2. read the extracted VCFs ---------------------------------------------
files <- list.files(vcf_dir, pattern = "\\.vcf$", full.names = TRUE)
stopifnot(length(files) > 0)

fixed <- c("CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT")
read_vcf <- function(f) {
  d <- fread(cmd = paste("grep -v '^##'", shQuote(f)), sep = "\t", header = TRUE,
             colClasses = "character", showProgress = FALSE)
  setnames(d, 1, "CHROM")
  d
}
vcfs <- lapply(files, read_vcf)
samples <- setdiff(names(vcfs[[1]]), fixed)
# every chunk must contain the same people in the same order
for (d in vcfs) stopifnot(identical(setdiff(names(d), fixed), samples))
v <- rbindlist(vcfs)
v[, CHROM := sub("^chr", "", CHROM)]
cat("extracted variants:", nrow(v), "| people:", length(samples), "\n")

if (!is.na(keep_f)) {
  n_keep <- length(readLines(keep_f)[nzchar(trimws(readLines(keep_f)))])
  stopifnot("number of people in the VCFs differs from the keep file" = length(samples) == n_keep)
  cat("people match the keep file:", n_keep, "\n")
}

# pull the DS (dosage) number out of each "GT:DS" cell
ds_matrix <- matrix(NA_real_, nrow = nrow(v), ncol = length(samples),
                    dimnames = list(NULL, samples))
for (i in seq_len(nrow(v))) {
  idx <- which(strsplit(v$FORMAT[i], ":", fixed = TRUE)[[1]] == "DS")
  stopifnot(length(idx) == 1)
  cells <- unlist(v[i, ..samples], use.names = FALSE)
  ds_matrix[i, ] <- suppressWarnings(as.numeric(vapply(strsplit(cells, ":", fixed = TRUE),
                                      function(z) z[idx], character(1))))
}

# ---- 3. match to the weights, work out effect-allele dosage ------------------
v[, row := .I]
m <- merge(w, v[, .(chr = CHROM, pos = as.integer(POS), REF, ALT, row)],
           by = c("chr", "pos"), all.x = TRUE, allow.cartesian = TRUE)

m[, match_type := fifelse(is.na(row), "not_found",
                  fifelse(REF == other_allele & ALT == effect_allele, "effect_is_ALT",
                  fifelse(REF == effect_allele & ALT == other_allele, "effect_is_REF",
                          "alleles_differ")))]

cat("\nmatch summary (rows = what happened, columns = SNP or indel):\n")
print(table(m$match_type, m$variant_type))

use <- m[match_type %in% c("effect_is_ALT", "effect_is_REF")]
# a position must match exactly one extracted record; otherwise we cannot know which is right
dups <- use[duplicated(use[, .(chr, pos)]) | duplicated(use[, .(chr, pos)], fromLast = TRUE)]
if (nrow(dups) > 0) {
  print(dups[, .(chr, pos, effect_allele, other_allele, REF, ALT)])
  stop("The same weight matched more than one extracted record (overlapping chunks or ",
       "multi-allelic split?). Resolve this before scoring.")
}
stopifnot(nrow(use) > 0)

# one row per kept variant, one column per person. Filled in a loop (not sapply) so that the
# shape stays variants x people even when there is exactly ONE person or ONE variant.
eff_dos <- matrix(NA_real_, nrow = nrow(use), ncol = length(samples),
                  dimnames = list(NULL, samples))
for (k in seq_len(nrow(use))) {
  d <- ds_matrix[use$row[k], ]
  eff_dos[k, ] <- if (use$match_type[k] == "effect_is_ALT") d else 2 - d
}

n_na <- sum(is.na(eff_dos))
if (n_na > 0) {
  msg <- paste0(n_na, " missing dosage values among matched variants (",
                sum(colSums(is.na(eff_dos)) > 0), " people affected).")
  if (allow_na) cat("WARNING:", msg, "Scores for these people use fewer variants.\n")
  else stop(msg, " Set ALLOW_NA=1 to continue and report instead.")
}

# ---- 4. score ----------------------------------------------------------------
score_sum <- as.numeric(crossprod(use$weight, replace(eff_dos, is.na(eff_dos), 0)))
n_used    <- nrow(use)
person <- data.table(sample_id = samples, prs313_sum = score_sum,
                     prs313_avg_per_variant = score_sum / n_used,
                     n_variants_used = n_used - colSums(is.na(eff_dos)),
                     n_missing_dosage = colSums(is.na(eff_dos)))

# ---- 5. weights NOT used: how much is missing? ------------------------------------
unused <- w[!paste(chr, pos) %in% paste(use$chr, use$pos)]
unused <- merge(unused, m[, .(chr, pos, match_type)], by = c("chr", "pos"), all.x = TRUE)
unused[, expected_contribution_if_present := abs(weight) * 2 * published_effect_allele_freq]
fwrite(unused[order(-abs(weight))], paste0(out_pref, "_weights_not_used.csv"))
cat("\nweights not used:", nrow(unused), "of", nrow(w),
    "| sum of |weight| missing:", round(sum(abs(unused$weight)), 3),
    "of", round(sum(abs(w$weight)), 3), "\n")
cat("  of which indels:", sum(unused$variant_type == "indel"),
    "| SNPs:", sum(unused$variant_type == "SNP"), "\n")

# ---- 6. letters check ------------------------------------------------------------
# Prefer the whole-cohort frequency written by the extraction script (.afreq files).
af_files <- list.files(vcf_dir, pattern = "\\.afreq$", full.names = TRUE)
freq_source <- paste("the", length(samples), "people being scored")
if (length(af_files) > 0) {
  af <- rbindlist(lapply(af_files, fread, colClasses = "character"), fill = TRUE)
  idcol  <- grep("^ID$", names(af), value = TRUE)[1]
  altcol <- grep("^ALT$", names(af), value = TRUE)[1]
  frcol  <- grep("ALT_FREQS", names(af), value = TRUE)[1]
  if (!any(is.na(c(idcol, altcol, frcol)))) {
    parts <- tstrsplit(af[[idcol]], ":", fixed = TRUE)
    af_t <- data.table(chr = sub("^chr", "", parts[[1]]), pos = as.integer(parts[[2]]),
                       alt_freq = as.numeric(af[[frcol]]))
    af_t <- af_t[!duplicated(af_t[, .(chr, pos)])]
    freq_source <- paste("the whole cohort (", length(af_files), " .afreq files)")
    use <- merge(use, af_t, by = c("chr", "pos"), all.x = TRUE)
    use[, observed_effect_freq := fifelse(match_type == "effect_is_ALT", alt_freq, 1 - alt_freq)]
  }
}
if (!"observed_effect_freq" %in% names(use))
  use[, observed_effect_freq := rowMeans(eff_dos, na.rm = TRUE) / 2]
use[, freq_diff := observed_effect_freq - published_effect_allele_freq]
use[, near_half := published_effect_allele_freq > 0.35 & published_effect_allele_freq < 0.65]

report <- m[, .(chr, pos, effect_allele, other_allele, weight, variant_type,
                ambiguous_AT_CG, match_type)]
report <- merge(report, use[, .(chr, pos, observed_effect_freq,
                                published_effect_allele_freq, freq_diff)],
                by = c("chr", "pos"), all.x = TRUE)
fwrite(report[order(chr, pos)], paste0(out_pref, "_variant_report.csv"))
fwrite(person, paste0(out_pref, "_scores.csv"))

cat("\nvariants used:", n_used, "of", nrow(w), "\n")
cat("allele-frequency check: observed effect-allele frequency in", freq_source,
    "vs published (published values come from the original study population)\n")
cat("  correlation:", round(cor(use$observed_effect_freq,
                                  use$published_effect_allele_freq, use = "complete.obs"), 3), "\n")
cat("  variants where |difference| > 0.15:", sum(abs(use$freq_diff) > 0.15, na.rm = TRUE), "\n")
amb <- use[ambiguous_AT_CG == "yes"]
cat("  A/T or C/G ambiguous SNPs used:", nrow(amb),
    "| of these with published frequency 0.35-0.65 (a strand flip is hard to see):",
    sum(amb$near_half), "\n")
cat("  -> check those", sum(amb$near_half), "by hand (position lookup in dbSNP/gnomAD).\n")
cat("  A correlation near 1 is good. Near 0 or negative, or many large differences, means\n",
    "  letters, strand or build are wrong. (Changing ref-first/ref-last in PLINK does NOT fix this.)\n")
cat("\nwrote:", paste0(out_pref, c("_scores.csv", "_variant_report.csv", "_weights_not_used.csv")), "\n")
