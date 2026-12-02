#!/usr/bin/env Rscript
# Resolve duplicate chr:pos records in the self-imputed PRS313 extraction before scoring.
#
# Because indel extraction windows are padded by a few bp, some positions pick up more than
# one VCF record (e.g. alternative left-alignments or uninformative R2=0 placeholders).
# plink2 --score refuses duplicate IDs, so we resolve to at most one record per weighted
# position before importing.
#
# Resolution rules per weighted (chr, pos):
#   1. Keep only VCF records whose {REF, ALT} set equals {effect_allele, other_allele}.
#   2. Drop uninformative records (missing DS or monomorphic: AF <= MONOMORPHIC_AF_CUTOFF or
#      AF >= 1 - MONOMORPHIC_AF_CUTOFF, see constant below), computing AF directly from
#      FORMAT:DS across samples.
#   3. If 1 candidate remains, keep it.
#   4. If >1 candidates remain, choose the one whose observed effect-allele frequency is
#      closest to published_effect_allele_freq, provided it beats the runner-up by more than
#      TIE_MARGIN absolute (see constant below); otherwise flag as ambiguous and stop with
#      exit status 2.
#   5. If 0 candidates remain, record the position in --unmatched-out.
#
# Usage:
#   bcftools view -H all_313_positions.vcf.gz > all_313_positions.tsv
#   Rscript scripts/resolve_duplicate_variants.R \
#     --weights reference/PRS313_weights_GRCh38.csv \
#     --vcf-tsv all_313_positions.tsv \
#     --keep-out keep_list.tsv \
#     --unmatched-out unmatched_weights.csv \
#     --ambiguous-out ambiguous_positions.csv

options(scipen = 999)

# Below this observed dosage-derived allele frequency, a record is treated as effectively
# monomorphic (same threshold on both tails: AF <= this or AF >= 1 - this). This is an
# engineering choice, not a statistically derived one: dosage noise right at 0 or 1 can
# otherwise look like a spurious "candidate" record for a position that's actually invariant
# in this cohort, which would wrongly count as informative.
MONOMORPHIC_AF_CUTOFF <- 0.001

# When multiple informative candidates remain for one weighted position, the one closest to
# the published effect-allele frequency is kept only if it beats the runner-up by more than
# this absolute margin; otherwise neither is trusted and the position is flagged ambiguous
# for manual review (see Resolution rule 4 above). This is a deliberately wide,
# conservative margin chosen to fail safe (favoring a human check over a silent guess) --
# it has not been tuned against this cohort's actual allele-frequency distribution.
TIE_MARGIN <- 0.05

parse_args <- function(args) {
  opts <- list(
    weights = NULL,
    vcf_tsv = NULL,
    keep_out = NULL,
    unmatched_out = NULL,
    ambiguous_out = NULL
  )
  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      cat(paste(
        "Usage: Rscript resolve_duplicate_variants.R --weights CSV --vcf-tsv TSV --keep-out TSV --unmatched-out CSV --ambiguous-out CSV",
        sep = "\n"
      ), "\n")
      quit(save = "no", status = 0L)
    }
    if (grepl("^--[^=]+=", arg)) {
      key <- sub("^--([^=]+)=.*$", "\\1", arg)
      val <- sub("^--[^=]+=", "", arg)
    } else if (grepl("^--", arg)) {
      if (i == length(args)) stop("Missing value for argument: ", arg, call. = FALSE)
      key <- sub("^--", "", arg)
      i <- i + 1L
      val <- args[i]
    } else {
      stop("Unexpected positional argument: ", arg, call. = FALSE)
    }

    if (key == "weights") opts$weights <- val
    else if (key == "vcf-tsv") opts$vcf_tsv <- val
    else if (key == "keep-out") opts$keep_out <- val
    else if (key == "unmatched-out") opts$unmatched_out <- val
    else if (key == "ambiguous-out") opts$ambiguous_out <- val
    else stop("Unknown argument: --", key, call. = FALSE)
    i <- i + 1L
  }
  for (nm in names(opts)) {
    if (is.null(opts[[nm]]) || !nzchar(opts[[nm]])) {
      stop("Missing required argument --", gsub("_", "-", nm), call. = FALSE)
    }
  }
  opts
}

alt_freq_from_ds <- function(fmt, sample_cols) {
  fields <- strsplit(fmt, ":", fixed = TRUE)[[1L]]
  idx <- match("DS", fields)
  if (is.na(idx)) return(NA_real_)

  if (length(fields) == 1L) {
    ds_str <- sample_cols
  } else {
    cell_parts <- strsplit(sample_cols, ":", fixed = TRUE)
    ds_str <- vapply(
      cell_parts,
      function(p) if (length(p) >= idx) p[idx] else "",
      character(1L)
    )
  }

  vals <- suppressWarnings(as.numeric(ds_str))
  vals <- vals[!is.na(vals)]
  if (length(vals) == 0L) return(NA_real_)
  mean(vals) / 2
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))

  weights <- read.csv(
    opts$weights,
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = ""
  )

  pub_freq_all <- suppressWarnings(as.numeric(weights$published_effect_allele_freq))
  bad <- which(is.na(pub_freq_all))
  if (length(bad) > 0L) {
    stop(
      sprintf(
        "STOP: published_effect_allele_freq is missing or non-numeric for %d weight row(s) (e.g. row %d: chr=%s pos=%s, value='%s') -- fix %s before proceeding, do not let this silently become NA",
        length(bad), bad[1L], weights$chr[bad[1L]], weights$pos[bad[1L]],
        weights$published_effect_allele_freq[bad[1L]], opts$weights
      ),
      call. = FALSE
    )
  }

  lines <- readLines(opts$vcf_tsv, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]

  records <- new.env(hash = TRUE, parent = emptyenv())
  raw_chrom_of <- new.env(hash = TRUE, parent = emptyenv())

  for (line in lines) {
    cols <- strsplit(line, "\t", fixed = TRUE)[[1L]]
    if (length(cols) < 10L) next
    raw_chrom <- cols[1L]
    pos <- cols[2L]
    ref <- cols[4L]
    alt <- cols[5L]
    fmt <- cols[9L]
    sample_cols <- cols[10L:length(cols)]

    norm_chrom <- sub("^chr", "", raw_chrom)
    raw_chrom_of[[norm_chrom]] <- raw_chrom
    key <- paste(norm_chrom, pos, sep = ":")
    existing <- records[[key]]
    rec <- list(ref = ref, alt = alt, fmt = fmt, sample_cols = sample_cols)
    if (is.null(existing)) {
      records[[key]] <- list(rec)
    } else {
      records[[key]] <- c(existing, list(rec))
    }
  }

  kept_lines <- character(0)
  unmatched_rows <- list()
  ambiguous_rows <- list()

  for (i in seq_len(nrow(weights))) {
    w <- weights[i, , drop = FALSE]
    chrom <- w$chr
    pos <- w$pos
    effect <- w$effect_allele
    other <- w$other_allele
    pub_freq <- pub_freq_all[i]
    key <- paste(chrom, pos, sep = ":")

    cands <- records[[key]]
    if (is.null(cands)) cands <- list()

    # Step 1: allele set must match {effect_allele, other_allele}
    allele_matched <- Filter(
      function(c) (c$ref == effect && c$alt == other) || (c$ref == other && c$alt == effect),
      cands
    )

    # Step 2: drop uninformative records (monomorphic or missing DS)
    informative <- list()
    for (c in allele_matched) {
      af <- alt_freq_from_ds(c$fmt, c$sample_cols)
      if (is.na(af) || af <= MONOMORPHIC_AF_CUTOFF || af >= 1 - MONOMORPHIC_AF_CUTOFF) next
      obs_effect_freq <- if (c$alt == effect) af else (1 - af)
      informative[[length(informative) + 1L]] <- list(
        ref = c$ref,
        alt = c$alt,
        obs_effect_freq = obs_effect_freq
      )
    }

    out_chrom <- if (!is.null(raw_chrom_of[[chrom]])) raw_chrom_of[[chrom]] else chrom

    if (length(informative) == 0L) {
      w$reason <- "no_informative_matching_record"
      w$n_raw_candidates <- length(cands)
      unmatched_rows[[length(unmatched_rows) + 1L]] <- w
      next
    }

    if (length(informative) == 1L) {
      chosen <- informative[[1L]]
      kept_lines <- c(kept_lines, sprintf("%s\t%s\t%s\t%s", out_chrom, pos, chosen$ref, chosen$alt))
      next
    }

    # Step 4: multiple informative candidates -> pick closest to published freq if unambiguous
    diffs <- vapply(informative, function(x) abs(x$obs_effect_freq - pub_freq), numeric(1L))
    ord <- order(diffs)
    best <- informative[[ord[1L]]]
    if (diffs[ord[1L]] + TIE_MARGIN < diffs[ord[2L]]) {
      kept_lines <- c(kept_lines, sprintf("%s\t%s\t%s\t%s", out_chrom, pos, best$ref, best$alt))
    } else {
      cand_str <- paste(
        vapply(
          informative,
          function(x) sprintf("%s/%s obs_effect_freq=%.3f", x$ref, x$alt, x$obs_effect_freq),
          character(1L)
        ),
        collapse = "; "
      )
      w$candidates <- cand_str
      ambiguous_rows[[length(ambiguous_rows) + 1L]] <- w
    }
  }

  writeLines(kept_lines, con = opts$keep_out)

  if (length(unmatched_rows) > 0L) {
    unmatched_df <- do.call(rbind, unmatched_rows)
    write.csv(unmatched_df, file = opts$unmatched_out, row.names = FALSE)
  }

  if (length(ambiguous_rows) > 0L) {
    ambiguous_df <- do.call(rbind, ambiguous_rows)
    write.csv(ambiguous_df, file = opts$ambiguous_out, row.names = FALSE)
  }

  cat(sprintf("weights: %d\n", nrow(weights)))
  cat(sprintf("kept (unambiguous match): %d -> %s\n", length(kept_lines), opts$keep_out))
  cat(sprintf(
    "unmatched (not present / only noise or uninformative): %d -> %s\n",
    length(unmatched_rows),
    if (length(unmatched_rows) > 0L) opts$unmatched_out else "(none)"
  ))
  cat(sprintf(
    "ambiguous (needs a human look): %d -> %s\n",
    length(ambiguous_rows),
    if (length(ambiguous_rows) > 0L) opts$ambiguous_out else "(none)"
  ))

  if (length(ambiguous_rows) > 0L) {
    cat(
      sprintf("\nSTOP: resolve the ambiguous positions by hand before scoring -- see %s\n", opts$ambiguous_out),
      file = stderr()
    )
    quit(save = "no", status = 2L)
  }
}

main()

