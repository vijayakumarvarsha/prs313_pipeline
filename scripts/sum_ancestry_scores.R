#!/usr/bin/env Rscript
# Sum per-chromosome .sscore outputs from score_ancestry_wide_chr.sh into one genome-wide
# score per sample. plink2's SCORE1_SUM from each chromosome is additive across disjoint
# per-chromosome variant sets; ALLELE_CT is summed the same way for a coverage check.
#
# Usage:
#   Rscript scripts/sum_ancestry_scores.R --prefix <OUT_PREFIX> --chroms 1-22 --out final_scores.csv

options(scipen = 999)

parse_args <- function(args) {
  opts <- list(prefix = NULL, chroms = "1-22", out = NULL)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      cat("Usage: Rscript sum_ancestry_scores.R --prefix PREFIX [--chroms 1-22] --out CSV\n")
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

    if (key == "prefix") opts$prefix <- val
    else if (key == "chroms") opts$chroms <- val
    else if (key == "out") opts$out <- val
    else stop("Unknown argument: --", key, call. = FALSE)
    i <- i + 1L
  }
  for (nm in c("prefix", "out")) {
    if (is.null(opts[[nm]]) || !nzchar(opts[[nm]])) {
      stop("Missing required argument --", nm, call. = FALSE)
    }
  }
  opts
}

parse_chroms <- function(spec) {
  chroms <- character(0)
  for (part in strsplit(spec, ",", fixed = TRUE)[[1L]]) {
    part <- trimws(part)
    if (!nzchar(part)) next
    if (grepl("-", part, fixed = TRUE)) {
      bounds <- strsplit(part, "-", fixed = TRUE)[[1L]]
      if (length(bounds) != 2L) stop("Invalid chromosome range: ", part, call. = FALSE)
      chroms <- c(chroms, as.character(seq(as.integer(bounds[1L]), as.integer(bounds[2L]))))
    } else {
      chroms <- c(chroms, part)
    }
  }
  chroms
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))
  chroms <- parse_chroms(opts$chroms)

  chunks <- list()
  n_chrom_files <- 0L

  for (chr_ in chroms) {
    path <- sprintf("%s_chr%s.sscore", opts$prefix, chr_)
    if (!file.exists(path)) {
      cat(
        sprintf("WARNING: %s not found (0 weighted variants on this chromosome, or not yet run) -- skipping\n", path)
      )
      next
    }
    n_chrom_files <- n_chrom_files + 1L
    df <- read.delim(
      path,
      sep = "\t",
      colClasses = "character",
      stringsAsFactors = FALSE,
      check.names = FALSE,
      quote = "",
      comment.char = ""
    )
    if (nrow(df) == 0L) next
    chunks[[length(chunks) + 1L]] <- data.frame(
      sample_id = df[["#IID"]],
      score = as.numeric(df[["SCORE1_SUM"]]),
      allele_ct = as.numeric(df[["ALLELE_CT"]]),
      stringsAsFactors = FALSE
    )
  }

  if (n_chrom_files == 0L) {
    stop("STOP: no per-chromosome .sscore files found -- check --prefix/--chroms", call. = FALSE)
  }

  if (length(chunks) == 0L) {
    out_df <- data.frame(
      sample_id = character(0),
      genome_wide_score_sum = numeric(0),
      total_allele_ct = numeric(0),
      stringsAsFactors = FALSE
    )
  } else {
    combined <- do.call(rbind, chunks)
    summed <- rowsum(
      cbind(
        genome_wide_score_sum = combined$score,
        total_allele_ct = combined$allele_ct
      ),
      group = combined$sample_id,
      reorder = TRUE
    )
    out_df <- data.frame(
      sample_id = rownames(summed),
      genome_wide_score_sum = summed[, "genome_wide_score_sum"],
      total_allele_ct = summed[, "total_allele_ct"],
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }

  write.table(out_df, file = opts$out, sep = ",", row.names = FALSE, col.names = TRUE, quote = FALSE)
  cat(sprintf("wrote %s: %d samples, summed across %d chromosome files\n", opts$out, nrow(out_df), n_chrom_files))
}

main()

