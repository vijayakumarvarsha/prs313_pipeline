#!/usr/bin/env Rscript
# Build the PRS313-vs-ancestry-specific-PRS comparison table across ancestry groups.
#
# Joins:
#   - PRS313 scores: an .sscore file (SCORE1_SUM column), produced by score_self_imputed.sh / add_surrogates.sh
#   - Ancestry-specific scores: one genome_wide_score_sum CSV per ancestry group, produced by
#     sum_ancestry_scores.R (e.g. PGS005349 for Asian-ancestry, PGS005379 for African-ancestry)
#   - Sample metadata CSV with sample_id,ethnicity columns
#
# Both raw scores are z-scored within each ancestry group using population SD.
#
# Usage:
#   Rscript scripts/build_comparison_table.R \
#     --prs313 prs313_final_scores_with_surrogates.sscore \
#     --group Asian:asian_scores.csv:PGS005349 \
#     --group Black:black_scores.csv:PGS005379 \
#     --metadata cohort_metadata.csv \
#     --out prs313_vs_ancestry_comparison.csv

options(scipen = 999)

parse_group <- function(spec) {
  parts <- strsplit(spec, ":", fixed = TRUE)[[1L]]
  if (length(parts) != 3L || any(!nzchar(parts))) {
    stop(sprintf("--group must be label:scores_file:pgs_id, got: '%s'", spec), call. = FALSE)
  }
  list(label = parts[1L], scores_file = parts[2L], pgs_id = parts[3L])
}

parse_args <- function(args) {
  opts <- list(prs313 = NULL, groups = list(), metadata = NULL, out = NULL)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      cat(paste(
        "Usage: Rscript build_comparison_table.R --prs313 SSCORE --group LABEL:CSV:PGS_ID [--group ...] --metadata CSV --out CSV",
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

    if (key == "prs313") opts$prs313 <- val
    else if (key == "group") opts$groups[[length(opts$groups) + 1L]] <- parse_group(val)
    else if (key == "metadata") opts$metadata <- val
    else if (key == "out") opts$out <- val
    else stop("Unknown argument: --", key, call. = FALSE)
    i <- i + 1L
  }
  for (nm in c("prs313", "metadata", "out")) {
    if (is.null(opts[[nm]]) || !nzchar(opts[[nm]])) {
      stop("Missing required argument --", nm, call. = FALSE)
    }
  }
  if (length(opts$groups) == 0L) {
    stop("At least one --group label:scores_file:pgs_id argument is required", call. = FALSE)
  }
  opts
}

read_sscore <- function(path, id_col = "#IID", score_col = "SCORE1_SUM") {
  df <- read.delim(
    path,
    sep = "\t",
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  sample_id <- sub("_.*$", "", df[[id_col]])
  setNames(as.numeric(df[[score_col]]), sample_id)
}

read_genome_wide <- function(path) {
  df <- read.csv(
    path,
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = ""
  )
  sample_id <- sub("_.*$", "", df$sample_id)
  setNames(as.numeric(df$genome_wide_score_sum), sample_id)
}

pstdev <- function(x) {
  sqrt(mean((x - mean(x))^2))
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))

  prs313 <- read_sscore(opts$prs313)
  group_scores <- list()
  group_pgs_id <- list()
  group_order <- character(0)

  for (g in opts$groups) {
    group_scores[[g$label]] <- read_genome_wide(g$scores_file)
    group_pgs_id[[g$label]] <- g$pgs_id
    if (!(g$label %in% group_order)) group_order <- c(group_order, g$label)
  }

  meta <- read.csv(
    opts$metadata,
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    comment.char = ""
  )

  bad_eth <- setdiff(unique(meta$ethnicity), group_order)
  if (length(bad_eth) > 0L) {
    idx <- which(meta$ethnicity %in% bad_eth)[1L]
    cat(sprintf(
      "STOP: sample %s has ethnicity '%s' with no matching --group (groups given: %s)\n",
      meta$sample_id[idx],
      meta$ethnicity[idx],
      paste(sort(group_order), collapse = ", ")
    ))
    quit(save = "no", status = 2L)
  }

  prs_vals <- unname(prs313[meta$sample_id])
  anc_vals <- vapply(
    seq_len(nrow(meta)),
    function(i) {
      val <- group_scores[[meta$ethnicity[i]]][meta$sample_id[i]]
      if (length(val) == 0L) NA_real_ else unname(val)
    },
    numeric(1L)
  )
  pgs_ids <- unname(unlist(group_pgs_id[meta$ethnicity]))

  missing_idx <- is.na(prs_vals) | is.na(anc_vals)
  if (any(missing_idx)) {
    cat(sprintf(
      "WARNING: %d samples missing a score and will be dropped: %s\n",
      sum(missing_idx),
      paste(meta$sample_id[missing_idx], collapse = ", ")
    ))
  }

  keep <- !missing_idx
  df <- data.frame(
    sample_id = meta$sample_id[keep],
    ethnicity = meta$ethnicity[keep],
    prs313_raw = prs_vals[keep],
    prs313_z_within_ethnicity = NA_real_,
    ethnicity_specific_pgs_id = pgs_ids[keep],
    ethnicity_specific_raw = anc_vals[keep],
    ethnicity_specific_z_within_ethnicity = NA_real_,
    stringsAsFactors = FALSE
  )

  for (eth in group_order) {
    idx <- which(df$ethnicity == eth)
    if (length(idx) == 0L) next

    for (col in c("prs313_raw", "ethnicity_specific_raw")) {
      vals <- df[[col]][idx]
      m <- mean(vals)
      s <- pstdev(vals)
      z <- if (s > 0) (vals - m) / s else rep(0.0, length(vals))
      z_col <- sub("_raw$", "_z_within_ethnicity", col)
      df[[z_col]][idx] <- z
    }
  }

  ord <- order(df$ethnicity, df$sample_id)
  df <- df[ord, , drop = FALSE]

  write.table(df, file = opts$out, sep = ",", row.names = FALSE, col.names = TRUE, quote = FALSE)

  counts <- paste(
    vapply(group_order, function(eth) sprintf("%d %s", sum(df$ethnicity == eth), eth), character(1L)),
    collapse = ", "
  )
  cat(sprintf("wrote %s: %d samples (%s)\n", opts$out, nrow(df), counts))
}

main()

