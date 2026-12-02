#!/usr/bin/env Rscript
# Derive PRS313 GRCh38 weights and extraction ranges from:
#   1. The raw harmonized PGS Catalog scoring file for PGS000004 (downloaded by fetch_pgs_weights.sh).
#   2. [OPTIONAL, --lookup] A 313-row lookup recording TopMed presence and up to 17 LD-proxy
#      surrogate SNPs with their own allele frequencies. This is an internally-curated file,
#      not included in the public repo (see .gitignore) -- supply your own copy, at any
#      path, to use this feature. See "Optional: LD-Proxy Surrogates" in README.md for the
#      expected columns.
#
# Outputs written to --out-dir (always):
#   - PRS313_weights_GRCh38.csv            (313 rows)
#   - PRS313_ranges_GRCh38.txt             (313 tab-separated rows: chr, start, end for bcftools -R)
#
# Outputs written to --out-dir (only when --lookup is supplied):
#   - PRS313_weights_with_surrogates.csv   (330 rows: 313 + 17 surrogates)
#   - PRS313_ranges_with_surrogates.txt    (330 tab-separated rows: chr, start, end for bcftools -R)
#
# Usage:
#   # plain 313-position weights/ranges only (no surrogate dependency):
#   Rscript scripts/build_weights_and_ranges.R \
#     --raw-pgs reference/PGS000004_hmPOS_GRCh38.txt.gz \
#     --out-dir reference
#
#   # also generate the surrogate-inclusive files, if you have your own lookup file:
#   Rscript scripts/build_weights_and_ranges.R \
#     --raw-pgs reference/PGS000004_hmPOS_GRCh38.txt.gz \
#     --lookup /path/to/your_surrogate_lookup.tsv \
#     --out-dir reference

options(scipen = 999)

parse_args <- function(args) {
  opts <- list(raw_pgs = NULL, lookup = NULL, out_dir = NULL)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[i]
    if (arg %in% c("-h", "--help")) {
      cat(paste(
        "Usage: Rscript build_weights_and_ranges.R --raw-pgs PATH --lookup PATH --out-dir DIR",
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

    if (key == "raw-pgs") opts$raw_pgs <- val
    else if (key == "lookup") opts$lookup <- val
    else if (key == "out-dir") opts$out_dir <- val
    else stop("Unknown argument: --", key, call. = FALSE)
    i <- i + 1L
  }
  for (nm in c("raw_pgs", "out_dir")) {
    if (is.null(opts[[nm]]) || !nzchar(opts[[nm]])) {
      stop("Missing required argument --", gsub("_", "-", nm), call. = FALSE)
    }
  }
  opts
}

read_raw_pgs <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  lines <- readLines(con, warn = FALSE)
  lines <- lines[!grepl("^#", lines)]
  tc <- textConnection(lines)
  on.exit(close(tc), add = TRUE)
  df <- read.delim(
    tc,
    sep = "\t",
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  bad <- !nzchar(df$hm_chr) | !nzchar(df$hm_pos)
  if (any(bad)) {
    idx <- which(bad)[1L]
    stop(sprintf("STOP: row %d missing hm_chr/hm_pos", idx), call. = FALSE)
  }
  df
}

classify_variants <- function(effect_allele, other_allele) {
  is_snp <- nchar(effect_allele) == 1L & nchar(other_allele) == 1L
  variant_type <- ifelse(is_snp, "SNP", "indel")
  # ambiguous_AT_CG is informational metadata only -- nothing in this pipeline filters or
  # resolves on it. Allele identity for self-imputed scoring is instead resolved
  # unambiguously by matching VCF REF/ALT directly against {effect_allele, other_allele}
  # (resolve_duplicate_variants.R), which is correct regardless of AT/CG status since
  # there's no cross-platform strand-flip risk within one self-imputed cohort. It's kept
  # here for analysts who later harmonize these weights against a different, externally
  # genotyped or separately imputed dataset, where strand ambiguity is a real concern.
  ambiguous <- ifelse(
    (effect_allele == "A" & other_allele == "T") |
      (effect_allele == "T" & other_allele == "A") |
      (effect_allele == "C" & other_allele == "G") |
      (effect_allele == "G" & other_allele == "C"),
    "yes",
    "no"
  )
  list(variant_type = variant_type, ambiguous_AT_CG = ambiguous)
}

build_plain_weights <- function(raw_df) {
  cls <- classify_variants(raw_df$effect_allele, raw_df$other_allele)
  data.frame(
    chr = raw_df$hm_chr,
    pos = raw_df$hm_pos,
    effect_allele = raw_df$effect_allele,
    other_allele = raw_df$other_allele,
    weight = raw_df$effect_weight,
    published_effect_allele_freq = raw_df$allelefrequency_effect,
    variant_type = cls$variant_type,
    ambiguous_AT_CG = cls$ambiguous_AT_CG,
    stringsAsFactors = FALSE
  )
}

build_surrogate_rows <- function(plain_df, lookup_path) {
  lookup <- read.delim(
    lookup_path,
    sep = "\t",
    colClasses = "character",
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  plain_keys <- paste(plain_df$chr, plain_df$pos, sep = ":")
  plain_weights_map <- setNames(plain_df$weight, plain_keys)

  rows <- vector("list", nrow(lookup))
  n_out <- 0L

  for (i in seq_len(nrow(lookup))) {
    surrogate_str <- trimws(lookup$topmed_surrogate[i])
    if (!nzchar(surrogate_str)) next

    orig_chr <- trimws(lookup$chr[i])
    orig_pos <- trimws(lookup$pos_b38[i])
    orig_key <- paste(orig_chr, orig_pos, sep = ":")
    if (!(orig_key %in% names(plain_weights_map))) {
      stop(
        sprintf(
          "STOP: lookup row's own position (%s, %s) isn't in the plain weights -- lookup table and raw PGS file have gone out of sync",
          orig_chr, orig_pos
        ),
        call. = FALSE
      )
    }
    orig_weight <- plain_weights_map[[orig_key]]

    surr_freq <- trimws(lookup$surrogate_effect_allele_freq[i])
    if (!nzchar(surr_freq)) {
      stop(
        sprintf(
          "STOP: no surrogate_effect_allele_freq recorded for %s -- add it to %s before proceeding, do not substitute the original position's frequency",
          surrogate_str, lookup_path
        ),
        call. = FALSE
      )
    }

    parts <- strsplit(sub("^chr", "", surrogate_str), ":", fixed = TRUE)[[1L]]
    if (length(parts) != 4L) {
      stop(sprintf("STOP: unexpected topmed_surrogate format: '%s'", surrogate_str), call. = FALSE)
    }
    s_chr <- parts[1L]
    s_pos <- parts[2L]
    s_ref <- parts[3L]
    s_alt <- parts[4L]

    cls <- classify_variants(s_alt, s_ref)
    n_out <- n_out + 1L
    rows[[n_out]] <- data.frame(
      chr = s_chr,
      pos = s_pos,
      effect_allele = s_alt,
      other_allele = s_ref,
      weight = orig_weight,
      published_effect_allele_freq = surr_freq,
      variant_type = cls$variant_type,
      ambiguous_AT_CG = cls$ambiguous_AT_CG,
      stringsAsFactors = FALSE
    )
  }

  if (n_out == 0L) {
    return(plain_df[0L, , drop = FALSE])
  }
  do.call(rbind, rows[seq_len(n_out)])
}

write_weights_csv <- function(df, path) {
  write.table(df, file = path, sep = ",", row.names = FALSE, col.names = TRUE, quote = FALSE)
}

write_ranges <- function(df, path) {
  # SNPs use exact single-position windows; indels are padded to
  # [pos - 2, pos + max(len(effect_allele), len(other_allele)) + 1]
  # to accommodate VCF left-alignment differences across callers.
  pos <- as.integer(df$pos)
  is_snp <- df$variant_type == "SNP"
  max_len <- pmax(nchar(df$effect_allele), nchar(df$other_allele))
  start <- ifelse(is_snp, pos, pos - 2L)
  end <- ifelse(is_snp, pos, pos + max_len + 1L)
  lines <- sprintf("%s\t%d\t%d", df$chr, start, end)
  writeLines(lines, con = path)
}

main <- function() {
  opts <- parse_args(commandArgs(trailingOnly = TRUE))
  dir.create(opts$out_dir, recursive = TRUE, showWarnings = FALSE)

  raw_df <- read_raw_pgs(opts$raw_pgs)
  if (nrow(raw_df) != 313L) {
    stop(sprintf("STOP: expected 313 raw PGS rows, got %d", nrow(raw_df)), call. = FALSE)
  }

  plain_df <- build_plain_weights(raw_df)
  plain_path <- file.path(opts$out_dir, "PRS313_weights_GRCh38.csv")
  write_weights_csv(plain_df, plain_path)
  cat(sprintf("wrote %s (%d rows)\n", plain_path, nrow(plain_df)))

  plain_ranges_path <- file.path(opts$out_dir, "PRS313_ranges_GRCh38.txt")
  write_ranges(plain_df, plain_ranges_path)
  cat(sprintf("wrote %s (%d rows)\n", plain_ranges_path, nrow(plain_df)))

  if (is.null(opts$lookup) || !nzchar(opts$lookup)) {
    cat("no --lookup supplied -- skipping surrogate-inclusive weights/ranges (pass --lookup to enable)\n")
    return(invisible(NULL))
  }

  surr_df <- build_surrogate_rows(plain_df, opts$lookup)
  if (nrow(surr_df) != 17L) {
    stop(
      sprintf(
        "STOP: expected 17 surrogate rows from the lookup table, got %d -- check %s",
        nrow(surr_df), opts$lookup
      ),
      call. = FALSE
    )
  }

  all_df <- rbind(plain_df, surr_df)
  surr_path <- file.path(opts$out_dir, "PRS313_weights_with_surrogates.csv")
  write_weights_csv(all_df, surr_path)
  cat(sprintf("wrote %s (%d rows)\n", surr_path, nrow(all_df)))

  ranges_path <- file.path(opts$out_dir, "PRS313_ranges_with_surrogates.txt")
  write_ranges(all_df, ranges_path)
  cat(sprintf("wrote %s (%d rows)\n", ranges_path, nrow(all_df)))
}

main()

