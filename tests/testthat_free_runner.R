#!/usr/bin/env Rscript
# Zero-dependency test runner (base R only, matching the pipeline's own "no external R
# packages" requirement). Sources each tests/test_*.R file, which registers checks via
# the check() helper below, and reports a pass/fail summary.
#
# Usage: Rscript tests/testthat_free_runner.R

.n_pass <- 0L
.n_fail <- 0L

check <- function(desc, actual, expected, tolerance = 1e-6) {
  ok <- isTRUE(all.equal(actual, expected, tolerance = tolerance))
  if (ok) {
    .n_pass <<- .n_pass + 1L
    cat(sprintf("  ok   %s\n", desc))
  } else {
    .n_fail <<- .n_fail + 1L
    cat(sprintf("  FAIL %s\n       expected: %s\n       actual:   %s\n",
                desc, paste(expected, collapse = ", "), paste(actual, collapse = ", ")))
  }
}

check_true <- function(desc, cond) check(desc, isTRUE(cond), TRUE)

test_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(test_dir, "helpers.R"))

test_files <- sort(list.files(test_dir, pattern = "^test_.*\\.R$", full.names = TRUE))

for (f in test_files) {
  cat(sprintf("== %s ==\n", basename(f)))
  source(f, local = new.env())
}

cat(sprintf("\n%d passed, %d failed\n", .n_pass, .n_fail))
if (.n_fail > 0L) quit(save = "no", status = 1L)
