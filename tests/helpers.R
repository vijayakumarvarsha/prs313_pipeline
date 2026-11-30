# Shared helpers for the integration-style tests in this directory. Each test_*.R file
# runs the real script as a subprocess against small synthetic fixtures (no real sample
# data), then checks stdout/exit status/output files with check()/check_true() from
# testthat_free_runner.R.
#
# Assumes it is run with the repo root as the working directory (e.g.
# `Rscript tests/testthat_free_runner.R` from the repo root).

pipeline_root <- normalizePath(".")

run_rscript <- function(script_rel_path, args) {
  script_path <- file.path(pipeline_root, script_rel_path)
  # Resolve Rscript via R.home() rather than PATH -- the subprocess's inherited PATH
  # doesn't always include the directory Rscript itself was launched from.
  rscript_bin <- file.path(R.home("bin"), "Rscript")
  res <- suppressWarnings(system2(
    rscript_bin, shQuote(c(script_path, args)),
    stdout = TRUE, stderr = TRUE
  ))
  status <- attr(res, "status")
  list(output = paste(res, collapse = "\n"), status = if (is.null(status)) 0L else status)
}
