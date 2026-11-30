# Integration test for scripts/sum_ancestry_scores.R: two present per-chromosome
# .sscore fixtures and one deliberately missing chromosome (chr3), which should be
# skipped with a warning rather than failing the run.

tmp <- tempfile("sum_test_")
dir.create(tmp)
prefix <- file.path(tmp, "ancestry_group")
out_path <- file.path(tmp, "summed.csv")

sscore_header <- "#IID\tALLELE_CT\tNAMED_ALLELE_DOSAGE_SUM\tSCORE1_AVG\tSCORE1_SUM"
writeLines(c(sscore_header, "CA1_CA1\t100\t50\t0.01\t1.0", "CA2_CA2\t50\t20\t0.01\t0.5"),
           paste0(prefix, "_chr1.sscore"))
writeLines(c(sscore_header, "CA1_CA1\t200\t90\t0.01\t2.0", "CA2_CA2\t150\t60\t0.01\t1.5"),
           paste0(prefix, "_chr2.sscore"))
# chr3 deliberately not written -- script must skip it, not fail

result <- run_rscript("scripts/sum_ancestry_scores.R", c(
  "--prefix", prefix,
  "--chroms", "1-3",
  "--out", out_path
))

check("exits cleanly (status 0) with one chromosome file missing", result$status, 0L)
check_true("warns that chr3's file was not found", grepl("WARNING.*chr3.*not found", result$output))
check_true("reports summing across 2 chromosome files", grepl("summed across 2 chromosome files", result$output))

df <- read.csv(out_path, stringsAsFactors = FALSE)
df <- df[order(df$sample_id), ]
check("sums both samples' IDs", df$sample_id, c("CA1_CA1", "CA2_CA2"))
check("CA1's genome-wide score is the sum across chr1+chr2 (1.0 + 2.0)",
      df$genome_wide_score_sum[df$sample_id == "CA1_CA1"], 3.0)
check("CA2's genome-wide score is the sum across chr1+chr2 (0.5 + 1.5)",
      df$genome_wide_score_sum[df$sample_id == "CA2_CA2"], 2.0)
check("CA1's total allele count is the sum across chr1+chr2 (100 + 200)",
      df$total_allele_ct[df$sample_id == "CA1_CA1"], 300)
check("CA2's total allele count is the sum across chr1+chr2 (50 + 150)",
      df$total_allele_ct[df$sample_id == "CA2_CA2"], 200)

unlink(tmp, recursive = TRUE)
