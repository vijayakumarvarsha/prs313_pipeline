# Integration test for scripts/build_comparison_table.R: synthetic 2-group (Asian/Black)
# cohort with one sample missing a score (dropped) and a separate bad-ethnicity case.

tmp <- tempfile("comparison_test_")
dir.create(tmp)

prs313_path <- file.path(tmp, "prs313.sscore")
asian_path <- file.path(tmp, "asian_scores.csv")
black_path <- file.path(tmp, "black_scores.csv")
metadata_path <- file.path(tmp, "metadata.csv")
out_path <- file.path(tmp, "out.csv")

writeLines(
  c(
    "#IID\tALLELE_CT\tNAMED_ALLELE_DOSAGE_SUM\tSCORE1_AVG\tSCORE1_SUM",
    "CA1_CA1\t612\t200\t0.001\t1.0",
    "CA2_CA2\t612\t200\t0.001\t2.0",
    "CA3_CA3\t612\t200\t0.001\t3.0",
    "CA4_CA4\t612\t200\t0.001\t4.0"
    # CA5 intentionally absent -- should be dropped as "missing a score"
  ),
  prs313_path
)
writeLines(c("sample_id,genome_wide_score_sum", "CA1,10", "CA2,20"), asian_path)
writeLines(c("sample_id,genome_wide_score_sum", "CA3,30", "CA4,40"), black_path)
writeLines(
  c(
    "sample_id,ethnicity",
    "CA1,Asian",
    "CA2,Asian",
    "CA3,Black",
    "CA4,Black",
    "CA5,Asian"
  ),
  metadata_path
)

result <- run_rscript("scripts/build_comparison_table.R", c(
  "--prs313", prs313_path,
  "--group", paste0("Asian:", asian_path, ":PGS005349"),
  "--group", paste0("Black:", black_path, ":PGS005379"),
  "--metadata", metadata_path,
  "--out", out_path
))

check("exits cleanly (status 0) with one sample missing a score", result$status, 0L)
check_true("warns about the 1 dropped sample (CA5)", grepl("WARNING: 1 samples missing", result$output))

df <- read.csv(out_path, stringsAsFactors = FALSE)
check("writes exactly 4 samples (CA5 dropped)", nrow(df), 4L)
check("rows sorted by ethnicity then sample_id", df$sample_id, c("CA1", "CA2", "CA3", "CA4"))

check("CA1 (Asian) prs313 z-score is -1 (low end of [1,2])",
      df$prs313_z_within_ethnicity[df$sample_id == "CA1"], -1)
check("CA2 (Asian) prs313 z-score is +1 (high end of [1,2])",
      df$prs313_z_within_ethnicity[df$sample_id == "CA2"], 1)
check("CA1 (Asian) ethnicity-specific z-score is -1 (low end of [10,20])",
      df$ethnicity_specific_z_within_ethnicity[df$sample_id == "CA1"], -1)
check("CA3 (Black) prs313 z-score is -1 (low end of [3,4])",
      df$prs313_z_within_ethnicity[df$sample_id == "CA3"], -1)
check("CA4 (Black) ethnicity-specific z-score is +1 (high end of [30,40])",
      df$ethnicity_specific_z_within_ethnicity[df$sample_id == "CA4"], 1)
check("CA1/CA2 carry the Asian group's PGS id", unique(df$ethnicity_specific_pgs_id[df$ethnicity == "Asian"]), "PGS005349")
check("CA3/CA4 carry the Black group's PGS id", unique(df$ethnicity_specific_pgs_id[df$ethnicity == "Black"]), "PGS005379")

# Second case: an ethnicity in the metadata with no matching --group -> STOP, exit 2
bad_metadata_path <- file.path(tmp, "bad_metadata.csv")
writeLines(c("sample_id,ethnicity", "CA1,Asian", "CA3,Unknown"), bad_metadata_path)

bad_result <- run_rscript("scripts/build_comparison_table.R", c(
  "--prs313", prs313_path,
  "--group", paste0("Asian:", asian_path, ":PGS005349"),
  "--metadata", bad_metadata_path,
  "--out", file.path(tmp, "bad_out.csv")
))
check("exits with status 2 for an ethnicity with no matching --group", bad_result$status, 2L)
check_true("STOP message names the unmatched ethnicity", grepl("STOP.*Unknown", bad_result$output))

unlink(tmp, recursive = TRUE)
