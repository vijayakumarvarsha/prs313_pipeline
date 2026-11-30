# Integration test for scripts/resolve_duplicate_variants.R against synthetic
# (non-real) weights + VCF-row fixtures covering all five resolution outcomes
# documented in the script's header comment.

tmp <- tempfile("resolve_test_")
dir.create(tmp)

weights_path <- file.path(tmp, "weights.csv")
vcf_tsv_path <- file.path(tmp, "all_positions.tsv")
keep_out <- file.path(tmp, "keep.tsv")
unmatched_out <- file.path(tmp, "unmatched.csv")
ambiguous_out <- file.path(tmp, "ambiguous.csv")

# weighted positions:
#   pos 100 -- single informative match                -> kept
#   pos 200 -- no VCF record at all                     -> unmatched
#   pos 300 -- two informative candidates, clear winner  -> kept (best)
#   pos 400 -- two informative candidates, within 0.05   -> ambiguous
#   pos 500 -- one candidate, but monomorphic (AF ~ 0)   -> unmatched
writeLines(
  c(
    "chr,pos,effect_allele,other_allele,weight,published_effect_allele_freq,variant_type,ambiguous_AT_CG",
    "1,100,A,G,0.1,0.55,SNP,no",
    "1,200,A,G,0.1,0.50,SNP,no",
    "1,300,A,G,0.1,0.50,SNP,no",
    "1,400,C,T,0.1,0.50,SNP,no",
    "1,500,A,G,0.1,0.50,SNP,no"
  ),
  weights_path
)

writeLines(
  c(
    # pos 100: REF=G ALT=A (other/effect order), DS = 1.0, 1.4 -> af = 0.6 -> obs_effect_freq 0.6
    "chr1\t100\t.\tG\tA\t.\t.\t.\tGT:DS\t0/1:1.000\t0/1:1.400",
    # pos 300, candidate 1: REF=G ALT=A, DS = 1.0, 1.0 -> af 0.5 -> obs_effect_freq 0.5 (diff 0.0)
    "chr1\t300\t.\tG\tA\t.\t.\t.\tGT:DS\t0/1:1.000\t0/1:1.000",
    # pos 300, candidate 2: REF=A ALT=G, DS = 1.8, 1.8 -> af(alt=G) 0.9 -> obs_effect_freq(A) 0.1 (diff 0.4)
    "chr1\t300\t.\tA\tG\t.\t.\t.\tGT:DS\t0/1:1.800\t0/1:1.800",
    # pos 400, candidate 1: REF=T ALT=C, DS = 1.0, 1.0 -> af 0.5 -> obs_effect_freq 0.5 (diff 0.00)
    "chr1\t400\t.\tT\tC\t.\t.\t.\tGT:DS\t0/1:1.000\t0/1:1.000",
    # pos 400, candidate 2: REF=C ALT=T, DS = 0.92, 0.92 -> af(alt=T) 0.46 -> obs_effect_freq(C) 0.54 (diff 0.04)
    "chr1\t400\t.\tC\tT\t.\t.\t.\tGT:DS\t0/1:0.920\t0/1:0.920",
    # pos 500: REF=G ALT=A, DS = 0, 0 -> af 0.0 -> monomorphic, dropped as uninformative
    "chr1\t500\t.\tG\tA\t.\t.\t.\tGT:DS\t0/1:0.000\t0/1:0.000"
  ),
  vcf_tsv_path
)

result <- run_rscript("scripts/resolve_duplicate_variants.R", c(
  "--weights", weights_path,
  "--vcf-tsv", vcf_tsv_path,
  "--keep-out", keep_out,
  "--unmatched-out", unmatched_out,
  "--ambiguous-out", ambiguous_out
))

check("exits with status 2 when an ambiguous position remains", result$status, 2L)

kept <- readLines(keep_out)
check("keeps exactly 2 unambiguous positions (100 and 300)", length(kept), 2L)
check_true("preserves the original 'chr'-prefixed chromosome in kept output",
           all(grepl("^chr1\t", kept)))
check_true("pos 100 kept with its single informative candidate (G/A)",
           any(grepl("^chr1\t100\tG\tA$", kept)))
check_true("pos 300 kept with the candidate closest to the published frequency (G/A)",
           any(grepl("^chr1\t300\tG\tA$", kept)))

unmatched <- read.csv(unmatched_out, stringsAsFactors = FALSE)
check("flags exactly 2 positions as unmatched (200 and 500)", nrow(unmatched), 2L)
check_true("pos 200 (no VCF record) is unmatched with 0 raw candidates",
           unmatched$n_raw_candidates[unmatched$pos == 200] == 0L)
check_true("pos 500 (monomorphic) is unmatched despite having 1 raw candidate",
           unmatched$n_raw_candidates[unmatched$pos == 500] == 1L)

ambiguous <- read.csv(ambiguous_out, stringsAsFactors = FALSE)
check("flags exactly 1 position as ambiguous (400, candidates within 0.05)", nrow(ambiguous), 1L)
check("the ambiguous position is 400", ambiguous$pos[1L], 400L)

unlink(tmp, recursive = TRUE)
