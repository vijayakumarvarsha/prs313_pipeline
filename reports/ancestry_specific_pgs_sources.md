# Ancestry-specific PGS scores used (Asian + Black subsets)

Documents the two ancestry-specific PGS Catalog scores used alongside PRS313 for an
ethnicity-specific comparison in an Asian/Black ancestry subset of a cohort. The
score files themselves (prepared on HPC scratch) are not committed anywhere -- see
[If this needs to be rebuilt](#if-this-needs-to-be-rebuilt) to regenerate them.

## PGS005349 — Asian-ancestry-evaluated breast cancer risk

- **Method**: SBayesRC (Tanha et al. 2026)
- **PGS Catalog publication**: PGP000771
- **Why this one**: of 5 ancestry-matched methods benchmarked in the same South-Asian UK
  Biobank evaluation cohort, PGS005349 had the best AUROC (0.693). Picked over East-Asian
  -trained alternatives because this cohort's "Asian" category is overwhelmingly South Asian.
- **Score file used**: `asian_PGS005349_score_file.txt` — 5,387,266 variants (tab-separated,
  columns `ID A1 WEIGHT`, variant ID = `chr:pos`), derived/reformatted from the PGS Catalog
  scoring file for local plink2 `--score` use.
- **Coverage achieved**: 5,326,186/5,387,266 positions matched (98.9%) in the Asian subset,
  after excluding 52,234 strand-ambiguous and 8,846 absent positions.

## PGS005379 — African-ancestry breast cancer risk

- **Method**: "Overall_Prop_M2" (Li et al. 2026)
- **PGS Catalog publication**: PGP000774
- **Why this one**: the newest/largest African-ancestry-trained score available (28,953
  individuals in the training set), for overall (not subtype-specific) breast cancer risk.
- **Score file used**: `black_PGS005379_score_file.txt` — 175,173 variants (same `ID A1 WEIGHT`
  format).
- **Coverage achieved**: 170,335/175,173 positions matched (97.2%) in the Black subset,
  after excluding 4,662 strand-ambiguous and 176 absent positions.

## Cohort keep-lists

- Each ethnicity was only scored against its own matching PGS (not cross-scored), per
  `score_ancestry_wide_chr.sh`'s own documented rationale — avoids wasted compute and avoids
  any risk of confusing which score applies to which sample.

## Result

Moderate correlation (Pearson r in the 0.5–0.6 range) between PRS313 and each ancestry-matched
score, consistent with PRS313 (developed/validated mainly in European-ancestry women) diverging
meaningfully from ancestry-matched scores for non-White samples.

## If this needs to be rebuilt

The two score files (`asian_PGS005349_score_file.txt`, `black_PGS005379_score_file.txt`) are
not committed anywhere — they were working files on HPC scratch. To redo this analysis for a
new cohort, re-download the harmonized scoring files for PGS005349 and PGS005379 from the PGS
Catalog (https://www.pgscatalog.org/score/PGS005349/ and .../PGS005379/) and reformat to the
`ID A1 WEIGHT` tab-separated form `score_ancestry_wide_chr.sh` expects (variant ID = `chr:pos`,
matching this pipeline's harmonized-GRCh38 convention).
