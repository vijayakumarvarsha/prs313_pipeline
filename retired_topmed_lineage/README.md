# Retired: TopMed-BGEN extraction lineage

This is the original approach to PRS313 extraction -- pulling the 313 target positions out of
the Confluence/TopMed-imputed BGEN release, one chunk at a time (229 chunks, ~62.5GB unzipped,
only one chunk on disk at a time) -- before the project switched to the simpler, better
-performing approach this pipeline now uses (self-imputing against a pre-combined
GLACIER+ICICLE dataset directly, see `../README.md`).

Recovered 2026-11-27 before the source folder was cleared -- this was the last surviving copy
anywhere (an earlier copy lived in a GitHub repo that has since been deleted). Kept here purely
as a historical/methodology record, not part of the active pipeline.

- `extract_prs313_variants.sh` -- the chunk-at-a-time BGEN extraction script
- `run_prs313_extract.sbatch` -- SLURM wrapper
- `score_prs313.R` -- scoring script for this lineage's output
- `PRS313_GRCh38_ranges_bed1.txt` -- extraction ranges (plain 313 positions, no surrogates --
  predates the surrogate-SNP work)
- `PRS313_weights_GRCh38_retired.csv` -- weights file for this lineage (same content the active
  pipeline's `build_weights_and_ranges.R` now derives fresh from the public PGS Catalog source).
  Named `_retired` deliberately: the active pipeline generates its own, regenerable
  `reference/PRS313_weights_GRCh38.csv` (gitignored) -- the two must never be confused.
