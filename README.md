# PRS313 Pipeline

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A parameterized pipeline for computing the 313-variant breast cancer polygenic risk score (PRS313; Mavaddat et al., 2019 / [PGS000004](https://www.pgscatalog.org/score/PGS000004/)) on GRCh38 from 1000 Genomes self-imputed genotype dosages, designed for SLURM HPC environments. Also includes an optional workflow for computing and comparing ancestry-specific genome-wide polygenic scores.

## Highlights

- **Dosage-based duplicate/allele resolution**: `resolve_duplicate_variants.R` disambiguates multi-record or padded-indel VCF positions by computing allele frequency directly from `FORMAT:DS` dosages and comparing it against the published effect-allele frequency, flagging true ties (within 0.05) for manual review instead of guessing.
- **Zero-dependency R**: every `.R` script uses base R only (no CRAN packages), including its own hand-rolled `--flag value` CLI arg parser, so the pipeline runs unmodified on any HPC login node.
- **External-tool orchestration**: coordinates `bcftools`, `plink2`, `7z`, and SLURM array jobs across a multi-stage extract → resolve → score workflow (plus an optional surrogate-substitution step), with resource tiers scaled to cohort size.
- **Tested**: `tests/` carries synthetic-fixture integration tests for the three pure-logic scoring/joining scripts (duplicate resolution, ancestry-score summation, and the final comparison table), runnable with base R only — see [Testing](#testing).

## Directory Structure

```text
prs313_pipeline/
├── reference/                         # (setup scripts generate weights and ranges files here;
│                                      # an optional, user-supplied surrogate lookup file can
│                                      # also live here -- see "Optional: LD-Proxy Surrogates")
├── scripts/
│   ├── fetch_pgs_weights.sh           # Download harmonized GRCh38 PGS000004 weights
│   ├── build_weights_and_ranges.R     # Generate plain/surrogate weights CSVs & bcftools ranges
│   ├── subset_cohort.sh               # Step 0: subset combined source VCFs to a cohort keep-list
│   ├── extract_chr.sh                 # Step 2: decrypt and extract PRS313 regions for one chr
│   ├── run_extract.sbatch             # SLURM array wrapper (chr 1–22) for extract_chr.sh
│   ├── score_self_imputed.sh          # Step 3: concat, resolve duplicates, and primary plink2 score
│   ├── resolve_duplicate_variants.R   # Dosage-based duplicate/allele resolver
│   ├── run_score.sbatch               # SLURM wrapper for score_self_imputed.sh
│   ├── add_surrogates.sh              # Step 4: dynamic LD-proxy surrogate substitution & rescore
│   ├── run_add_surrogates.sbatch      # SLURM wrapper for add_surrogates.sh
│   ├── make_plink_score_file.sh       # Convert weights CSV to plink2 --score format
│   ├── score_ancestry_wide_chr.sh     # Score one chromosome for a genome-wide ancestry PGS
│   ├── sum_ancestry_scores.R          # Sum per-chromosome ancestry PGS outputs
│   └── build_comparison_table.R       # Join and within-ancestry z-score PRS313 vs ancestry PGS
├── results/
│   ├── icicle_full_cohort_prs313.sscore   # Full ICICLE cohort PRS313 scores (3,126 samples)
│   ├── glacier_full_cohort_prs313.sscore  # Full GLACIER cohort PRS313 scores (4,525 samples)
│   └── icicle_asian_black_prs313.sscore   # ICICLE Asian & Black subset scores (116 samples)
├── reports/
│   ├── PRS313_project_summary.pdf
│   ├── PRS313_reconstruction_report.pdf
│   └── ancestry_specific_pgs_sources.md   # Documentation for PGS005349 (Asian) & PGS005379 (African)
├── retired_topmed_lineage/                # Archived TopMed BGEN extraction scripts (not active)
├── tests/                                 # Synthetic-fixture tests for the pure-logic R scripts
└── README.md
```

`results/` holds individual-level sample scores and is gitignored -- it's not part of the published repo.

## Testing

```bash
Rscript tests/testthat_free_runner.R
```

Runs synthetic-fixture integration tests (no real sample data, no external binaries) against `resolve_duplicate_variants.R`, `sum_ancestry_scores.R`, and `build_comparison_table.R`. The shell scripts that call `bcftools`/`plink2`/SLURM aren't covered here; validate those with the "test chromosome 1 first" step in the scoring workflow below.

## Requirements

- **CLI tools**: `bcftools`, `tabix` (`htslib`), `plink2`, `7z` (`p7zip`), `curl`
- **R**: `Rscript` (uses base R only; no external R packages required)
- **HPC scheduler**: SLURM (for `.sbatch` wrappers; underlying `.sh` and `.R` scripts can also be run interactively)

## Setup: Reference Weights and Extraction Ranges

Run once from an environment with internet access (e.g., a login node or local workstation) to download the harmonized PGS000004 file and build the pipeline's reference files:

```bash
BASE=/path/to/prs313_pipeline

OUT_DIR="$BASE/reference" bash "$BASE/scripts/fetch_pgs_weights.sh"
Rscript "$BASE/scripts/build_weights_and_ranges.R" \
  --raw-pgs "$BASE/reference/PGS000004_hmPOS_GRCh38.txt.gz" \
  --out-dir "$BASE/reference"
```

`fetch_pgs_weights.sh` checks the downloaded row count (314) and, from the first successful run onward, pins and verifies the file's sha256 against `reference/PGS000004_hmPOS_GRCh38.txt.gz.sha256` -- a row-count match alone wouldn't catch an upstream content change that keeps the same row count. Commit that `.sha256` file so later runs (yours or a collaborator's) detect if PGS Catalog's harmonized file for PGS000004 ever changes; re-run with `REPIN=true` only after deliberately verifying a legitimate upstream revision.

This generates two files in `reference/`:

| File | Description |
| :--- | :--- |
| `PRS313_weights_GRCh38.csv` | Plain 313-position GRCh38 weights, published frequencies, and variant types. Also carries an `ambiguous_AT_CG` column flagging A/T and C/G SNPs -- **informational only, not used to filter or resolve anything in this pipeline.** Allele identity for self-imputed scoring is instead resolved unambiguously by matching VCF REF/ALT directly against `{effect_allele, other_allele}` (`resolve_duplicate_variants.R`), which works regardless of AT/CG status since there is no cross-platform strand-flip risk within one self-imputed cohort. The flag is provided for analysts who later harmonize these weights against a *different*, externally-genotyped or separately-imputed dataset, where strand ambiguity is a real concern. |
| `PRS313_ranges_GRCh38.txt` | 313 `bcftools -R` extraction regions (exact positions for SNPs; padded `[pos - 2, pos + max_allele_len + 1]` windows for indels to accommodate VCF left-alignment differences). |

### Optional: LD-Proxy Surrogates

The pipeline runs end to end on the plain 313-position files above. A **surrogate lookup file** is an optional add-on for recovering positions that turn out to be genuinely missing in a given cohort, by substituting a known LD-proxy SNP (from TopMed) in place of an unobserved original position. It is **not included in this repo** -- it's an internally-curated file specific to whoever is running the pipeline, and isn't ours to redistribute. The pipeline runs fully without it; nothing defaults to it, and no fixed filename or path is assumed anywhere in the scripts.

If you have (or build) your own surrogate lookup file, it's a tab-separated file with one row per original PRS313 position, with these columns:

| Column | Description |
| :--- | :--- |
| `chr`, `pos_b38` | The original PRS313 position (GRCh38). |
| `reference_allele`, `effect_allele` | The original position's alleles. |
| `topmed_id` | The original position's identifier in TopMed, if present there. |
| `topmed_surrogate` | The chosen LD-proxy surrogate's identifier, as `chr:pos:ref:alt` (GRCh38). Left blank for positions with no surrogate. |
| `surrogate_effect_allele_freq` | The surrogate SNP's own effect-allele frequency (never the original position's). |

Point `build_weights_and_ranges.R` at it with `--lookup /path/to/your_lookup.tsv` to additionally generate:

| File | Description |
| :--- | :--- |
| `PRS313_weights_with_surrogates.csv` | The 313 original rows plus one row per usable surrogate, each carrying the original locus's weight and the surrogate SNP's own alleles and allele frequency. |
| `PRS313_ranges_with_surrogates.txt` | `bcftools -R` extraction regions (same convention as above, extended to the surrogate positions). |

Then set `WITH_SURROGATES=true` (Step 2) and `LOOKUP=/path/to/your_lookup.tsv` (Step 4) as shown below to use it for a cohort run.

## Input Conventions

- **Keep-lists**: Must contain **one column** of doubled sample IDs matching the VCF sample naming convention (e.g. `CA1393_CA1393`), with no header and one sample per line. `subset_cohort.sh` validates this format and exits with an error if any line does not match `X_X`.
  ```bash
  awk '{print $1"_"$1}' sample_ids.txt > reference/keep_lists/my_cohort.keep
  ```
- **Path parameterization**: All pipeline scripts read `BASE` (the repository root) and `DIR` (the cohort working directory) from environment variables passed via `--export=ALL,...` or the shell environment rather than hardcoding cohort paths.

## PRS313 Scoring Workflow

### Step 0: Subset Combined Source VCFs

Subset per-chromosome source genotype VCFs (`<SRC_PREFIX>_chr{1..22,X}.vcf.gz`) to the target cohort before imputation:

```bash
KEEP_LIST="$BASE/reference/keep_lists/my_cohort.keep" \
SRC_DIR="/path/to/combined_geno_vcfs" \
OUT_DIR="/path/to/cohort_subset_vcfs" \
  bash "$BASE/scripts/subset_cohort.sh"
```

Set `SRC_PREFIX` if the source VCF filenames do not start with `glacier_icicle_gsa`.

### Step 1: 1000G Phase 3 v5 Imputation (Helmholtz Server)

Upload the subsetted per-chromosome VCFs from `$OUT_DIR` to the Helmholtz Munich Imputation Server (1000G Phase 3 v5, GRCh38). Download the resulting `chr_N.zip` files into a cohort working directory (`$DIR`) and store the decryption password in `$DIR/.helmholtz_zip_password` with restricted permissions and no trailing newline:

```bash
umask 077
printf '%s' 'ZIP_PASSWORD' > "$DIR/.helmholtz_zip_password"
```

### Step 2: Extract PRS313 (+ Optional Surrogate) Positions

Extract the 313 target regions from each encrypted `chr_N.zip` (autosomes 1–22):

```bash
# Test chromosome 1 first
sbatch --array=1 \
  --export=ALL,BASE="$BASE",DIR="$DIR" \
  "$BASE/scripts/run_extract.sbatch"

# Submit remaining autosomes
sbatch --array=2-22 \
  --export=ALL,BASE="$BASE",DIR="$DIR" \
  "$BASE/scripts/run_extract.sbatch"
```

This writes `extract_chr{1..22}.vcf.gz` (with plain numeric chromosome names `1`–`22`) into `$DIR/extracted/`.

To also extract the 17 LD-proxy surrogate positions, so that Step 4 has genotype records to pull from (requires `reference/PRS313_ranges_with_surrogates.txt` -- see [Optional: LD-Proxy Surrogates](#optional-ld-proxy-surrogates)), add `WITH_SURROGATES=true` to `--export` on both commands above:

```bash
sbatch --array=1-22 \
  --export=ALL,BASE="$BASE",DIR="$DIR",WITH_SURROGATES=true \
  "$BASE/scripts/run_extract.sbatch"
```

### Step 3: Concatenate, Resolve Duplicates, and Primary Scoring

Concatenate all 22 extracted chromosomes, resolve multi-record or padded-indel positions against the plain 313 weights using dosage-derived allele frequencies (`resolve_duplicate_variants.R`), and score with `plink2`:

```bash
sbatch --export=ALL,BASE="$BASE",DIR="$DIR" \
  "$BASE/scripts/run_score.sbatch"
```

Key outputs in `$DIR/extracted/`:
- `prs313_self_imputed_scores.sscore` — primary PRS313 scores (`SCORE1_SUM` is the raw weighted sum).
- `unmatched_weights.csv` — weighted positions with no informative matching VCF record in this cohort.
- `ambiguous_positions.csv` — written only if multiple informative candidates tie within 0.05 of the published frequency (the script halts with exit code 2 for manual review).

### Step 4 (Optional): Dynamic Surrogate Substitution and Rescoring

Skip this step entirely if you don't have a surrogate lookup file -- the Step 3 `.sscore` is the final result. This step requires Step 2 to have been run with `WITH_SURROGATES=true` (so the 17 surrogate positions were actually extracted).

Apply LD-proxy surrogates conditionally for whichever positions in `$DIR/extracted/unmatched_weights.csv` have a surrogate defined in your lookup file, then rescore:

```bash
sbatch --export=ALL,BASE="$BASE",DIR="$DIR",LOOKUP="/path/to/your_lookup.tsv" \
  "$BASE/scripts/run_add_surrogates.sbatch"
```

Only missing original positions are substituted (preventing double-counting if both an original variant and its surrogate are present in a cohort). Final scores are written to:

```text
$DIR/extracted/prs313_final_scores_with_surrogates.sscore
```

If no unmatched positions have an available surrogate, this step exits cleanly without modifying scores and the Step 3 `.sscore` file is final.

### SLURM Resource Tiers

Default `.sbatch` directives target large cohorts (`16G`, `1h`). Override on the command line for smaller runs:

| Cohort Size | Memory | Wall Time | Example Override |
| :--- | :--- | :--- | :--- |
| Small (`<= 100` samples) | `8G` | `00:15:00` | `sbatch --mem=8G --time=00:15:00 ...` |
| Medium (`<= 500` samples) | `16G` | `00:30:00` | `sbatch --mem=16G --time=00:30:00 ...` |
| Large (`> 500` samples) | `16G` | `01:00:00` | *(default)* |

## Ancestry-Specific Genome-Wide PGS Comparison

For comparing PRS313 against ancestry-matched genome-wide PGS Catalog scores (see [ancestry_specific_pgs_sources.md](reports/ancestry_specific_pgs_sources.md) for score provenance):

1. **Score each chromosome per ancestry group** against a tab-separated `ID A1 WEIGHT` file (`ID` formatted as `chr:pos`):
   ```bash
   DIR="$DIR" \
   SCORE_FILE="/path/to/ancestry_pgs_score_file.txt" \
   ZIPPASS_FILE="$DIR/.helmholtz_zip_password" \
   OUT_PREFIX="$DIR/ancestry_group" \
   SAMPLES="$BASE/reference/keep_lists/ancestry_group.keep" \
     bash "$BASE/scripts/score_ancestry_wide_chr.sh" "$CHR"
   ```
2. **Sum per-chromosome scores across autosomes**:
   ```bash
   Rscript "$BASE/scripts/sum_ancestry_scores.R" \
     --prefix "$DIR/ancestry_group" \
     --chroms 1-22 \
     --out "$DIR/ancestry_group_scores.csv"
   ```
3. **Build the comparison table** (joins PRS313 and ancestry-specific scores, computing within-ancestry z-scores using population standard deviation). Pass whichever `.sscore` is final for this cohort -- `prs313_final_scores_with_surrogates.sscore` if Step 4 was run, otherwise `prs313_self_imputed_scores.sscore` from Step 3:
   ```bash
   Rscript "$BASE/scripts/build_comparison_table.R" \
     --prs313 "$DIR/extracted/prs313_self_imputed_scores.sscore" \
     --group "Asian:$DIR/asian_scores.csv:PGS005349" \
     --group "Black:$DIR/black_scores.csv:PGS005379" \
     --metadata "/path/to/sample_metadata.csv" \
     --out "$DIR/prs313_vs_ancestry_comparison.csv"
   ```
   `sample_metadata.csv` must have `sample_id,ethnicity` columns where `ethnicity` values match the labels supplied to `--group`.
