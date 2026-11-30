#!/usr/bin/env bash
# Build a plink2-format score file from a PRS313 weights CSV
# (this pipeline's reference/PRS313_weights_with_surrogates.csv).
# Pure text processing, no bioinformatics tools needed -- fine to run on the login node.
#
# Usage: bash make_plink_score_file.sh reference/PRS313_weights_with_surrogates.csv > prs313_score_file.txt
set -euo pipefail
W=${1:?usage: make_plink_score_file.sh PRS313_weights_GRCh38.csv}

# weights columns: chr,pos,effect_allele,other_allele,weight,published_effect_allele_freq,variant_type,ambiguous_AT_CG
# ID is built as chr:pos -- unique within the extracted 313-position subset, and plink2
# matches the effect allele against whichever of REF/ALT is actually present, so the ID
# does not need to encode allele order.
echo -e "ID\tA1\tWEIGHT"
awk -F, 'NR>1 {print $1":"$2"\t"$3"\t"$5}' "$W"
