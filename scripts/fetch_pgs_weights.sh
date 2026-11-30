#!/usr/bin/env bash
# Download the raw PGS Catalog scoring file for PGS000004 (PRS313, Mavaddat et al. 2018),
# harmonized to GRCh38. This is the one truly external input this pipeline needs that isn't
# already in reference/ -- it's public and versioned, so we fetch it rather than bundle a copy
# that could go stale.
#
# Usage:
#   OUT_DIR=/path/to/reference bash fetch_pgs_weights.sh
#
# Source: https://www.pgscatalog.org/score/PGS000004/
# If the automated download fails (e.g. no internet access from an HPC compute node -- this
# is a login-node/local-machine step, not something to run from a SLURM job), download manually
# from that page ("Harmonized Scoring File" -> GRCh38) and place the file at
# $OUT_DIR/PGS000004_hmPOS_GRCh38.txt.gz yourself.

set -euo pipefail

OUT_DIR=${OUT_DIR:?set OUT_DIR, e.g. OUT_DIR=./reference}
URL="https://ftp.pgscatalog.org/scores/PGS000004/ScoringFiles/Harmonized/PGS000004_hmPOS_GRCh38.txt.gz"

mkdir -p "$OUT_DIR"
OUT="$OUT_DIR/PGS000004_hmPOS_GRCh38.txt.gz"

echo "fetching $URL ..."
curl -fSL "$URL" -o "$OUT"

echo "sanity-checking the download..."
gzip -t "$OUT" || { echo "STOP: downloaded file is not a valid gzip -- check the URL / try the manual download instructions above"; exit 1; }

n=$(gzip -dc "$OUT" | grep -vc "^#")
echo "data rows (incl. header): $n"
[[ "$n" -eq 314 ]] || { echo "STOP: expected 314 (1 header + 313 data rows), got $n -- PGS Catalog may have changed this file; do not proceed without checking what changed"; exit 1; }

md5sum "$OUT" > "$OUT.md5" 2>/dev/null || md5 "$OUT" > "$OUT.md5"
echo "done: $OUT (+ .md5)"
