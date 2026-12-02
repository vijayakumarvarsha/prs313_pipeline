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
#
# Checksum pinning (trust-on-first-use): the row count alone (314) can't catch an upstream
# content change that happens to keep the same row count. The first successful run writes a
# sha256 pin file (*.sha256) next to the download; every later run compares the freshly
# downloaded file's hash against that pin and STOPs on any mismatch, rather than silently
# proceeding on a changed upstream file. If PGS Catalog legitimately revises this scoring
# file and you've verified the new content, re-pin deliberately with REPIN=true.
# This is trust-on-first-use, not a guarantee of authenticity: it protects against the file
# changing *after* your first trusted run, not against a compromised or corrupted very-first
# download. If you want that guarantee too, verify the first pin's digest against a value you
# obtained independently (e.g. quoted on the PGS Catalog page itself) before trusting it.

set -euo pipefail

OUT_DIR=${OUT_DIR:?set OUT_DIR, e.g. OUT_DIR=./reference}
REPIN=${REPIN:-false}
URL="https://ftp.pgscatalog.org/scores/PGS000004/ScoringFiles/Harmonized/PGS000004_hmPOS_GRCh38.txt.gz"

mkdir -p "$OUT_DIR"
OUT="$OUT_DIR/PGS000004_hmPOS_GRCh38.txt.gz"
PIN_FILE="$OUT.sha256"

echo "fetching $URL ..."
curl -fSL "$URL" -o "$OUT"

echo "sanity-checking the download..."
gzip -t "$OUT" || { echo "STOP: downloaded file is not a valid gzip -- check the URL / try the manual download instructions above"; exit 1; }

n=$(gzip -dc "$OUT" | grep -vc "^#")
echo "data rows (incl. header): $n"
[[ "$n" -eq 314 ]] || { echo "STOP: expected 314 (1 header + 313 data rows), got $n -- PGS Catalog may have changed this file; do not proceed without checking what changed"; exit 1; }

sha256() { shasum -a 256 "$1" 2>/dev/null | awk '{print $1}' || sha256sum "$1" | awk '{print $1}'; }
digest=$(sha256 "$OUT")

if [[ "$REPIN" == "true" || ! -s "$PIN_FILE" ]]; then
  echo "$digest" > "$PIN_FILE"
  echo "pinned sha256 for future runs: $digest -> $PIN_FILE (commit this file alongside your reference/ setup for reproducibility)"
else
  pinned=$(cat "$PIN_FILE")
  if [[ "$digest" != "$pinned" ]]; then
    echo "STOP: downloaded file's sha256 ($digest) does not match the pinned value ($pinned) in $PIN_FILE."
    echo "  PGS Catalog's harmonized file for PGS000004 has changed since it was last pinned, despite"
    echo "  still having $n rows -- do not proceed without reviewing what changed. If this is a"
    echo "  deliberate, verified upstream revision, re-run with REPIN=true to accept the new pin."
    exit 1
  fi
  echo "sha256 matches pinned value in $PIN_FILE: OK"
fi

echo "done: $OUT (+ $PIN_FILE)"
