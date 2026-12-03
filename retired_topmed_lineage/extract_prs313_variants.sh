#!/usr/bin/env bash
# Pull the 313 PRS313 positions for the people in a keep list out of a TopMed-imputed
# cohort zip, one chunk at a time.
#
# Why one chunk at a time: the zip holds 229 BGEN chunks (62.5 GB unzipped). Only one chunk
# (a few hundred MB) is on disk at any moment; the output is one small VCF per chunk.
#
# Status: control flow tested with a stub PLINK on 15 Oct 2026. NOT yet run with the real
# plink2 on the real data. Run ONE named chunk first (CHUNK=..., see below).
#
# Settings (all environment variables, all optional except KEEP in practice):
#   KEEP=keep303.txt      people to keep (one "FID IID" per line, same IDs as the .sample file)
#   CHUNK=<name>          only this chunk, e.g. CHUNK=cohort_gsa_topmed_chr1_5 (use for the test)
#   OUT=<folder>          output folder. Default: a new dated folder. Re-use a folder to RESUME.
#   ZIP, RANGES, TMPDIR   input zip, interval file, scratch folder
#   PLINK_MEM=<MiB>       optional: cap PLINK's workspace (adds --memory). Check the log says "reserving N MiB".
#   BENIGN_REGEX=<regex>  text in PLINK's message that means "this chunk had none of the
#                         positions" (that is fine). Check the real wording on a known-empty chunk.
#
# Examples:
#   CHUNK=cohort_gsa_topmed_chr1_5 KEEP=keep303.txt bash extract_prs313_variants.sh   # test
#   KEEP=keep303.txt bash extract_prs313_variants.sh                                   # all
#
# Exit code: 0 = every chunk was ok or legitimately empty. 2 = at least one chunk FAILED
# (see FAILED_chunks.txt in the output folder). 1 = could not start.

set -uo pipefail
umask 077   # files you create are readable only by you (individual-level data)

ZIP=${ZIP:?set ZIP to the path of your cohort's TopMed-imputed zip (e.g. /rds/prj/<your-project-code>/cohort_gsa_imp.zip)}
RANGES=${RANGES:-PRS313_GRCh38_ranges_bed1.txt}      # chr, start, end (1-based)
KEEP=${KEEP:-}
CHUNK=${CHUNK:-}
BENIGN_REGEX=${BENIGN_REGEX:-'no variants remaining|all variants (were |are )?(excluded|removed)|error: no variants'}
WORK=${TMPDIR:-$HOME/prs313_work}
OUT=${OUT:-$HOME/prs313_vcf_$(date +%Y%m%d_%H%M%S)}

# ---- pre-flight checks: fail loudly BEFORE doing 229 chunks of nothing --------
command -v plink2 >/dev/null || { echo "STOP: plink2 not found. Did 'module load plink2/...' work?"; exit 1; }
command -v unzip  >/dev/null || { echo "STOP: unzip not found"; exit 1; }
[[ -r "$ZIP" ]]    || { echo "STOP: cannot read $ZIP"; exit 1; }
[[ -r "$RANGES" ]] || { echo "STOP: cannot read $RANGES"; exit 1; }
EXPECT_N=""
if [[ -n "$KEEP" ]]; then
  [[ -r "$KEEP" ]] || { echo "STOP: cannot read keep file $KEEP"; exit 1; }
  EXPECT_N=$(grep -c . "$KEEP")
  echo "keep file: $EXPECT_N people"
fi

mkdir -p "$WORK" "$OUT"
chmod 700 "$WORK" "$OUT"
# never leave a chunk, or PLINK's converted copy of it, behind. PLINK 2 converts each BGEN into
# its own .pgen/.pvar/.psam files for ALL ~3,100 people before filtering; they are deleted at the
# end of a normal run but stay behind if PLINK is interrupted, so they must only ever sit in scratch.
trap 'rm -f "$WORK"/*.bgen "$WORK"/*.sample "$WORK"/*-temporary.* "$WORK"/*.pgen "$WORK"/*.pvar "$WORK"/*.psam' EXIT
echo "scratch: $WORK"
echo "output:  $OUT"

# chromosomes that actually carry a weight (chunks on other chromosomes are skipped)
awk '{print $1}' "$RANGES" | sort -u > "$WORK/chroms_with_weights.txt"

# list every .bgen inside the zip (works without a password)
unzip -Z1 "$ZIP" | grep '\.bgen$' | sort > "$WORK/chunks.txt"
if [[ -n "$CHUNK" ]]; then
  grep -E "(^|/)${CHUNK}\.bgen$" "$WORK/chunks.txt" > "$WORK/chunks_sel.txt"
  mv "$WORK/chunks_sel.txt" "$WORK/chunks.txt"
  [[ -s "$WORK/chunks.txt" ]] || { echo "STOP: no chunk named $CHUNK in the zip"; exit 1; }
fi
echo "chunks to process: $(wc -l < "$WORK/chunks.txt")"

FAILED="$OUT/FAILED_chunks.txt"
: > "$FAILED"
n_ok=0; n_none=0; n_skip=0; n_fail=0; n_prev=0

fail() { echo "FAILED $1 ($2)"; echo "$1 $2" >> "$FAILED"; n_fail=$((n_fail+1)); rm -f "$OUT/$1.vcf" "$WORK/$1.vcf"; }

# fd 3 carries the chunk list so that no command inside the loop can eat it
while IFS= read -r f <&3; do
  base=$(basename "$f" .bgen)
  chr=$(echo "$base" | sed -E 's/.*_chr([0-9XYM]+)_[0-9]+$/\1/')

  if ! grep -qx "$chr" "$WORK/chroms_with_weights.txt"; then
    echo "skip $base (no weights on chr$chr)"; n_skip=$((n_skip+1)); continue
  fi
  if [[ -f "$OUT/$base.done" ]]; then
    echo "already done $base"; n_prev=$((n_prev+1)); continue
  fi

  s="${f%.bgen}.sample"
  # unzip this chunk and its sample file only. Exit 1 from unzip is a warning, >1 is an error
  unzip -o -j -q "$ZIP" "$f" "$s" -d "$WORK" < /dev/null
  rc=$?
  if [[ $rc -gt 1 ]]; then fail "$base" "unzip exit $rc"; rm -f "$WORK/$base.bgen" "$WORK/$base.sample"; continue; fi

  keep_args=()
  [[ -n "$KEEP" ]] && keep_args=(--keep "$KEEP")
  mem_args=()
  [[ -n "${PLINK_MEM:-}" ]] && mem_args=(--memory "$PLINK_MEM")

  # STEP 1 of 3 per chunk: convert the BGEN and keep only the 313 positions, for EVERYONE.
  # Documented behaviour (PLINK 2 "input" page): --bgen with nothing but --out is a plain
  # conversion and does not allow filters, so the filter run needs an output command: --make-pgen.
  # Order PLINK applies things: import -> --set-all-var-ids -> --extract -> --keep -> output.
  plink2 --bgen "$WORK/$base.bgen" ref-first \
         --sample "$WORK/$base.sample" \
         --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 23 missing \
         --extract bed1 "$RANGES" \
         --make-pgen \
         --threads 2 ${mem_args[@]+"${mem_args[@]}"} \
         --out "$WORK/$base.sub" < /dev/null > "$OUT/$base.stdout" 2>&1
  prc=$?

  if [[ $prc -ne 0 ]]; then
    # plink2 failed. Only a message that says "no variants" counts as legitimately empty.
    if grep -qiE "$BENIGN_REGEX" "$OUT/$base.stdout"; then
      echo "none $base (no PRS313 positions in this chunk)"
      n_none=$((n_none+1)); touch "$OUT/$base.done"
    else
      fail "$base" "step 1 plink2 exit $prc: $(tail -n 2 "$OUT/$base.stdout" | tr '\n' ' ')"
    fi
  elif [[ ! -s "$WORK/$base.sub.pgen" || ! -s "$WORK/$base.sub.pvar" || ! -s "$WORK/$base.sub.psam" ]]; then
    fail "$base" "step 1 plink2 exit 0 but the .pgen/.pvar/.psam set is incomplete"
  else
    # STEP 2 of 3: from the small fileset keep only the wanted people and write a VCF.
    # --pfile <prefix> reads <prefix>.pgen + .pvar + .psam. id-paste=iid writes the individual ID only.
    plink2 --pfile "$WORK/$base.sub" \
           ${keep_args[@]+"${keep_args[@]}"} \
           --export vcf vcf-dosage=DS-force id-paste=iid \
           --threads 2 \
           --out "$WORK/$base" < /dev/null > "$OUT/$base.export.stdout" 2>&1
    erc=$?
    if [[ $erc -ne 0 || ! -s "$WORK/$base.vcf" ]]; then
      fail "$base" "step 2 plink2 exit $erc: $(tail -n 2 "$OUT/$base.export.stdout" | tr '\n' ' ')"
    else
      nsamp=$(grep -m1 '^#CHROM' "$WORK/$base.vcf" | awk -F'\t' '{print NF-9}')
      if [[ -n "$EXPECT_N" && "$nsamp" -ne "$EXPECT_N" ]]; then
        fail "$base" "VCF has $nsamp people, keep list has $EXPECT_N"
      else
        # STEP 3 of 3: allele frequencies over everyone (aggregate numbers only) for the R letter check
        plink2 --pfile "$WORK/$base.sub" --freq --threads 2 \
               --out "$WORK/$base.all" < /dev/null > "$OUT/$base.all.stdout" 2>&1
        mv "$WORK/$base.vcf" "$OUT/$base.vcf"
        [[ -f "$WORK/$base.all.afreq" ]] && mv "$WORK/$base.all.afreq" "$OUT/$base.all.afreq"
        echo "ok   $base ($nsamp people, $(grep -vc '^#' "$OUT/$base.vcf") variants)"
        n_ok=$((n_ok+1)); touch "$OUT/$base.done"
      fi
    fi
  fi

  # remove this chunk and everything PLINK made from it (converted copy, temporary files, log)
  rm -f "$WORK/$base".* "$WORK/$base"-temporary.*
done 3< "$WORK/chunks.txt"

# ---- summary ------------------------------------------------------------------
echo
echo "summary: ok=$n_ok  none=$n_none  skipped=$n_skip  already_done=$n_prev  FAILED=$n_fail"
echo "VCF files with variants: $(ls -1 "$OUT"/*.vcf 2>/dev/null | wc -l)"

cat "$OUT"/*.vcf 2>/dev/null | grep -v '^#' \
  | awk '{c=$1; sub(/^chr/,"",c); n[c]++} END{for(k in n) print k, n[k]}' | sort -k1,1 > "$WORK/got.txt"
awk '{print $1}' "$RANGES" | sort | uniq -c | awk '{print $2, $1}' | sort -k1,1 > "$WORK/expect.txt"
echo "variants per chromosome (extracted / positions in the weights file):"
join -a2 -e 0 -o 0,1.2,2.2 "$WORK/got.txt" "$WORK/expect.txt" | awk '{printf "  chr%s  %s / %s\n",$1,$2,$3}'
echo "total extracted: $(awk '{s+=$2} END{print s+0}' "$WORK/got.txt") of $(grep -c . "$RANGES")"
echo "(a full run with every chunk should be close to the total; indels may not match)"

if [[ $n_fail -gt 0 ]]; then
  echo "SOME CHUNKS FAILED. See $FAILED. Do NOT score from this folder until they are fixed."
  exit 2
fi
