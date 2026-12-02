#!/bin/bash -l
# SLURM batch job: run extract_prs313_variants.sh on the compute nodes.
#
# What we learned: some nodes cannot see /rds/prj (the project storage). A job told to START in an /rds
# folder fails at launch with no log (exit 0:53). So this file:
#   - starts in your HOME (visible everywhere) and writes its logs there,
#   - then checks for /rds itself and STOPS with a clear message in the log if this node cannot see it.
#
# Submit from your HOME folder, pinned to a node you have shown can see /rds. No --chdir/
# --output/--error is set here (SBATCH directives can't read shell variables, so a path
# can't be parameterized there) -- submitting from ~ means SLURM's own defaults (submission
# directory, slurm-%j.out there) already satisfy "starts in HOME and writes logs there":
#   cd ~
#   sbatch -w <node-name> --export=ALL,PROJ=<your-rds-project-path>,KEEP=test_patient.txt,TMPDIR=<your-rds-project-path>/scratch,OUT=<your-rds-project-path>/out_one <your-rds-project-path>/run_prs313_extract.sbatch
#
# Look at the log:   tail -n 20 ~/slurm-<jobnumber>.out      (replace <jobnumber> with the number)
# Resume after any stop: submit the same command again; finished chunks are skipped.

#SBATCH --job-name=prs313_extract
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00

echo "job started: $(date)"
echo "host: $(hostname)"

PROJ=${PROJ:?set PROJ to your rds project path, e.g. /rds/prj/<your-project-code>/<your-analysis-dir>}

# 1. can this node see the project storage at all?
if [[ ! -d "$PROJ" ]]; then
  echo "STOP: this node ($(hostname)) cannot see $PROJ."
  echo "Resubmit pinned to a node that can (sbatch -w NODE_NAME ...) or ask KCL support which nodes mount /rds/prj."
  exit 3
fi
cd "$PROJ" || { echo "STOP: cannot enter $PROJ"; exit 3; }

# 2. load PLINK 2 before strict mode, then refuse to continue without it
module load plink2/2.00a5.10-gcc-13.2.0
command -v plink2 >/dev/null 2>&1 || { echo "STOP: plink2 not found after module load"; exit 1; }

# 3. now be strict
set -uo pipefail
umask 077
plink2 --version

export TMPDIR="${TMPDIR:-$PROJ/scratch}"
mkdir -p "$TMPDIR"

KEEP=${KEEP:-keep303.txt} bash extract_prs313_variants.sh
status=$?

echo "job finished: $(date) (extraction exit code $status)"
exit $status
