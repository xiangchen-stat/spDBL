#!/bin/bash
# Copyright (c) 2026 Xiang Chen. Part of the spDBL R package.
# SPDX-License-Identifier: MIT

# Do two versions of spDBL give the same results? Installs both git refs
# into job-local libraries, runs benchmarks/compare_versions.R on each and
# compares them. The refs default to origin/main (old) and HEAD (new):
#   SPDBL_COMPARE_OLD=origin/main SPDBL_COMPARE_NEW=HEAD \
#     bash benchmarks/hoffman2/submit.sh compare_versions
# Results go to $SPDBL_WORK/compare-versions/<job id>/ (comparison.txt).
#SBATCH --job-name=spdbl-compare
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=3:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --output=spdbl-%x.%j.log
set -eo pipefail
. benchmarks/hoffman2/env.sh
OLD=${SPDBL_COMPARE_OLD:-origin/main}
NEW=${SPDBL_COMPARE_NEW:-HEAD}
WORK_TMP=$(mktemp -d "${TMPDIR:-/tmp}/spdbl-compare.XXXXXX")
trap 'rm -rf "$WORK_TMP"' EXIT
OUT=$SPDBL_WORK/compare-versions/${SLURM_JOB_ID:-interactive}
mkdir -p "$OUT"
for v in old new; do
  if [ "$v" = old ]; then ref=$OLD; else ref=$NEW; fi
  mkdir -p "$WORK_TMP/$v/src" "$WORK_TMP/$v/lib" "$WORK_TMP/$v/cache"
  git archive "$ref" | tar -x -C "$WORK_TMP/$v/src"
  R CMD INSTALL --no-test-load --library="$WORK_TMP/$v/lib" "$WORK_TMP/$v/src"
  echo "$v: $ref ($(git rev-parse --short "$ref"))" | tee -a "$OUT/refs.txt"
  R_USER_CACHE_DIR=$WORK_TMP/$v/cache Rscript benchmarks/compare_versions.R run \
    "$WORK_TMP/$v/lib" "$OUT/$v.rds" "$WORK_TMP/$v/work"
done
Rscript benchmarks/compare_versions.R compare "$OUT/old.rds" "$OUT/new.rds" | tee "$OUT/comparison.txt"
