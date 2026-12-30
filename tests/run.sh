#!/bin/bash
#
# run.sh -- run the unit tests of the scripts, all at the same time
#
# usage: TMPDIR=<folder> tests/run.sh
#
# The tests use made-up data and need no genome, no SLURM, and no Nextflow.
# samtools and Rscript must be on PATH, with testthat in the R library.
#

set -uo pipefail
cd "$(dirname "$(readlink -f "$0")")" || exit 1

LOGS=$(mktemp -d -p "${TMPDIR:?set TMPDIR}" hSieve_tests_XXXXXX)

NAMES=()
PIDS=()
for t in test_*.sh; do
    "./$t" > "$LOGS/$t" 2>&1 &
    NAMES+=("$t")
    PIDS+=("$!")
done
for t in test_*.R; do
    Rscript --no-init-file -e \
        "testthat::test_file('$t', reporter = 'check', stop_on_failure = TRUE)" \
        > "$LOGS/$t" 2>&1 &
    NAMES+=("$t")
    PIDS+=("$!")
done

RC=0
for i in "${!PIDS[@]}"; do
    if wait "${PIDS[$i]}"; then
        echo "ok    ${NAMES[$i]}"
    else
        echo "FAIL  ${NAMES[$i]}"
        cat "$LOGS/${NAMES[$i]}"
        RC=1
    fi
done
echo "logs in $LOGS"
exit "$RC"
