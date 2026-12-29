#!/bin/bash
#SBATCH -J hSieve
#SBATCH -p cmobic_cpu
#SBATCH --qos=priority
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 7-00:00:00
#SBATCH -o hSieve.%j.out

# hSieve: human-only FASTQ from PDX paired-end FASTQ. Nextflow head job.
# Clone hSieve into the project folder, run 00.SETUP.sh once, then from the
# project folder either submit it or run it directly:
#   sbatch ./hSieve/hSieve.sh [-p TAG] [-w] INPUT [WORK_DIR]
#   ./hSieve/hSieve.sh [-p TAG] [-w] INPUT [WORK_DIR]
# Outputs (./out, hSieve.<jobid>.out, .nextflow.log) go to the folder the
# script is started from, not to the hSieve folder.

set -eu

usage() {
    cat <<USAGE
Usage: sbatch ./hSieve/hSieve.sh [-p TAG] [-w] INPUT [WORK_DIR]
       ./hSieve/hSieve.sh [-p TAG] [-w] INPUT [WORK_DIR]

Write the human reads of PDX paired-end FASTQ, a BIC mapping file for them,
and a QC report to ./out. Start it from the project folder.

  INPUT     sample sheet: a BIC mapping file, or a CSV with the header
            sample,fastq_dir  or  sample,fastq[,fastq_2]
  WORK_DIR  work folder of the last run from this project folder, to resume
            it: /scratch/core001/bic/socci/HSieve/<YYYYMMDD_HHMMSS>
            Pairs that run finished are not mapped again. Without WORK_DIR
            every pair is mapped, in a new work folder.
  -p TAG    project tag, for out/FASTQ/Project_<TAG>    [NNNN]
  -w        publish FASTQ pairs whose reads do not agree with the species
            counts, and list them, instead of stopping
  -h        show this help
USAGE
}

if [ "${1:-}" = "--help" ]; then
    usage
    exit 0
fi

PROJECT=NNNN
ALLOW_WARNINGS=false
while getopts ":p:wh" arg; do
    case $arg in
        p) PROJECT=$OPTARG ;;
        w) ALLOW_WARNINGS=true ;;
        h) usage; exit 0 ;;
        :) echo "-$OPTARG needs a value" >&2; usage >&2; exit 1 ;;
        *) echo "Unknown option: -$OPTARG" >&2; usage >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))

if [ $# -lt 1 ] || [ $# -gt 2 ]; then
    usage >&2
    exit 1
fi

if [[ ! "$PROJECT" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]]; then
    echo "Bad project tag: $PROJECT" >&2
    exit 1
fi

if [ ! -f "$1" ]; then
    echo "INPUT not found: $1" >&2
    exit 1
fi
INPUT=$(realpath "$1")

# Find the hSieve folder (PDIR). sbatch runs a copy of this script from the
# SLURM spool folder, so $0 only works when the script is run directly.
# Candidates, in order; the first one that holds conf/iris.config is used:
#   1. the folder of $0 (direct run)
#   2. SBATCH_SCRIPT_DIR (set by the ~/bin/sbatch wrapper)
#   3. the folder of the submitted script, from scontrol (plain sbatch)
is_hsieve_dir() {
    [ -n "$1" ] && [ -f "$1/conf/iris.config" ]
}

PDIR=$(dirname "$(readlink -f "$0")")
if ! is_hsieve_dir "$PDIR"; then
    PDIR=${SBATCH_SCRIPT_DIR:-}
fi
if ! is_hsieve_dir "$PDIR" && [ -n "${SLURM_JOB_ID:-}" ]; then
    SUBMITTED=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null \
        | sed -n 's/^ *Command=\([^ ]*\).*/\1/p' || true)
    PDIR=""
    if [ -n "$SUBMITTED" ]; then
        PDIR=$(dirname "$(readlink -f "$SUBMITTED")")
    fi
fi
if ! is_hsieve_dir "$PDIR"; then
    echo "Cannot find the hSieve folder (no conf/iris.config)." >&2
    echo "Set SBATCH_SCRIPT_DIR to the hSieve folder and resubmit." >&2
    exit 1
fi

if [ ! -x "$PDIR/bin/nextflow" ]; then
    echo "Nextflow is not installed in $PDIR/bin." >&2
    echo "Run: $PDIR/00.SETUP.sh" >&2
    exit 1
fi

# shellcheck source=conf/ENV.sh
source "$PDIR/conf/ENV.sh"
# The tools, for the two small steps that run in this job
# shellcheck source=conf/TOOLS.sh
source "$PDIR/conf/TOOLS.sh"
if [ -n "${2:-}" ]; then
    if [ ! -d "$2" ]; then
        echo "WORK_DIR not found: $2" >&2
        exit 1
    fi
    NXF_WORK=$(realpath "$2")
    export NXF_WORK
fi

# Never write to the node's /tmp: head job temp files go to node-local
# /localscratch. A new folder per run (mktemp), so this works both via sbatch
# and when run directly, where SLURM_JOB_ID is unset or belongs to the
# interactive session. No automatic cleanup; the folder is left for manual
# removal.
mkdir -p /localscratch/soccin/hSieve
NXF_LOCAL_TMP=$(mktemp -d -p /localscratch/soccin/hSieve head_XXXXXX)
export TMPDIR=$NXF_LOCAL_TMP
export NXF_OPTS="$NXF_OPTS -Djava.io.tmpdir=$NXF_LOCAL_TMP"

HSIEVE_VERSION=$(git -C "$PDIR" describe --always --dirty 2>/dev/null || echo unknown)

echo "HSIEVE=$PDIR ($HSIEVE_VERSION)"
echo "INPUT=$INPUT"
echo "NXF_WORK=$NXF_WORK"
echo "TMPDIR=$TMPDIR"

OUTDIR=$PWD/out
RUNLOG=$OUTDIR/runlog
STAMP=$(date +%Y%m%d_%H%M%S)
mkdir -p "$RUNLOG"

# Nextflow publishes only files that are in the current work folder. A
# finished pair taken from another work folder would be missing in ./out, and
# the run would still exit 0. So -resume, which continues the last run started
# from this folder, is given only together with the work folder of that run.
RESUME=()
if [ -n "${2:-}" ]; then
    LAST_WORK=$(sed -n 's/^work  *//p' "$RUNLOG/cmd.sh.log" 2>/dev/null \
        | tail -n 1)
    if [ -n "$LAST_WORK" ] && [ ! "$LAST_WORK" -ef "$NXF_WORK" ]; then
        echo "Cannot resume in $NXF_WORK:" >&2
        echo "the last run from this folder used $LAST_WORK" >&2
        echo "Give that folder, or none to map every pair again." >&2
        exit 1
    fi
    RESUME=(-resume)
fi

# -f: the copy of a read-only sheet is read-only too
if [ ! "$INPUT" -ef "$RUNLOG/$(basename "$INPUT")" ]; then
    cp -f "$INPUT" "$RUNLOG/"
fi

CMD=("$PDIR/bin/nextflow" run "$PDIR/main.nf"
    -c "$PDIR/conf/genome_hg38_mm39.config"
    -c "$PDIR/conf/iris.config"
    -params-file "$PDIR/conf/params.yaml"
    --input "$INPUT"
    --project "$PROJECT"
    --allow_warnings "$ALLOW_WARNINGS"
    --outdir "$OUTDIR"
    -with-trace "$RUNLOG/trace_$STAMP.txt"
    -with-report "$RUNLOG/report_$STAMP.html"
    -with-timeline "$RUNLOG/timeline_$STAMP.html"
    "${RESUME[@]}")

{
    echo "date      $(date '+%F %T')"
    echo "hsieve    $PDIR ($HSIEVE_VERSION)"
    echo "folder    $PWD"
    echo "input     $INPUT"
    echo "work      $NXF_WORK"
    printf 'command  '
    printf ' %q' "${CMD[@]}"
    printf '\n\n'
} >> "$RUNLOG/cmd.sh.log"

RC=0
"${CMD[@]}" || RC=$?

# Every output FASTQ of units.csv must be in ./out. The name columns are
# counted from the end, because the paths before them can hold commas.
if [ "$RC" -eq 0 ]; then
    MISSING=()
    [ -s "$RUNLOG/units.csv" ] || MISSING+=("$RUNLOG/units.csv")
    while read -r file; do
        [ -f "$OUTDIR/FASTQ/Project_$PROJECT/$file" ] || MISSING+=("$file")
    done < <(awk -F, 'NR > 1 {
        print "Sample_" $1 "/" $(NF - 2)
        print "Sample_" $1 "/" $(NF - 1)
    }' "$RUNLOG/units.csv")
    if [ "${#MISSING[@]}" -gt 0 ]; then
        echo "ERROR: the run finished, but these files are not in ./out:" >&2
        printf '  %s\n' "${MISSING[@]}" >&2
        echo "Do not use ./out. Run again without WORK_DIR." >&2
        RC=1
    fi
fi

# COLLECT writes this file in every run that finishes; it is empty when there
# is nothing to report.
if [ "$RC" -eq 0 ] && [ -s "$RUNLOG/warnings.txt" ]; then
    echo
    echo "WARNING: published, but the reads do not agree with the counts:"
    cat "$RUNLOG/warnings.txt"
fi
exit "$RC"
