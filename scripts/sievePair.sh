#!/bin/bash
#
# sievePair.sh -- one FASTQ pair of a PDX sample ==> human-only FASTQ
#
# bwa mem maps the pair to a hybrid human+mouse genome. Three consumers read
# its output at the same time, so no alignment file is written:
#
#   bwa mem --> tee --> species counter                          COUNTS
#                   |-> samtools stats                           STATS
#                   '-> samtools view -e FILTER --> samtools fastq   OUT_R1/R2
#
# bwa writes the records of a read pair next to each other, in input order.
# That is all three consumers need: nothing here is sorted or collated.
#
# Every step is its own background process, connected by named pipes, and
# the script checks the exit status of each one. Do not replace the pipes
# with "tee >(...)": the shell does not report a failure inside >(...).
#
# Temporary files go to a new folder in TMPDIR, which must be set.
#

set -euo pipefail
export LC_ALL=C

# Fixed, not an option: bwa sizes its batches by the thread count, and the
# insert-size estimate is made per batch, so another count can change
# alignments.
BWA_THREADS=8

INDEX=""
MPREFIX=""
SAMPLE=""
IN_R1=""
IN_R2=""
OUT_R1=""
OUT_R2=""
COUNTS=""
STATS=""
BWA_LOG="bwa.log"
DROP_UNMAPPED=0
ALLOW_WARNINGS=0

usage() {
    cat <<USAGE
usage: sievePair.sh -i INDEX -m PREFIX -s SAMPLE -1 IN_R1 -2 IN_R2
                    -a OUT_R1 -b OUT_R2 -c COUNTS -q STATS
                    [-l BWA_LOG] [-u] [-w]

Map one FASTQ pair to a hybrid human+mouse genome and write the read pairs
that do not touch a mouse contig.

  -i INDEX    bwa index of the hybrid genome
  -m PREFIX   prefix of the mouse contigs, e.g. MM39_
  -s SAMPLE   sample name, for the counts table
  -1, -2      input R1 and R2 FASTQ
  -a, -b      output R1 and R2 FASTQ (gzipped); must not exist
  -c COUNTS   output table, one row; written last, only on success
  -q STATS    output of samtools stats
  -l BWA_LOG  bwa's messages                        [$BWA_LOG]
  -u          drop pairs with both ends unmapped    [keep them]
  -w          when the reads written are not the reads the counter says the
              filter keeps, note it in COUNTS (column "warning") and go on,
              instead of failing
  -h          this message
USAGE
}

say() { echo "[sievePair $(date '+%F %T')] $*" >&2; }
die() { echo "[sievePair] ERROR: $*" >&2; exit 1; }

while getopts ":i:m:s:1:2:a:b:c:q:l:uwh" arg; do
    case $arg in
        i) INDEX=$OPTARG ;;
        m) MPREFIX=$OPTARG ;;
        s) SAMPLE=$OPTARG ;;
        1) IN_R1=$OPTARG ;;
        2) IN_R2=$OPTARG ;;
        a) OUT_R1=$OPTARG ;;
        b) OUT_R2=$OPTARG ;;
        c) COUNTS=$OPTARG ;;
        q) STATS=$OPTARG ;;
        l) BWA_LOG=$OPTARG ;;
        u) DROP_UNMAPPED=1 ;;
        w) ALLOW_WARNINGS=1 ;;
        h) usage; exit 0 ;;
        :) usage >&2; die "-$OPTARG requires an argument" ;;
        *) usage >&2; die "unknown option -$OPTARG" ;;
    esac
done
shift $((OPTIND - 1))

[ "$#" -eq 0 ] || { usage >&2; die "unexpected argument: $1"; }
for v in INDEX MPREFIX SAMPLE IN_R1 IN_R2 OUT_R1 OUT_R2 COUNTS STATS; do
    [ -n "${!v}" ] || { usage >&2; die "$v is not set"; }
done

[[ "$MPREFIX" =~ ^[A-Za-z0-9_]+$ ]] || die "bad mouse prefix: $MPREFIX"
[ -r "$IN_R1" ] || die "cannot read $IN_R1"
[ -r "$IN_R2" ] || die "cannot read $IN_R2"

# Output files have the names of the input files. An input staged as a link
# in the output folder would be overwritten through the link, so an output
# that exists in any form is an error.
for f in "$OUT_R1" "$OUT_R2" "$COUNTS" "$STATS"; do
    if [ -e "$f" ] || [ -L "$f" ]; then
        die "output exists, not overwriting: $f"
    fi
done

for tool in bwa samtools awk gzip; do
    command -v "$tool" >/dev/null || die "$tool is not on PATH"
done

[ -n "${TMPDIR:-}" ] || die "TMPDIR is not set"
WORK=$(mktemp -d -p "$TMPDIR" sievePair_XXXXXX)

#
# The filter tests a read's own contig and its mate's, so both ends of a pair
# are kept or dropped together. MAPQ plays no part.
#
FILTER="!(rname =~ \"^${MPREFIX}\" || mrname =~ \"^${MPREFIX}\")"
if [ "$DROP_UNMAPPED" -eq 1 ]; then
    FILTER="$FILTER && !(flag.unmap && flag.munmap)"
fi

#
# Count the reads of each class. A pair is human when every mapped end is on
# a human contig, mouse when every mapped end is on a mouse contig, ambiguous
# when it has one end on each, and unmapped when neither end maps.
#
# Each pair is judged once, from the primary record of read 1 and that
# record's mate fields, and counts as two reads. The last number is the reads
# the filter keeps, worked out from the same fields. It is a second copy of
# FILTER: change the two together.
#
count_species() {
    awk -F'\t' -v mp="$MPREFIX" -v dropu="$DROP_UNMAPPED" '
        function bit(f, b) { return int(f / b) % 2 }
        substr($0, 1, 1) == "@" { next }
        {
            f = $2
            if (bit(f, 256) || bit(f, 2048) || !bit(f, 64)) next

            mrname = ($7 == "=") ? $3 : $7
            on_mm = (index($3, mp) == 1)
            mate_on_mm = (index(mrname, mp) == 1)

            hs = 0; mm = 0
            if (!bit(f, 4)) { if (on_mm) mm = 1; else hs = 1 }
            if (!bit(f, 8)) { if (mate_on_mm) mm = 1; else hs = 1 }
            if (hs && mm)  cls = "ambiguous"
            else if (mm)   cls = "mouse"
            else if (hs)   cls = "human"
            else           cls = "unmapped"
            reads[cls] += 2

            keep = !(on_mm || mate_on_mm)
            if (dropu && bit(f, 4) && bit(f, 8)) keep = 0
            if (keep) kept += 2
        }
        END {
            printf "%d %d %d %d %d\n", reads["human"], reads["mouse"], \
                reads["ambiguous"], reads["unmapped"], kept
        }'
}

say "sample   $SAMPLE"
say "input    $IN_R1"
say "         $IN_R2"
say "filter   $FILTER"
say "tmp      $WORK"

#
# The stream. Each process opens the pipe it reads before the one it writes,
# so the opens cannot wait for each other in a circle. The consumers do not
# depend on each other either: a slow one makes tee wait, it cannot stop the
# others for good. If a consumer dies, tee gets SIGPIPE at its next write,
# then bwa does, and the other consumers see the end of the stream.
#
mkfifo "$WORK/sam" "$WORK/count" "$WORK/stats" "$WORK/filter" "$WORK/human"

NAMES=()
PIDS=()
started() { NAMES+=("$1"); PIDS+=("$!"); }

# Background processes of a script ignore Ctrl-C, so stop them by hand.
trap 'kill "${PIDS[@]}" 2>/dev/null || true; exit 143' INT TERM

bwa mem -t "$BWA_THREADS" "$INDEX" "$IN_R1" "$IN_R2" \
    > "$WORK/sam" 2> "$BWA_LOG" &
started "bwa mem"

tee "$WORK/count" "$WORK/stats" < "$WORK/sam" > "$WORK/filter" &
started "tee"

count_species < "$WORK/count" > "$WORK/counts.txt" &
started "species counter"

# -m 1: print the whole insert-size histogram. The default stops at 99% of
# the pairs, and histograms cut that way cannot be summed over the FASTQ
# pairs of a sample. hSieveReport.R applies the 99% rule after summing.
samtools stats -@ 1 -m 1 - < "$WORK/stats" > "$STATS" &
started "samtools stats"

samtools view -@ 1 -u --no-PG -e "$FILTER" - \
    < "$WORK/filter" > "$WORK/human" &
started "samtools view"

# samtools fastq skips secondary and supplementary records by default, and
# turns reverse-strand reads back to the orientation they were sequenced in.
# Reads that are neither read 1 nor read 2 would go to stdout; bwa mem writes
# none for paired input.
samtools fastq -@ 2 -n -c 6 -1 "$OUT_R1" -2 "$OUT_R2" \
    -s "$WORK/singletons.fastq" - < "$WORK/human" > "$WORK/other.fastq" &
started "samtools fastq"

#
# Wait for every process. The exit status is the signal status of the process
# that was killed, if one was (137: out of memory), so that Nextflow can tell
# it from a real failure, which is 1. A signal status is 128 + 1 to 64;
# samtools stats exits 254 when its input ends in the middle of a line.
#
FAILED=0
RC=1
for i in "${!PIDS[@]}"; do
    st=0
    wait "${PIDS[$i]}" || st=$?
    [ "$st" -eq 0 ] && continue
    FAILED=1
    if [ "$st" -eq 141 ]; then
        say "FAILED   ${NAMES[$i]}: exit 141, the step it writes to stopped"
    else
        say "FAILED   ${NAMES[$i]}: exit $st"
        if [ "$st" -gt 128 ] && [ "$st" -le 192 ] && [ "$RC" -eq 1 ]; then
            RC=$st
        fi
    fi
done
trap - INT TERM

if [ "$FAILED" -eq 1 ]; then
    say "last lines of bwa's messages:"
    tail -n 5 "$BWA_LOG" >&2 || true
    exit "$RC"
fi

# bwa stops at the end of the shorter file, warns, and exits 0.
if grep '^\[W::bseq_read\]' "$BWA_LOG" >&2; then
    die "R1 and R2 do not hold the same number of reads (truncated file?)"
fi

#
# Check 1: the counter, samtools stats, and bwa's own log must report the
# same number of reads. If not, a consumer missed part of the stream.
#
read -r HUMAN MOUSE AMBIGUOUS UNMAPPED KEPT < "$WORK/counts.txt"
READS=$((HUMAN + MOUSE + AMBIGUOUS + UNMAPPED))
STATS_READS=$(awk -F'\t' '$1 == "SN" && $2 == "raw total sequences:" { print $3 }' \
    "$STATS")
BWA_READS=$(awk '/^\[M::process\] read [0-9]+ sequences/ { n += $3 }
    END { printf "%d\n", n }' "$BWA_LOG")

say "reads    counter $READS, samtools stats $STATS_READS, bwa $BWA_READS"
if [ "$READS" != "$STATS_READS" ] || [ "$READS" != "$BWA_READS" ]; then
    die "read counts differ: counter $READS, samtools stats $STATS_READS, bwa $BWA_READS"
fi

#
# Reads in the output files, counted by reading them back.
#
count_lines() { gzip -cd "$1" | wc -l; }
count_lines "$OUT_R1" > "$WORK/lines_1" &
PID_1=$!
count_lines "$OUT_R2" > "$WORK/lines_2" &
PID_2=$!
wait "$PID_1" || die "cannot read back $OUT_R1"
wait "$PID_2" || die "cannot read back $OUT_R2"
LINES_1=$(< "$WORK/lines_1")
LINES_2=$(< "$WORK/lines_2")
if [ "$LINES_1" -ne "$LINES_2" ] || [ $((LINES_1 % 4)) -ne 0 ]; then
    die "output R1 has $LINES_1 lines, R2 has $LINES_2"
fi
WRITTEN=$(((LINES_1 + LINES_2) / 4))
SINGLETONS=$(($(wc -l < "$WORK/singletons.fastq") / 4))
[ ! -s "$WORK/other.fastq" ] || die "samtools fastq wrote unpaired reads"

#
# Checks 2 and 3: the reads written are the reads the counter says the filter
# keeps, and no read lost its mate. A difference means the mate fields of
# bwa's records disagree with each other.
#
WARNING=""
if [ "$KEPT" -ne "$WRITTEN" ]; then
    WARNING="wrote $WRITTEN reads, but the filter keeps $KEPT"
fi
if [ "$SINGLETONS" -ne 0 ]; then
    WARNING="${WARNING:+$WARNING; }$SINGLETONS reads lost their mate"
fi
if [ -n "$WARNING" ]; then
    [ "$ALLOW_WARNINGS" -eq 1 ] || die "$WARNING"
    say "WARNING  $WARNING"
fi

{
    printf '%s\t' sample out_1 reads human mouse ambiguous unmapped kept \
        written singletons mouse_prefix
    printf '%s\n' warning
    printf '%s\t' "$SAMPLE" "$(basename "$OUT_R1")" "$READS" "$HUMAN" \
        "$MOUSE" "$AMBIGUOUS" "$UNMAPPED" "$KEPT" "$WRITTEN" "$SINGLETONS" \
        "$MPREFIX"
    printf '%s\n' "${WARNING:-none}"
} > "$COUNTS"

say "human $HUMAN  mouse $MOUSE  ambiguous $AMBIGUOUS  unmapped $UNMAPPED"
say "COMPLETE $SAMPLE $WRITTEN of $READS reads written"
