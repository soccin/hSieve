#!/bin/bash
#
#SBATCH -J hSieve
#SBATCH -o SLM/hSieve.%j.out
#
# hSieve.sh -- PDX hybrid-genome BAM ==> human-only FASTQ
#
# Input is a BAM mapped to a combined human+mouse reference in which the mouse
# contigs were renamed  chr1 ==> MM<build>_chr1  (MM10_, MM39_, ...). The script
#
#   1. keeps only the alignments for which neither the read nor its mate sits on
#      a mouse contig, and rewrites the header so the result is a plain human
#      BAM,
#   2. splits what is left by read group,
#   3. name-collates each read group and writes gzipped R1/R2 FASTQ into an
#      IGO-style  <outroot>/Project_<tag>/Sample_<sample>/  directory.
#
# Before filtering it counts the reads of the input by species with the same
# rule the filter uses, so every run also reports how much of the sample is
# human, mouse, and ambiguous. -e does only that count.
#
# The mouse prefix is read off the @SQ lines, so a new mouse build needs no
# change here.
#
# Read pairs with both ends unmapped carry no contig and are kept by default;
# use -u to drop them.
#

set -eu
set -o pipefail

VERSION="1.4.1"

ARGV=("$@")
SELF="$(readlink -f "$0")"

# The BIC mapping file goes here. A job submitted with -S starts in the
# directory it was submitted from, so this is the launch directory either way.
LAUNCH_DIR="$PWD"

OUTROOT="FASTQ"
PROJECT="NNNN"
SAMPLE=""
MPREFIX=""
KEEP_BAM=""
BAM_DIR="hsBAM"
THREADS=8
MEM_GB=16
SCRATCH=""
DEFAULT_SCRATCH="/localscratch/$(id -un)"
CHECK_DIR=""
STATUS=""
START_TS=""
SUBMIT=""
SUBMITTED=""
PARTITION="${HSIEVE_PARTITION:-cmobic_cpu}"
DRYRUN=""
DROP_UNMAPPED=""
SPECIES_ONLY=""

usage() {
    cat <<USAGE
usage: hSieve.sh [options] BAM

Extract human read pairs from a PDX hybrid-genome BAM and convert them back
to FASTQ, one R1/R2 pair per read group.

Options:
  -o DIR   FASTQ output root                      [$OUTROOT]
  -p TAG   project tag for the output path        [$PROJECT]
  -s NAME  sample name                            [@RG SM of the BAM]
  -m PRE   mouse contig prefix                    [auto-detect, e.g. MM39_]
  -b       also keep the filtered human BAM, in   [$BAM_DIR]
  -c DIR   report how the runs under DIR ended and stop
  -e       only count reads by species: no FASTQ, no status file
  -u       drop pairs with both ends unmapped     [keep them]
  -t N     threads                                [$THREADS]
  -T DIR   scratch directory for temporary files  [$DEFAULT_SCRATCH]
  -S       submit to SLURM with sbatch
  -n       dry run: report the plan and stop
  -V       print version
  -h       this message

Output:
  <outroot>/Project_<tag>/Sample_<sample>/<sample>_<lane>_R1_000.fastq.gz
                                          <sample>_<lane>_R2_000.fastq.gz
                                          <sample>___hSieve.stats.txt
                                          <sample>___hSieve.species.tsv
                                          <sample>___hSieve.status
  ./<sample>___hSieve_sample_mapping.txt  BIC mapping line, in the directory
                                          hSieve.sh was run from

-c walks an output root and prints one line per sample. It exits non-zero if
any run failed, so it can gate the next step of a pipeline.

-e writes only the species table, into the same sample directory, so it can be
run on a BAM that was converted before the table existed.

Environment:
  HSIEVE_PARTITION     SLURM partition for -S       [$PARTITION]
  HSIEVE_SBATCH_OPTS   further sbatch options for -S, appended last
USAGE
}

say() { echo "[hSieve $(date '+%Y-%m-%d %H:%M:%S')] $*" >&2; }
die() { echo "[hSieve] ERROR: $*" >&2; exit 1; }

#
# True when QOS $1 is in the AllowQos of every partition in the comma list $2.
# A partition scontrol cannot show counts as not allowing it.
#
qos_allowed() {
    local qos=$1 part allow
    local -a parts
    IFS=, read -r -a parts <<< "$2"
    for part in "${parts[@]}"; do
        allow=$(scontrol show partition "$part" 2>/dev/null \
            | grep -o 'AllowQos=[^ ]*' | cut -d= -f2) || return 1
        [ "$allow" = "ALL" ] && continue
        [[ ",$allow," == *",$qos,"* ]] || return 1
    done
}

#
# Every run leaves a status file in its sample directory. It is opened when
# the conversion starts and closed by the exit trap, so a run that dies still
# leaves a record of how it died. The last "status" line is the current one.
#
status_start() {
    START_TS=$(date +%s)
    {
        echo "sample        $SAMPLE"
        echo "input         $(readlink -f "$BAM")"
        echo "output        $(readlink -f "$ODIR")"
        echo "host          $(hostname -s)"
        echo "pid           $$"
        if [ -n "$SUBMITTED" ] && [ -n "${SLURM_JOB_ID:-}" ]; then
            echo "slurm_job     $SLURM_JOB_ID"
            echo "log           $PWD/SLM/hSieve.${SLURM_JOB_ID}.out"
        fi
        echo "started       $(date '+%Y-%m-%d %H:%M:%S')"
        echo "status        RUNNING"
    } > "$STATUS"
}

status_finish() {
    local rc=$1
    [ -n "$STATUS" ] || return 0
    [ -f "$STATUS" ] || return 0
    {
        echo "finished      $(date '+%Y-%m-%d %H:%M:%S')"
        echo "elapsed_sec   $(( $(date +%s) - ${START_TS:-0} ))"
        if [ "$rc" -eq 0 ]; then
            echo "reads         ${TOTAL:-0}"
            echo "status        COMPLETE"
        else
            echo "exit_code     $rc"
            echo "status        FAILED"
        fi
    } >> "$STATUS" 2>/dev/null || true
}

status_value() {
    awk -v k="$1" '$1 == k { $1 = ""; sub(/^ +/, ""); v = $0 } END { print v }' "$2"
}

#
# -c: report how each run under an output root ended. A run still marked
# RUNNING is cross-checked against the queue, because a job that was killed
# never got to write its ending.
#
check_outputs() {
    local root=$1
    [ -d "$root" ] || die "no such directory: $root"

    local -a dirs
    mapfile -t dirs < <(
        find "$root" \( -name '*___hSieve.status' -o -name '*_R1_*.fastq.gz' \) \
            -printf '%h\n' 2>/dev/null | sort -u
    )
    [ "${#dirs[@]}" -gt 0 ] || die "no hSieve output under $root"

    local -a failures=()
    local nc=0 nf=0 nr=0 nu=0
    local me d f sf sample lanes reads st state detail job host pid log
    me=$(hostname -s)

    printf '%-24s %5s %12s  %s\n' "SAMPLE" "LANES" "READS" "STATUS"
    for d in "${dirs[@]}"; do
        sf=""
        for f in "$d"/*___hSieve.status; do
            [ -f "$f" ] && sf=$f
        done

        lanes=$(find "$d" -maxdepth 1 -name '*_R1_*.fastq.gz' | wc -l)
        sample=$(basename "$d")
        sample=${sample#Sample_}
        reads="-"
        detail=""
        log=""

        if [ -z "$sf" ]; then
            state=UNKNOWN
            detail="no status file"
        else
            st=$(status_value status "$sf")
            log=$(status_value log "$sf")
            [ -n "$(status_value sample "$sf")" ] && sample=$(status_value sample "$sf")
            case $st in
                COMPLETE)
                    state=COMPLETE
                    reads=$(status_value reads "$sf")
                    ;;
                FAILED)
                    state=FAILED
                    detail="exit $(status_value exit_code "$sf")"
                    ;;
                RUNNING)
                    job=$(status_value slurm_job "$sf")
                    host=$(status_value host "$sf")
                    pid=$(status_value pid "$sf")
                    if [ -n "$job" ]; then
                        if squeue -h -j "$job" 2>/dev/null | grep -q .; then
                            state=RUNNING
                            detail="job $job"
                        else
                            state=FAILED
                            detail="job $job left the queue unfinished"
                        fi
                    elif [ "$host" = "$me" ] && [ -n "$pid" ]; then
                        if kill -0 "$pid" 2>/dev/null; then
                            state=RUNNING
                            detail="pid $pid"
                        else
                            state=FAILED
                            detail="pid $pid is gone"
                        fi
                    else
                        state=RUNNING
                        detail="started on $host, not checked"
                    fi
                    ;;
                *)
                    state=UNKNOWN
                    detail="no status line"
                    ;;
            esac
        fi

        case $state in
            COMPLETE) nc=$((nc + 1)) ;;
            RUNNING)  nr=$((nr + 1)) ;;
            FAILED)
                nf=$((nf + 1))
                failures+=("$sample|${log:-$d}")
                ;;
            *)        nu=$((nu + 1)) ;;
        esac

        [ -n "$detail" ] && state="$state ($detail)"
        printf '%-24s %5s %12s  %s\n' "$sample" "$lanes" "$reads" "$state"
    done

    local -a parts=()
    [ "$nc" -gt 0 ] && parts+=("$nc complete")
    [ "$nf" -gt 0 ] && parts+=("$nf failed")
    [ "$nr" -gt 0 ] && parts+=("$nr running")
    [ "$nu" -gt 0 ] && parts+=("$nu unknown")
    local noun="samples"
    [ "${#dirs[@]}" -eq 1 ] && noun="sample"
    echo ""
    echo "${#dirs[@]} $noun: $(IFS=,; printf '%s' "${parts[*]}" | sed 's/,/, /g')"

    if [ "$nf" -gt 0 ]; then
        echo ""
        echo "look at:"
        for f in "${failures[@]}"; do
            printf '  %-24s %s\n' "${f%%|*}" "${f#*|}"
        done
    fi

    [ "$nf" -eq 0 ]
}

while getopts ":o:p:s:m:t:T:c:beuSnVhX" arg; do
    case $arg in
        o) OUTROOT=$OPTARG ;;
        p) PROJECT=$OPTARG ;;
        s) SAMPLE=$OPTARG ;;
        m) MPREFIX=$OPTARG ;;
        t) THREADS=$OPTARG ;;
        T) SCRATCH=$OPTARG ;;
        b) KEEP_BAM=1 ;;
        c) CHECK_DIR=$OPTARG ;;
        e) SPECIES_ONLY=1 ;;
        u) DROP_UNMAPPED=1 ;;
        S) SUBMIT=1 ;;
        X) SUBMITTED=1 ;;   # internal, see -S below
        n) DRYRUN=1 ;;
        V) echo "hSieve.sh $VERSION"; exit 0 ;;
        h) usage; exit 0 ;;
        :) usage >&2; die "-$OPTARG requires an argument" ;;
        \?) usage >&2; die "unknown option -$OPTARG" ;;
    esac
done
shift $((OPTIND - 1))

if [ -n "$CHECK_DIR" ]; then
    check_outputs "$CHECK_DIR" || exit 1
    exit 0
fi

[ "$#" -eq 1 ] || { usage >&2; exit 1; }
BAM=$1

[ -f "$BAM" ] || die "no such file: $BAM"
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "-t must be a positive integer, got '$THREADS'"

#
# -S re-submits this same command line through sbatch, with -X added so the
# copy running in the job converts instead of submitting again. The marker is
# an argument rather than an environment variable because it has to survive
# whichever sbatch wrapper is on PATH, and because submitting from inside an
# existing allocation (an interactive session) has to keep working.
#
if [ -n "$SUBMIT" ] && [ -z "$SUBMITTED" ]; then
    mkdir -p SLM
    #
    # The cluster default partition is not usable by every account, so name
    # one. Anything in HSIEVE_SBATCH_OPTS comes last and therefore wins.
    #
    SBATCH_OPTS=(-c "$THREADS" --mem "${MEM_GB}G" -t 24:00:00 -p "$PARTITION")
    #
    # Ask for the priority QOS, but only when every partition in the list
    # allows it: sbatch rejects the whole job if one does not (cpushort
    # allows only normal).
    #
    if qos_allowed priority "$PARTITION"; then
        SBATCH_OPTS+=(--qos=priority)
    else
        say "priority QOS not allowed on every partition in $PARTITION, using the default QOS"
    fi
    if [ -n "${HSIEVE_SBATCH_OPTS:-}" ]; then
        SBATCH_OPTS+=(${HSIEVE_SBATCH_OPTS})
    fi
    say "submitting to SLURM: ${SBATCH_OPTS[*]}"
    exec sbatch "${SBATCH_OPTS[@]}" "$SELF" -X "${ARGV[@]}"
fi

if ! command -v samtools >/dev/null 2>&1; then
    if type module >/dev/null 2>&1; then
        module load samtools || true
    fi
fi
command -v samtools >/dev/null 2>&1 || die "samtools not found"

# Filter expressions with the mrname keyword need samtools 1.13 or newer.
ST_VER=$(samtools --version | head -1 | awk '{print $2}')
ST_MAJOR=${ST_VER%%.*}
ST_MINOR=${ST_VER#*.}
ST_MINOR=${ST_MINOR%%.*}
if [ "$ST_MAJOR" -lt 1 ] || { [ "$ST_MAJOR" -eq 1 ] && [ "$ST_MINOR" -lt 13 ]; }; then
    die "samtools $ST_VER is too old, need 1.13 or newer"
fi

samtools quickcheck "$BAM" || die "$BAM fails samtools quickcheck"

#
# Scratch. Everything intermediate lives here and goes away on exit.
#
# Collate and split can put the whole human half of the BAM here, so the
# default is node-local scratch rather than /tmp, which is small.
if [ -z "$SCRATCH" ]; then
    SCRATCH=$DEFAULT_SCRATCH
    if [ -e "$SCRATCH" ] && [ ! -d "$SCRATCH" ]; then
        say "WARNING: $SCRATCH exists but is not a directory, falling back to ${TMPDIR:-/tmp}"
        SCRATCH=${TMPDIR:-/tmp}
    elif [ ! -d "$(dirname "$SCRATCH")" ]; then
        say "WARNING: $(dirname "$SCRATCH") does not exist, falling back to ${TMPDIR:-/tmp}"
        SCRATCH=${TMPDIR:-/tmp}
    fi
fi
mkdir -p "$SCRATCH" || die "cannot create scratch directory $SCRATCH"
[ -w "$SCRATCH" ] || die "scratch directory $SCRATCH is not writable"
WORK=$(mktemp -d "$SCRATCH/hSieve.XXXXXXXX")

#
# Close out the status file before cleaning up, so however the run ends the
# record of it survives.
#
on_exit() {
    local rc=$?
    status_finish "$rc"
    rm -rf "$WORK"
}
trap on_exit EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

HDR="$WORK/original.sam"
samtools view -H "$BAM" > "$HDR"

#
# Mouse contigs. Auto-detect the MM<build>_ prefix unless one was given.
#
if [ -z "$MPREFIX" ]; then
    mapfile -t FOUND < <(
        awk -F'\t' '$1=="@SQ"' "$HDR" \
        | tr '\t' '\n' \
        | sed -n 's/^SN:\(MM[0-9][0-9]*_\).*/\1/p' \
        | sort -u
    )
    case ${#FOUND[@]} in
        0) die "no mouse contigs (SN:MM<build>_*) in $BAM: not a hybrid BAM?" ;;
        1) MPREFIX=${FOUND[0]} ;;
        *) die "several mouse prefixes (${FOUND[*]}), pick one with -m" ;;
    esac
fi
grep -q "SN:${MPREFIX}" "$HDR" || die "no contig starts with '$MPREFIX' in $BAM"

FILTER="!(rname =~ \"^${MPREFIX}\" || mrname =~ \"^${MPREFIX}\")"
if [ -n "$DROP_UNMAPPED" ]; then
    FILTER="$FILTER && !(flag.unmap && flag.munmap)"
fi

#
# Sample name from @RG SM, with the s_ prefix the old pipelines added removed.
#
if [ -z "$SAMPLE" ]; then
    mapfile -t SMS < <(
        awk -F'\t' '$1=="@RG"' "$HDR" \
        | tr '\t' '\n' \
        | sed -n 's/^SM://p' \
        | sed 's/^s_//' \
        | sort -u
    )
    case ${#SMS[@]} in
        0) die "no @RG SM in $BAM, give a name with -s" ;;
        1) SAMPLE=${SMS[0]} ;;
        *) die "several samples in $BAM (${SMS[*]}), pick one with -s" ;;
    esac
fi

#
# Read groups, in header order: samtools split numbers its output files the
# same way, so index i below is the file rg_i.bam.
#
mapfile -t RG_IDS < <(awk -F'\t' '$1=="@RG"' "$HDR" | tr '\t' '\n' | sed -n 's/^ID://p')
mapfile -t RG_PUS < <(
    awk -F'\t' '$1=="@RG"' "$HDR" \
    | awk -F'\t' '{pu="."; for(i=2;i<=NF;i++) if($i ~ /^PU:/) pu=substr($i,4); print pu}'
)
NRG=${#RG_IDS[@]}

#
# Lane labels. The PU of an IGO read group ends in the flowcell lane (_L001),
# which is what the FASTQ name wants. Anything else, or a tie between two read
# groups, falls back to numbering the read groups in header order.
#
LANES=()
LANE_OK=1
for ((i = 0; i < NRG; i++)); do
    lane=$(echo "${RG_PUS[$i]}" | sed -n 's/.*_[Ll]\([0-9][0-9]*\)$/L\1/p')
    if [ -z "$lane" ]; then LANE_OK=""; fi
    LANES+=("$lane")
done
if [ -n "$LANE_OK" ] && [ "$NRG" -gt 0 ]; then
    NUNIQ=$(printf '%s\n' "${LANES[@]}" | sort -u | wc -l)
    [ "$NUNIQ" -eq "$NRG" ] || LANE_OK=""
fi
if [ -z "$LANE_OK" ]; then
    [ "$NRG" -gt 0 ] && say "no usable lane in @RG PU, numbering read groups instead"
    LANES=()
    for ((i = 0; i < NRG; i++)); do
        LANES+=("$(printf 'L%03d' $((i + 1)))")
    done
fi

#
# Header for the filtered BAM. The mouse @SQ lines can only be dropped if they
# all sit after the human ones, otherwise removing them would shift the
# reference ids the records are stored with.
#
LAST_HUMAN=$(grep -n '^@SQ' "$HDR" | grep -v "SN:${MPREFIX}" | tail -1 | cut -d: -f1)
FIRST_MOUSE=$(grep -n '^@SQ' "$HDR" | grep "SN:${MPREFIX}" | head -1 | cut -d: -f1)
NEWHDR="$WORK/human.sam"
if [ -n "$LAST_HUMAN" ] && [ -n "$FIRST_MOUSE" ] && [ "$FIRST_MOUSE" -gt "$LAST_HUMAN" ]; then
    STRIP_SQ=1
    grep -v "^@SQ.*SN:${MPREFIX}" "$HDR" > "$NEWHDR"
else
    STRIP_SQ=""
    say "mouse contigs are interleaved with human ones, keeping them in the header"
    cp "$HDR" "$NEWHDR"
fi
printf '@PG\tID:hSieve\tPN:hSieve.sh\tVN:%s\tCL:hSieve.sh %s\n' \
    "$VERSION" "${ARGV[*]}" >> "$NEWHDR"

ODIR="$OUTROOT/Project_${PROJECT}/Sample_${SAMPLE}"
STATS="$ODIR/${SAMPLE}___hSieve.stats.txt"
SPECIES="$ODIR/${SAMPLE}___hSieve.species.tsv"
MAPPING="$LAUNCH_DIR/${SAMPLE}___hSieve_sample_mapping.txt"
HS_BAM="$BAM_DIR/$(basename "${BAM%.bam}")___Hs.bam"

VT=$((THREADS > 1 ? THREADS - 1 : 1))
CT=$((THREADS > 2 ? THREADS - 2 : 1))

#
# Species content of the input, judged by the rule the filter uses: a pair is
# human when every mapped end is on a human contig, mouse when every mapped
# end is on a mouse contig, ambiguous when it has one end on each (the filter
# drops it), and unmapped when neither end maps. MAPQ plays no part, as it
# plays none in the filter.
#
# Each pair is judged once, from the primary record of its first read and
# that record's mate fields, and counted in reads, like reads_kept. The last
# number is the reads the filter keeps, worked out from the same fields: after
# a conversion it must equal the reads written. That awk test is a second copy
# of FILTER, so change the two together.
#
species_counts() {
    samtools view -@ "$VT" -F 0x900 -e 'flag.read1 || !flag.paired' "$BAM" \
    | cut -f 2,3,7 \
    | awk -F'\t' -v mp="$MPREFIX" -v dropu="${DROP_UNMAPPED:-0}" '
        function bit(f, b) { return int(f / b) % 2 }
        {
            f = $1
            paired = bit(f, 1)
            mrname = ($3 == "=") ? $2 : $3
            on_mm = (index($2, mp) == 1)
            mate_on_mm = (index(mrname, mp) == 1)

            hs = 0; mm = 0
            if (!bit(f, 4)) { if (on_mm) mm = 1; else hs = 1 }
            if (paired && !bit(f, 8)) { if (mate_on_mm) mm = 1; else hs = 1 }
            if (hs && mm)  cls = "ambiguous"
            else if (mm)   cls = "mouse"
            else if (hs)   cls = "human"
            else           cls = "unmapped"

            n = paired ? 2 : 1
            reads[cls] += n

            keep = !(on_mm || mate_on_mm)
            if (dropu && bit(f, 4) && bit(f, 8)) keep = 0
            if (keep) kept += n
        }
        END {
            printf "%d %d %d %d %d\n", reads["human"], reads["mouse"], \
                reads["ambiguous"], reads["unmapped"], kept
        }'
}

pct() {
    awk -v x="$1" -v d="$2" 'BEGIN { if (d > 0) printf "%.2f", 100 * x / d; else printf "NA" }'
}

#
# Count, then write the one-row table that hSieveReport.R collects. The
# species estimate leaves out ambiguous and unmapped reads, which is the same
# as splitting them in the proportion of the rest.
#
count_species() {
    say "counting reads by species"
    species_counts > "$WORK/species.counts"
    read -r SP_HUMAN SP_MOUSE SP_AMBIG SP_UNMAPPED SP_KEPT < "$WORK/species.counts"
    SP_TOTAL=$((SP_HUMAN + SP_MOUSE + SP_AMBIG + SP_UNMAPPED))
    SP_PCT_HS=$(pct "$SP_HUMAN" "$SP_TOTAL")
    SP_PCT_MM=$(pct "$SP_MOUSE" "$SP_TOTAL")
    SP_PCT_AMBIG=$(pct "$SP_AMBIG" "$SP_TOTAL")
    SP_PCT_UNMAPPED=$(pct "$SP_UNMAPPED" "$SP_TOTAL")
    SP_EST_HS=$(pct "$SP_HUMAN" $((SP_HUMAN + SP_MOUSE)))
    SP_EST_MM=$(pct "$SP_MOUSE" $((SP_HUMAN + SP_MOUSE)))

    {
        printf '%s\t' sample reads human mouse ambiguous unmapped \
            pct_human pct_mouse pct_ambiguous pct_unmapped \
            est_pct_human est_pct_mouse kept mouse_prefix version
        printf '%s\n' input
        printf '%s\t' "$SAMPLE" "$SP_TOTAL" \
            "$SP_HUMAN" "$SP_MOUSE" "$SP_AMBIG" "$SP_UNMAPPED" \
            "$SP_PCT_HS" "$SP_PCT_MM" "$SP_PCT_AMBIG" "$SP_PCT_UNMAPPED" \
            "$SP_EST_HS" "$SP_EST_MM" "$SP_KEPT" "$MPREFIX" "$VERSION"
        printf '%s\n' "$(readlink -f "$BAM")"
    } > "$SPECIES"

    say "species      human ${SP_PCT_HS}%  mouse ${SP_PCT_MM}%  ambiguous ${SP_PCT_AMBIG}%  unmapped ${SP_PCT_UNMAPPED}%"
    say "estimate     human ${SP_EST_HS}%  mouse ${SP_EST_MM}%"
}

say "input        $BAM"
say "sample       $SAMPLE"
say "mouse prefix $MPREFIX"
say "read groups  ${NRG}"
say "filter       $FILTER"
say "species out  $SPECIES"
if [ -z "$SPECIES_ONLY" ]; then
    say "fastq out    $ODIR"
    say "mapping out  $MAPPING"
    [ -n "$KEEP_BAM" ] && say "bam out      $HS_BAM"
    [ -n "$STRIP_SQ" ] || say "note         mouse @SQ lines kept in the output header"
fi

if [ -n "$DRYRUN" ]; then
    if [ -z "$SPECIES_ONLY" ]; then
        for ((i = 0; i < NRG; i++)); do
            say "would write  $ODIR/${SAMPLE}_${LANES[$i]}_R{1,2}_000.fastq.gz  (@RG ${RG_IDS[$i]})"
        done
        if [ "$NRG" -eq 0 ]; then
            say "would write  $ODIR/${SAMPLE}_L000_R{1,2}_000.fastq.gz"
        fi
        say "would write  $MAPPING"
    fi
    say "would write  $SPECIES"
    say "dry run, nothing done"
    exit 0
fi

mkdir -p "$ODIR"

#
# -e: the species table and nothing else. No status file either, since that
# records a conversion, and this may sit beside one that already finished.
#
if [ -n "$SPECIES_ONLY" ]; then
    count_species
    say "species table in $SPECIES"
    exit 0
fi

STATUS="$ODIR/${SAMPLE}___hSieve.status"
status_start

# A mapping line from an earlier run would point at FASTQ this run replaces.
rm -f "$MAPPING"

count_species

#
# Step 1: drop every alignment touching a mouse contig, then step 2: split the
# survivors by read group. Without -b nothing but the per-read-group pieces is
# written, so the filtered BAM never has to be materialized in full.
#
filter_bam() {
    samtools view -@ "$VT" -b --no-PG -e "$FILTER" -o - "$BAM" \
    | samtools reheader -P "$NEWHDR" -
}

SPLIT=(samtools split -@ 2 --no-PG -f "$WORK/rg_%#.bam" -u "$WORK/rg_unassigned.bam")
NOSPLIT_BAM="$WORK/all.bam"

if [ -n "$KEEP_BAM" ]; then
    mkdir -p "$BAM_DIR"
    say "filtering to $HS_BAM"
    filter_bam > "$HS_BAM"
    samtools index -@ "$VT" "$HS_BAM"
    NOSPLIT_BAM="$HS_BAM"
    if [ "$NRG" -gt 0 ]; then
        say "splitting by read group"
        "${SPLIT[@]}" "$HS_BAM"
    fi
elif [ "$NRG" -gt 0 ]; then
    say "filtering and splitting by read group"
    filter_bam | "${SPLIT[@]}" -
else
    say "filtering"
    filter_bam > "$NOSPLIT_BAM"
fi

#
# Step 3: one collate + fastq per read group. samtools fastq drops secondary
# and supplementary records by default, which is what we want: only the primary
# alignment of each read carries the original sequence.
#
GRP_BAM=()
GRP_LABEL=()
GRP_RG=()
if [ "$NRG" -gt 0 ]; then
    for ((i = 0; i < NRG; i++)); do
        GRP_BAM+=("$WORK/rg_${i}.bam")
        GRP_LABEL+=("${LANES[$i]}")
        GRP_RG+=("${RG_IDS[$i]}")
    done
    if [ -s "$WORK/rg_unassigned.bam" ] \
        && [ "$(samtools view -c "$WORK/rg_unassigned.bam")" -gt 0 ]; then
        say "some reads carry no read group, writing them as L000"
        GRP_BAM+=("$WORK/rg_unassigned.bam")
        GRP_LABEL+=("L000")
        GRP_RG+=("none")
    fi
else
    GRP_BAM+=("$NOSPLIT_BAM")
    GRP_LABEL+=("L000")
    GRP_RG+=("none")
fi

# A gzipped FASTQ with no records at all is noise in the sample directory.
fastq_is_empty() {
    local n
    n=$( set +o pipefail; gzip -cd "$1" 2>/dev/null | head -c 1 | wc -c )
    [ "$n" -eq 0 ]
}

GRP_N=()
TOTAL=0
for ((i = 0; i < ${#GRP_BAM[@]}; i++)); do
    label=${GRP_LABEL[$i]}
    base="$ODIR/${SAMPLE}_${label}"
    say "converting ${label} (@RG ${GRP_RG[$i]}) to FASTQ"
    samtools collate -u -O -@ "$CT" -T "$WORK/collate.${i}" "${GRP_BAM[$i]}" \
    | samtools fastq -@ 2 -n -c 6 \
        -1 "${base}_R1_000.fastq.gz" \
        -2 "${base}_R2_000.fastq.gz" \
        -s "${base}_UP_000.fastq.gz" \
        -0 "${base}_R0_000.fastq.gz" \
        - > /dev/null

    for extra in "${base}_UP_000.fastq.gz" "${base}_R0_000.fastq.gz"; do
        if fastq_is_empty "$extra"; then rm -f "$extra"; fi
    done

    n=$(samtools view -c -F 0x900 "${GRP_BAM[$i]}")
    GRP_N+=("$n")
    TOTAL=$((TOTAL + n))
done

#
# The filter and the species count read the same fields, so the reads written
# must be the reads the count says the filter keeps. A difference means the
# mate fields of the input disagree with each other.
#
KEPT_CHECK=""
if [ "$SP_KEPT" -ne "$TOTAL" ]; then
    KEPT_CHECK="WARNING: wrote $TOTAL reads, but the species count says the filter keeps $SP_KEPT"
    say "$KEPT_CHECK"
fi

#
# Stats.
#
{
    echo "hSieve.sh $VERSION"
    echo "date          $(date '+%Y-%m-%d %H:%M:%S')"
    echo "input         $(readlink -f "$BAM")"
    echo "sample        $SAMPLE"
    echo "mouse_prefix  $MPREFIX"
    echo "filter        $FILTER"
    [ -n "$KEEP_BAM" ] && echo "human_bam     $(readlink -f "$HS_BAM")"
    echo ""
    printf '%-12s %-8s %s\n' "read_group" "lane" "reads_kept"
    for ((i = 0; i < ${#GRP_BAM[@]}; i++)); do
        printf '%-12s %-8s %s\n' "${GRP_RG[$i]}" "${GRP_LABEL[$i]}" "${GRP_N[$i]}"
    done
    printf '%-12s %-8s %s\n' "TOTAL" "" "$TOTAL"

    echo ""
    echo "# reads in the input by species, pairs judged by the filter rule"
    printf '%-12s %12s %8s\n' "class" "reads" "pct"
    printf '%-12s %12s %8s\n' "human"     "$SP_HUMAN"    "$SP_PCT_HS"
    printf '%-12s %12s %8s\n' "mouse"     "$SP_MOUSE"    "$SP_PCT_MM"
    printf '%-12s %12s %8s\n' "ambiguous" "$SP_AMBIG"    "$SP_PCT_AMBIG"
    printf '%-12s %12s %8s\n' "unmapped"  "$SP_UNMAPPED" "$SP_PCT_UNMAPPED"
    printf '%-12s %12s\n'     "total"     "$SP_TOTAL"
    echo ""
    echo "# species estimate, from human and mouse reads only"
    printf '%-12s %8s\n' "human_pct" "$SP_EST_HS"
    printf '%-12s %8s\n' "mouse_pct" "$SP_EST_MM"
    if [ -n "$KEPT_CHECK" ]; then
        echo ""
        echo "$KEPT_CHECK"
    fi
} > "$STATS"

#
# BIC mapping file: library, sample, run, FASTQ directory, PE. hSieve FASTQ
# has no sequencing run of its own, so the run column names this program.
# Written last, so it only exists for a conversion that finished.
#
printf '_1\t%s\thSieve_%s\t%s\tPE\n' \
    "$SAMPLE" "$VERSION" "$(readlink -f "$ODIR")" > "$MAPPING"

say "stats in $STATS"
say "species table in $SPECIES"
say "mapping in $MAPPING"
say "COMPLETE $SAMPLE $TOTAL reads in $ODIR"
