#!/bin/bash
#
# test_sievePair.sh -- unit tests of scripts/sievePair.sh on made-up data
#
# A stub bwa prints a small SAM file, so no genome index is needed and the
# tests take a few seconds. samtools is the real one and must be on PATH.
#
# usage: TMPDIR=<folder> tests/test_sievePair.sh
#
# Files go to a new folder in TMPDIR and are left there.
#
# The cases are called by name, which shellcheck cannot see:
# shellcheck disable=SC2329

set -uo pipefail
export LC_ALL=C

SDIR=$(dirname "$(readlink -f "$0")")
SIEVE=$SDIR/../scripts/sievePair.sh

T=$(mktemp -d -p "${TMPDIR:?set TMPDIR}" test_sievePair_XXXXXX)
echo "files in $T"
mkdir "$T/bin"
REAL_SAMTOOLS=$(command -v samtools) || { echo "no samtools"; exit 1; }
export REAL_SAMTOOLS

#
# Stubs. bwa prints STUB_SAM and reports STUB_READS reads. samtools passes
# everything on, except that the subcommand named in BREAK_CMD reads part of
# its input and then does BREAK_HOW: kill, quit (exit 0), or slow.
#
cat > "$T/bin/bwa" <<'STUB'
#!/bin/bash
echo "[M::process] read $STUB_READS sequences (1 bp)..." >&2
[ -z "${STUB_WARN:-}" ] || echo "[W::bseq_read] $STUB_WARN" >&2
cat "$STUB_SAM"
exit "${STUB_RC:-0}"
STUB
cat > "$T/bin/samtools" <<'STUB'
#!/bin/bash
if [ "$1" = "${BREAK_CMD:-}" ]; then
    case $BREAK_HOW in
        kill) head -c 100000 > /dev/null; kill -9 $$ ;;
        quit) head -c 100000 > /dev/null; exit 0 ;;
        slow) sleep 2 ;;
    esac
fi
exec "$REAL_SAMTOOLS" "$@"
STUB
chmod +x "$T/bin/bwa" "$T/bin/samtools"
export PATH="$T/bin:$PATH"

#
# Made-up alignments, N pairs of each kind:
#   hum  both ends on a human contig, read 2 on the reverse strand
#   mus  both ends on a mouse contig
#   amb  one end on each genome
#   unm  neither end mapped
#   hu1  read 1 on human, read 2 unmapped
#   mu1  read 1 on mouse, read 2 unmapped
#   sup  human pair, with a supplementary record of read 1 on a mouse contig
#
make_sam() {
    awk -v n="$1" 'BEGIN {
        OFS = "\t"
        print "@HD", "VN:1.5", "SO:unsorted", "GO:query"
        print "@SQ", "SN:chr1", "LN:100000"
        print "@SQ", "SN:MM39_chr1", "LN:100000"
        s = "AAAACCCGGT"; q = "ABCDEFGHIJ"; h = "chr1"; m = "MM39_chr1"
        for (i = 1; i <= n; i++) {
            print "hum" i, 99, h, 100, 60, "10M", "=", 200, 110, s, q, "NM:i:0"
            print "hum" i, 147, h, 200, 60, "10M", "=", 100, -110, s, q, "NM:i:1"
            print "mus" i, 99, m, 100, 60, "10M", "=", 200, 110, s, q, "NM:i:0"
            print "mus" i, 147, m, 200, 60, "10M", "=", 100, -110, s, q, "NM:i:0"
            print "amb" i, 65, h, 100, 60, "10M", m, 200, 0, s, q, "NM:i:0"
            print "amb" i, 129, m, 200, 60, "10M", h, 100, 0, s, q, "NM:i:0"
            print "unm" i, 77, "*", 0, 0, "*", "*", 0, 0, s, q
            print "unm" i, 141, "*", 0, 0, "*", "*", 0, 0, s, q
            print "hu1" i, 73, h, 100, 60, "10M", "=", 100, 0, s, q, "NM:i:0"
            print "hu1" i, 133, h, 100, 0, "*", "=", 100, 0, s, q
            print "mu1" i, 73, m, 100, 60, "10M", "=", 100, 0, s, q, "NM:i:0"
            print "mu1" i, 133, m, 100, 0, "*", "=", 100, 0, s, q
            print "sup" i, 99, h, 100, 60, "10M", "=", 200, 110, s, q, "NM:i:0"
            print "sup" i, 2147, m, 100, 60, "5M5H", h, 200, 0, "AAAAC", "ABCDE", "NM:i:0"
            print "sup" i, 147, h, 200, 60, "10M", "=", 100, -110, s, q, "NM:i:0"
        }
    }'
}

N=1000
make_sam "$N" > "$T/good.sam"

# The same, plus a pair whose ends disagree: read 1 says its mate is on a
# human contig, but read 2 is on a mouse contig. The filter keeps only read 1.
{
    cat "$T/good.sam"
    printf 'bad\t99\tchr1\t100\t60\t10M\t=\t200\t110\tAAAACCCGGT\tABCDEFGHIJ\n'
    printf 'bad\t147\tMM39_chr1\t200\t60\t10M\tchr1\t100\t-110\tAAAACCCGGT\tABCDEFGHIJ\n'
} > "$T/bad.sam"

echo x > "$T/in_R1.fastq.gz"
echo x > "$T/in_R2.fastq.gz"

ok() {
    if [ "$2" = "$3" ]; then
        echo "  ok    $1"
    else
        echo "  FAIL  $1: expected '$2', got '$3'"
    fi
}

# run [sievePair options]: run in the folder $D of the case; status in RC
run() {
    RC=0
    timeout 60 "$SIEVE" -i none -m MM39_ -s S1 \
        -1 "$T/in_R1.fastq.gz" -2 "$T/in_R2.fastq.gz" \
        -a "$D/S1_R1_001.fastq.gz" -b "$D/S1_R2_001.fastq.gz" \
        -c "$D/counts.tsv" -q "$D/stats.txt" -l "$D/bwa.log" "$@" \
        2> "$D/err" || RC=$?
}
field() { awk -F'\t' -v k="$1" 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i }
    NR == 2 { print $c[k] }' "$D/counts.tsv"; }
names() { gzip -cd "$1" | awk 'NR % 4 == 1 { print substr($1, 2) }'; }
exists() { if [ -e "$1" ]; then echo yes; else echo no; fi; }

export STUB_SAM=$T/good.sam STUB_READS=$((14 * N))

case_classes() {
    run
    ok "exit status" 0 "$RC"
    ok "reads" $((14 * N)) "$(field reads)"
    ok "human" $((6 * N)) "$(field human)"
    ok "mouse" $((4 * N)) "$(field mouse)"
    ok "ambiguous" $((2 * N)) "$(field ambiguous)"
    ok "unmapped" $((2 * N)) "$(field unmapped)"
    ok "kept" $((8 * N)) "$(field kept)"
    ok "written" $((8 * N)) "$(field written)"
    ok "singletons" 0 "$(field singletons)"
    ok "warning" none "$(field warning)"
    ok "output name in the table" S1_R1_001.fastq.gz "$(field out_1)"
    names "$D/S1_R1_001.fastq.gz" > "$D/names_1"
    names "$D/S1_R2_001.fastq.gz" > "$D/names_2"
    ok "R1 and R2 names match" \
        "$(md5sum < "$D/names_1")" "$(md5sum < "$D/names_2")"
    ok "kinds of pairs written" "hu1 hum sup unm" \
        "$(cut -c 1-3 "$D/names_1" | sort -u | paste -s -d ' ')"
    ok "forward read unchanged" "AAAACCCGGT ABCDEFGHIJ" \
        "$(gzip -cd "$D/S1_R1_001.fastq.gz" | awk 'NR == 2 || NR == 4' \
            | paste -s -d ' ')"
    ok "reverse read turned back" "ACCGGGTTTT JIHGFEDCBA" \
        "$(gzip -cd "$D/S1_R2_001.fastq.gz" | awk 'NR == 2 || NR == 4' \
            | paste -s -d ' ')"
}

case_drop_unmapped() {
    run -u
    ok "exit status" 0 "$RC"
    ok "kept" $((6 * N)) "$(field kept)"
    ok "written" $((6 * N)) "$(field written)"
}

# A consumer that is slow, killed in the middle, or stops early with exit 0
slow() {
    BREAK_CMD=$1 BREAK_HOW=slow run
    ok "exit status" 0 "$RC"
    ok "written" $((8 * N)) "$(field written)"
}
killed() {
    BREAK_CMD=$1 BREAK_HOW=kill run
    ok "exit status is the signal's" 137 "$RC"
    ok "no counts table" no "$(exists "$D/counts.tsv")"
}
quits() {
    BREAK_CMD=$1 BREAK_HOW=quit run
    ok "exit status" 1 "$RC"
    ok "no counts table" no "$(exists "$D/counts.tsv")"
}
case_slow_stats() { slow stats; }
case_slow_view() { slow view; }
case_slow_fastq() { slow fastq; }
case_kill_stats() { killed stats; }
case_kill_view() { killed view; }
case_kill_fastq() { killed fastq; }
case_quit_stats() { quits stats; }
case_quit_view() { quits view; }
case_quit_fastq() { quits fastq; }

case_bwa_fails() {
    STUB_RC=1 run
    ok "exit status" 1 "$RC"
    ok "no counts table" no "$(exists "$D/counts.tsv")"
}

case_unequal_input() {
    STUB_WARN="the 2nd file has fewer sequences." run
    ok "exit status" 1 "$RC"
    ok "no counts table" no "$(exists "$D/counts.tsv")"
}

case_lost_reads() {
    STUB_READS=$((14 * N + 2)) run -w
    ok "check 1 fails even with -w" 1 "$RC"
}

case_singleton() {
    STUB_SAM=$T/bad.sam STUB_READS=$((14 * N + 2)) run
    ok "exit status" 1 "$RC"
    ok "no counts table" no "$(exists "$D/counts.tsv")"
}

case_singleton_allowed() {
    STUB_SAM=$T/bad.sam STUB_READS=$((14 * N + 2)) run -w
    ok "exit status" 0 "$RC"
    ok "singletons" 1 "$(field singletons)"
    ok "kept" $((8 * N + 2)) "$(field kept)"
    ok "written" $((8 * N)) "$(field written)"
    ok "warning" \
        "wrote $((8 * N)) reads, but the filter keeps $((8 * N + 2)); 1 reads lost their mate" \
        "$(field warning)"
}

case_output_links_to_input() {
    echo original > "$D/raw.fastq.gz"
    ln -s raw.fastq.gz "$D/S1_R1_001.fastq.gz"
    run
    ok "exit status" 1 "$RC"
    ok "input untouched" original "$(cat "$D/raw.fastq.gz")"
}

#
# The cases do not depend on each other, so they run at the same time, each
# in its own folder.
#
mapfile -t CASES < <(declare -F | awk '$3 ~ /^case_/ { print $3 }')
for c in "${CASES[@]}"; do
    D=$T/$c
    mkdir "$D"
    "$c" > "$D/result" 2>&1 &
done
wait

FAIL=0
for c in "${CASES[@]}"; do
    echo "${c#case_}"
    cat "$T/$c/result"
    grep -q '^  ok ' "$T/$c/result" || { echo "  FAIL  no result"; FAIL=1; }
    if grep -qv '^  ok ' "$T/$c/result"; then FAIL=1; fi
done

echo
if [ "$FAIL" -eq 0 ]; then echo "all passed"; else echo "SOME FAILED"; fi
exit "$FAIL"
