#!/bin/bash
#
# test_hSieve.sh -- unit tests of the run script hSieve.sh
#
# A stand-in for Nextflow writes down its arguments and puts made-up files in
# the output folder, so no genome, no SLURM, and no Nextflow are needed.
#
# usage: TMPDIR=<folder> tests/test_hSieve.sh
#
# Files go to a new folder in TMPDIR and are left there.
#

set -uo pipefail
export LC_ALL=C

SDIR=$(dirname "$(readlink -f "$0")")
T=$(mktemp -d -p "${TMPDIR:?set TMPDIR}" test_hSieve_XXXXXX)
echo "files in $T"

#
# A copy of the run script and its settings, with work folders in $T
#
mkdir -p "$T/hSieve/bin" "$T/project"
cp "$SDIR/../hSieve.sh" "$T/hSieve/"
cp -r "$SDIR/../conf" "$T/hSieve/"
echo "export NXF_WORK=$T/work/\$(date +%s_%N)" >> "$T/hSieve/conf/ENV.sh"

# Publishes one pair, except the files named in STUB_SKIP. The path in
# units.csv has a comma.
cat > "$T/hSieve/bin/nextflow" <<'STUB'
#!/bin/bash
printf '%s\n' "$@" > args
mkdir -p "$NXF_WORK"
echo "$NXF_WORK" > work
while [ $# -gt 0 ]; do
    case $1 in
        --outdir) OUT=$2 ;;
        --project) TAG=$2 ;;
    esac
    shift
done
cat > "$OUT/runlog/units.csv" <<CSV
sample,fastq_1,fastq_2,out_1,out_2,bytes
S1,"/in/a,b/x_R1.fastq.gz","/in/a,b/x_R2.fastq.gz",x_R1.fastq.gz,x_R2.fastq.gz,10
CSV
mkdir -p "$OUT/FASTQ/Project_$TAG/Sample_S1"
for f in x_R1.fastq.gz x_R2.fastq.gz; do
    [ "$f" = "${STUB_SKIP:-}" ] || echo x > "$OUT/FASTQ/Project_$TAG/Sample_S1/$f"
done
exit "${STUB_RC:-0}"
STUB
chmod +x "$T/hSieve/bin/nextflow"

FAIL=0
ok() {
    if [ "$2" = "$3" ]; then
        echo "  ok    $1"
    else
        echo "  FAIL  $1: expected '$2', got '$3'"
        FAIL=1
    fi
}
# run ARGS: start hSieve.sh in the project folder; status in RC
run() {
    rm -f args
    RC=0
    "$T/hSieve/hSieve.sh" "$@" > log 2>&1 || RC=$?
}
said() { if grep -q -- "$1" log; then echo yes; else echo no; fi; }
resumed() { if grep -qx -- -resume args; then echo yes; else echo no; fi; }
started() { if [ -e args ]; then echo yes; else echo no; fi; }

cd "$T/project" || exit 1
echo x > sheet
chmod 444 sheet

echo "first run"
run sheet
FIRST=$(cat work)
ok "exit status" 0 "$RC"
ok "no -resume without WORK_DIR" no "$(resumed)"

echo "resume, with a read-only sheet that was copied before"
run sheet "$FIRST"
ok "exit status" 0 "$RC"
ok "-resume" yes "$(resumed)"
ok "same work folder" "$FIRST" "$(cat work)"

echo "new run in the same project folder"
run -p 00000_A sheet
ok "exit status" 0 "$RC"
ok "no -resume without WORK_DIR" no "$(resumed)"

echo "resume with a work folder that is not that of the last run"
run sheet "$FIRST"
ok "exit status" 1 "$RC"
ok "Nextflow not started" no "$(started)"
ok "names the folder to use" yes "$(said "used $(cat work)")"

echo "a FASTQ that was not published"
STUB_SKIP=x_R2.fastq.gz run -p 00000_B sheet
ok "exit status" 1 "$RC"
ok "names the file" yes "$(said "  Sample_S1/x_R2.fastq.gz")"
ok "only that file" no "$(said "  Sample_S1/x_R1.fastq.gz")"

echo "Nextflow fails"
STUB_RC=3 run sheet
ok "exit status is Nextflow's" 3 "$RC"

echo
if [ "$FAIL" -eq 0 ]; then echo "all passed"; else echo "SOME FAILED"; fi
exit "$FAIL"
