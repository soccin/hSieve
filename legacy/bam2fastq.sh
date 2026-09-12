#!/bin/bash


LSF_EXEC="bsub -o LSF/ -J B2F -R \"rusage[mem=5]\" -n 7"

SDIR="$( cd "$( dirname "$0" )" && pwd )"

module load samtools

function usage {
    echo "usage: bam2fastq.sh [-t TAG] [-L] [-n] BAM [ReNameFASTQ]"
    echo ""
    echo "Convert BAM file to FASTQ format using Picard tools"
    echo ""
    echo "Options:"
    echo "  -t TAG    Specify a tag (currently parsed but not used)"
    echo "  -L        Submit job to LSF cluster"
    echo "  -n        Dry-run mode (print command without executing)"
    echo ""
    echo "Arguments:"
    echo "  BAM           Input BAM file"
    echo "  ReNameFASTQ   Optional output name (default: extract from BAM @RG SM tag)"
    exit
}

CMD_PREFIX=""
DRY_RUN=""
while getopts "t:Ln" arg; do
    case $arg in
        t)
            TAG=$OPTARG
            ;;
        L)
            CMD_PREFIX=$LSF_EXEC
            ;;
        n)
            DRY_RUN=1
            ;;
        *)
            usage
            ;;
    esac
done
shift $((OPTIND-1))

bam=$1

if [ "$#" == "0" ]; then
    usage
fi

if [ "$#" == "2" ]; then
    base=$2
else
    base=$(
        samtools view -H $bam \
        | egrep "^@RG" \
        | head -1 \
        | tr '\t' '\n' \
        | fgrep SM: \
        | cut -f2 -d: \
        | sed 's/^s_//'
    )
fi

bam_to_fastq() {

  D1=$(echo $bam | md5sum - | awk '{print $1}' | perl -ne '/^(.)/;print $1')

  ODIR=FASTQ/Project_NNNN/$D1/Sample_$base
  echo $ODIR
  echo base=$base, bam=$bam

  mkdir -p $ODIR

  picardV2 RevertSam I=$bam SANITIZE=true COMPRESSION_LEVEL=0 O=/dev/stdout \
      | picardV2 SamToFastq I=/dev/stdin \
          INCLUDE_NON_PF_READS=true \
          F=$ODIR/${base}_L000_R1_000.fastq \
          F2=$ODIR/${base}_L000_R2_000.fastq \
          FU=$ODIR/${base}_L000_UP_000.fastq


  gzip $ODIR/${base}_L000_R1_000.fastq &
  gzip $ODIR/${base}_L000_R2_000.fastq &
  gzip $ODIR/${base}_L000_UP_000.fastq
  wait

}

export -f bam_to_fastq
export D1 ODIR base bam

if [ -n "$DRY_RUN" ]; then
    echo "$0 $bam $base"
else
    $CMD_PREFIX bam_to_fastq
fi

