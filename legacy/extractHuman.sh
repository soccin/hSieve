#!/bin/bash

bam=$1
module load samtools
ODIR=human
mkdir -p $ODIR
samtools view -h $bam \
  | awk -F'\t' '!($3 ~ /^MM10_/ || $7 ~ /^MM10_/) || $1 ~ /^@/' \
  | samtools view -b - \
  >$ODIR/$(basename ${bam/.bam/.Hs.bam})

samtools index -@ 4 $ODIR/$(basename ${bam/.bam/.Hs.bam})
