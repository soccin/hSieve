# The tools of the pipeline. Sourced by every SLURM task (beforeScript in
# iris.config), by hSieve.sh for the steps that run in the head job, and by
# 00.SETUP.sh, which checks them. Tool paths are set here and nowhere else.
# shellcheck shell=bash
BWA_BIN=/usersoftware/core001/common/RHEL_8/bwa/v0.7.19/bin
SAMTOOLS_BIN=/admin/software/samtools/samtools-1.20/bin
R_BIN=/usersoftware/core001/common/RHEL_8/gcc-12.2.0/R/4.5.1/bin
export PATH=$BWA_BIN:$SAMTOOLS_BIN:$R_BIN:$PATH
export R_LIBS=/data1/core001/work/bic/socci/opt/lib/R/x86_64-pc-linux-gnu-library/4.5
