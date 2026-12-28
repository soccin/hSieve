# Environment variables of the head job. Sourced by 00.SETUP.sh and hSieve.sh.
# The Nextflow version is set here and nowhere else.
# shellcheck shell=bash
export NXF_VER=26.10.9
export NXF_HOME=/scratch/core001/bic/socci/HSieve/nextflow_home
# New work folder each time this file is sourced (format 20261227_193000).
# To resume a run, hSieve.sh sets NXF_WORK back to that run's folder.
NXF_WORK=/scratch/core001/bic/socci/HSieve/$(date +%Y%m%d_%H%M%S)
export NXF_WORK
export NXF_OPTS='-Xms1g -Xmx4g'
