#!/bin/bash
#
# hSieve SETUP
#
# Run once after cloning, from the project folder:
#   ./hSieve/00.SETUP.sh
#
# Installs Nextflow in hSieve/bin and checks the tools of conf/TOOLS.sh.
#

set -eu

PDIR=$(dirname "$(readlink -f "$0")")
START_DIR=$PWD

log() {
    echo "[$(date '+%F %T')] $*"
}

#
# Install nextflow in hSieve/bin
#
# conf/ENV.sh sets NXF_VER (the pinned version) and NXF_HOME, so the
# install does not write to the home folder.
#

# shellcheck source=conf/ENV.sh
source "$PDIR/conf/ENV.sh"
# shellcheck source=conf/TOOLS.sh
source "$PDIR/conf/TOOLS.sh"

# Never write to the node's /tmp
mkdir -p /localscratch/soccin/hSieve
SETUP_TMP=$(mktemp -d -p /localscratch/soccin/hSieve setup_XXXXXX)
export TMPDIR=$SETUP_TMP
export NXF_OPTS="$NXF_OPTS -Djava.io.tmpdir=$SETUP_TMP"

mkdir -p "$PDIR/bin"
cd "$PDIR/bin"
curl -s https://get.nextflow.io | bash
cd "$START_DIR"

if [ ! -x "$PDIR/bin/nextflow" ]; then
    log "ERROR: Nextflow was not installed in $PDIR/bin" >&2
    exit 1
fi
echo
log "Installed nextflow $NXF_VER in $PDIR/bin"

#
# Check the tools
#

MISSING=()
for tool in "$BWA_BIN/bwa" "$SAMTOOLS_BIN/samtools" "$R_BIN/Rscript"; do
    if [ -x "$tool" ]; then
        log "Found $tool"
    else
        MISSING+=("$tool")
    fi
done
if [ -x "$R_BIN/Rscript" ]; then
    for pkg in optparse tidyverse fs glue patchwork; do
        if "$R_BIN/Rscript" --no-init-file -e "library($pkg)" >/dev/null 2>&1
        then
            log "Found R package $pkg"
        else
            MISSING+=("R package $pkg (library $R_LIBS)")
        fi
    done
fi

if [ "${#MISSING[@]}" -gt 0 ]; then
    log "ERROR: missing, see conf/TOOLS.sh:" >&2
    printf '  %s\n' "${MISSING[@]}" >&2
    exit 1
fi
log "Setup complete."
