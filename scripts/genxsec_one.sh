#!/bin/bash
# genxsec_one.sh <NanoAODSIM dataset> <n MiniAOD files> <outdir>
# Runs GenXSecAnalyzer on the MiniAOD parent, in a private CMSSW area inside .cache (never in the user's CMSSW area).
REPO=$(cd "$(dirname "$0")/.." && pwd -P); DS=$1; N=$2; OUT=$3; mkdir -p "$OUT"
TAG=$(echo "$DS" | awk -F/ '{print $2"__"$3}'); LOG=$OUT/$TAG.log
PAR=$(timeout 60 dasgoclient -query="parent dataset=$DS" | head -1)
[ -z "$PAR" ] && { echo "FAIL noparent" > "$LOG"; exit 1; }
FILES=$(timeout 60 dasgoclient -query="file dataset=$PAR" | head -n "$N" | sed 's#^#root://cms-xrd-global.cern.ch/#' | paste -sd,)
export SCRAM_ARCH=el9_amd64_gcc12 HOME_SAVE=$HOME
( cd "$REPO/.cache/xsec/CMSSW_15_1_2/src" && eval "$(scramv1 runtime -sh)" && cd "$REPO/.cache/tmp" && \
  XSEC_FILES="$FILES" timeout "${XSEC_TIMEOUT:-300}" cmsRun "$REPO/scripts/genxsec_cfg.py" ) > "$LOG" 2>&1
echo "parent $PAR nfiles $N" >> "$LOG"
