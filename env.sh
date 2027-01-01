#!/bin/bash
# Run a command in the project container, the same image used on the Condor workers.
#   ./env.sh python -m mis.something ...
# No cmsenv, no ~/.local, all caches in .cache (git-ignored).
MIS_IMAGE=/cvmfs/unpacked.cern.ch/registry.hub.docker.com/coffeateam/coffea-dask-almalinux9:2026.12.0-py3.13
if [ "$1" = "--print-image" ]; then echo "$MIS_IMAGE"; exit 0; fi
REPO=$(cd "$(dirname "$(readlink -f "$0")")" && pwd -P)
NOBACKUP=$(readlink -f "$HOME/nobackup")
export APPTAINER_CACHEDIR=$REPO/.cache/apptainer APPTAINER_TMPDIR=$REPO/.cache/tmp
# Compiled code (numba) is cached per version of the source: numba itself only notices a change in the file that defines a function, not in
# the files that function calls, and would silently run old code after an edit elsewhere in mis/.
SRC=$(cat "$REPO"/mis/*.py | md5sum | cut -c1-12)
PROXY=${X509_USER_PROXY:-/tmp/x509up_u$(id -u)}
binds=(-B "$NOBACKUP" -B /cvmfs -B /etc/grid-security)
[ -r "$PROXY" ] && binds+=(-B "$(readlink -f "$PROXY")")
exec apptainer exec --cleanenv "${binds[@]}" \
  --env X509_USER_PROXY="$(readlink -f "$PROXY")" --env X509_CERT_DIR=/etc/grid-security/certificates \
  --env PYTHONNOUSERSITE=1 --env PYTHONPATH="$REPO/.python_packages:$REPO" --env PYTHONDONTWRITEBYTECODE=1 \
  --env PIP_CACHE_DIR="$REPO/.cache/pip" --env MPLCONFIGDIR="$REPO/.cache/mpl" --env NUMBA_CACHE_DIR="$REPO/.cache/numba/$SRC" \
  --env XDG_CACHE_HOME="$REPO/.cache" --env TMPDIR="$REPO/.cache/tmp" --env OMP_NUM_THREADS=1 --env OPENBLAS_NUM_THREADS=1 \
  --pwd "$PWD" "$MIS_IMAGE" "$@"
