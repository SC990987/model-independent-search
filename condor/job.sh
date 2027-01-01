#!/bin/bash
# job.sh <sample> <first:last file> <max events, 0=all> <EOS output dir> <output name> <package tarball on EOS> <image> [tautau|notautau|-] [events to skip] [bins per output file, 0 = one file] [module: run or control] [data: collision data set]
# Runs on a Condor worker: nothing from /uscms/home or /uscms_data is visible here.
set -u
SAMPLE=$1; FILES=$2; NMAX=$3; EOSDIR=$4; OUT=$5; PKG=$6; IMG=$7; SEL=${8:-}; SKIP=${9:-0}; [ "$SEL" = "-" ] && SEL=""; MAXBINS=${10:-0}; MOD=${11:-run}; DATA=${12:-}; [ "$DATA" = data ] && DATA=--data || DATA=""
cd "$_CONDOR_SCRATCH_DIR" || exit 10
echo "host $(hostname) start $(date)"; mkdir -p tmp cache
tar xzf code.tgz || exit 11
PROXY=$(readlink -f "$X509_USER_PROXY"); cp "$PROXY" ./px; chmod 600 ./px
CERTS=/etc/grid-security/certificates; [ -d "$CERTS" ] || CERTS=/cvmfs/grid.cern.ch/etc/grid-security/certificates
run() { APPTAINER_CACHEDIR=$PWD/cache APPTAINER_TMPDIR=$PWD/tmp apptainer exec --cleanenv --no-home -B /cvmfs -B "$CERTS" -B "$PWD:/srv" --pwd /srv \
  --env X509_USER_PROXY=/srv/px --env X509_CERT_DIR="$CERTS" --env PYTHONNOUSERSITE=1 --env PYTHONPATH=/srv/.python_packages:/srv --env HOME=/srv \
  --env NUMBA_CACHE_DIR=/srv/cache --env MPLCONFIGDIR=/srv/cache --env XDG_CACHE_HOME=/srv/cache --env TMPDIR=/srv/tmp --env OMP_NUM_THREADS=1 --env OPENBLAS_NUM_THREADS=1 "$IMG" "$@"; }
run xrdcp -s "root://cmseos.fnal.gov/$PKG" pkg.tgz || { echo "cannot fetch packages"; exit 12; }
tar xzf pkg.tgz && rm pkg.tgz
run python -m "mis.$MOD" $DATA --sample "$SAMPLE" --files "$FILES" --max-events "$NMAX" --skip-events "$SKIP" --max-bins "$MAXBINS" --select "$SEL" --stage --out out.npz 2>&1 | grep -v Warning; rc=${PIPESTATUS[0]}
# rc 3: some input files could not be read; the output is still consistent (its sum of weights covers only what was read), so it is kept,
# but the job ends with exit code 3 so that it shows up as incomplete.
{ [ $rc -eq 0 ] || [ $rc -eq 3 ]; } && [ -s out.npz ] || { echo "classifier failed rc=$rc"; rm -f px; exit 13; }
# out.npz and, if the job wrote several outputs to stay within memory, out.p1.npz, out.p2.npz, ... -> <name>.npz, <name>.p1.npz, ...
ok=1
for f in out.npz out.p*.npz; do
  [ -s "$f" ] || continue; t="${OUT%.npz}${f#out}"; c=0
  for k in 1 2 3; do run xrdcp -s "$f" "root://cmseos.fnal.gov/$EOSDIR/$t" && c=1 && break; sleep 30; done
  [ $c = 1 ] || ok=0
done
rm -f px out*.npz *.root code.tgz; [ "$ok" = 1 ] || exit 14
echo "copied to $EOSDIR/$OUT, end $(date)"; [ $rc -eq 3 ] && { echo "INCOMPLETE: some input files failed"; exit 3; }; exit 0
