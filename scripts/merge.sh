#!/bin/bash
# merge.sh STORE INPUTDIR : split (4 at a time), normalise, join (4 at a time)
cd "$(dirname "$(readlink -f "$0")")/.."; O=$1; I=$2; mkdir -p $O
exec ./env.sh bash -c "for k in 0 1 2 3; do python -m mis.merge split --inp $I --out $O --k \$k/4 & done; wait; python -m mis.merge norms --inp $I --out $O; for a in 0:12 12:24 24:36 36:48; do python -m mis.merge join --out $O --part \$a & done; wait"
