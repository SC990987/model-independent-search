#!/bin/bash
# merge.sh STORE INPUTDIR [steps] : split (4 at a time), normalise, join (JOINS at a time, default 2: about 1.5 GB each, whatever the number of rows, see BLOCK in mis/merge.py).
# steps: "split norms join" (default); "norms join" joins again what is already split, for example after the splits of new inputs were added.
# ROUNDS=n (default 1; 2, 3, 4, 6, 8 or 12): split and join the 48 partitions in n rounds and remove the split files of a round when it is joined: 1/n of the disk space.
cd "$(dirname "$(readlink -f "$0")")/.."; O=$1; I=$2; ST=${3:-split norms join}; J=${JOINS:-2}; N=${ROUNDS:-1}; W=$((48 / N)); S=$((W < 4 ? W : 4)); mkdir -p $O
if [ $N -gt 1 ] && [ -e $O/split ]; then echo "$O/split exists: ROUNDS removes split files, move it away first"; exit 1; fi
./env.sh python -m mis.merge norms --inp $I --out $O || exit 1
for r in $(seq 0 $W 47); do
  P=$(for k in $(seq $r $S $((r + W - 1))); do echo $k:$((k + S)); done)
  ./env.sh bash -c "set -e; case '$ST' in *split*) for k in 0 1 2 3; do python -m mis.merge split --inp $I --out $O --part $r:$((r + W)) --k \$k/4 & p[\$k]=\$!; done; for q in \${p[@]}; do wait \$q; done;; esac; echo '$P' | xargs -P $J -I{} python -m mis.merge join --out $O --part {}" || { echo "round $r failed"; exit 1; }
  [ $N -gt 1 ] && rm -r $O/split
done; echo "merged $(ls $O/rows_*.npy | wc -l) partitions"
