#!/bin/bash
# fetch.sh TAG : copy finished job outputs from EOS to .cache/merge/TAG/in (reads EOS only; skips files already here)
cd "$(dirname "$(readlink -f "$0")")/.."; T=$1; D=.cache/merge/${2:-$T}/in; mkdir -p $D
eos root://cmseos.fnal.gov ls /store/user/scampbel/model-independent-search/$T | grep npz | while read f; do [ -s $D/$f ] || echo $f; done > .cache/tmp/todo_$T.txt
export T D; [ -s .cache/tmp/todo_$T.txt ] && ./env.sh xargs -a .cache/tmp/todo_$T.txt -P 6 -I{} sh -c "xrdcp -s root://cmseos.fnal.gov//store/user/scampbel/model-independent-search/$T/{} $D/{}.part && mv $D/{}.part $D/{}"
echo "$(ls $D/*.npz | wc -l) outputs here, $(du -sh $D | cut -f1)"
