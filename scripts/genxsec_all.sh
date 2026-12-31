#!/bin/bash
# Run GenXSecAnalyzer for all datasets in config/samples_2018.json, 6 at a time; skips finished ones.
cd "$(dirname "$0")/.."; OUT=.cache/xsec/logs; mkdir -p $OUT
python3 -Ic 'import json
for k,s in json.load(open("config/samples_2018.json"))["samples"].items():
    n = 12 if s["group"]=="Onia" or s["process"] in ("QCD_Mu","QCD_bcToE") else 5
    print(s["dataset"], n)' | while read d n; do t=$(echo "$d" | awk -F/ '{print $2"__"$3}'); grep -q "After filter: final cross section" $OUT/$t.log 2>/dev/null || echo "$d $n $OUT"; done | XSEC_TIMEOUT=600 xargs -P 6 -L1 nice scripts/genxsec_one.sh
echo done
