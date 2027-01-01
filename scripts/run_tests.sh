#!/bin/bash
# run_tests.sh STORE : every test that needs the merged simulation; logs in .cache/tests_*.log. At most three run at once (8 cores, 11 GB, shared).
# Region scan, null test (pseudo-data = one half, background = the other), one eighth of the classes, triggered events:
#   nullt     baseline method (known to fail: samples whose events stand for many real ones)
#   nullst    variant that accounts for a sample without events in a region, only if the sample is in the histogram (fails less)
#   nullft    complete floor: every sample of the model without events in a region counts with its zero-event limit (the method of record)
#   nullxft   the same in a world without the processes heavier than 10 real events per simulated event (the owner's limit)
#   nullxt    baseline method in a world without processes heavier than 2: checks the method itself where simulation is ample
#   nulldft, nulldt, nulldyft   QCD from the collision data sideband (only classes that it describes, Store.covered; scripts/run_tests_data.sh): complete floor, baseline, and
#             complete floor with the shape uncertainties of the detector and the theory. Need a store with NONPROMPT (batch data_sideband); skipped otherwise.
# Closure (one process removed from the background): closuret = baseline, closureft = complete floor, closurexft = floor in the 10-event world.
cd "$(dirname "$(readlink -f "$0")")/.."; O=$1; t() { n=$1; shift; ./env.sh python "$@" > .cache/tests_$n.log 2>&1; }
t grouping tests/scan_test.py $O grouping 0/1 2 & G=$!
t truth tests/test_truth.py $O; t peaks tests/scan_test.py $O peaks 0/1 4
t nullt tests/scan_test.py $O nullt 0/8 3 & a=$!; t nullst tests/scan_test.py $O nullst 0/8 3 & wait $a $!
t nullft tests/scan_test.py $O nullft 0/8 3 & a=$!; t nullxft tests/scan_test.py $O nullxft 0/8 3 10 & wait $a $!
t nullxt tests/scan_test.py $O nullxt 0/8 3 2 & a=$!; t nullxt10 tests/scan_test.py $O nullxt 0/8 3 10 & wait $a $!
t closuret tests/scan_test.py $O closuret 0/1 3 & a=$!; t closureft tests/scan_test.py $O closureft 0/1 3 & wait $a $!
t closurexft tests/scan_test.py $O closurexft 0/1 4 10
if grep -q NONPROMPT $O/norms.json; then scripts/run_tests_data.sh $O; fi
t nbw tests/null_by_weight.py $O; t trust tests/test_trust_rule.py $O; t labels_tt tests/test_labels_tt.py $O; t finder_plan scripts/finder_plan.py $O; wait $G
t label_roc scripts/label_roc.py $2 .cache/label_roc.json
grep -lE "Traceback|Error" .cache/tests_*.log
