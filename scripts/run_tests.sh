#!/bin/bash
# run_tests.sh STORE : every test that needs the merged simulation; logs in .cache/tests_*.log. The slow grouping test runs next to the others.
cd "$(dirname "$(readlink -f "$0")")/.."; O=$1; t() { n=$1; shift; ./env.sh python "$@" > .cache/tests_$n.log 2>&1; }
t grouping tests/scan_test.py $O grouping 0/1 3 & G=$!
t truth tests/test_truth.py $O; t peaks tests/scan_test.py $O peaks 0/1 4
t closuret tests/scan_test.py $O closuret 0/1 3 & a=$!; t closurest tests/scan_test.py $O closurest 0/1 3 & wait $a $!
t nullt tests/scan_test.py $O nullt 0/8 3 & a=$!; t nullst tests/scan_test.py $O nullst 0/8 3 & wait $a $!
t null tests/scan_test.py $O null 0/8 3 & a=$!; t nulls tests/scan_test.py $O nulls 0/8 3 & wait $a $!
t closure tests/scan_test.py $O closure 0/1 5; t nbw tests/null_by_weight.py $O; t trust tests/test_trust_rule.py $O; t labels_tt tests/test_labels_tt.py $O; t finder_plan scripts/finder_plan.py $O; wait $G
grep -lE "Traceback|Error" .cache/tests_*.log
