#!/bin/bash
# run_tests_data.sh STORE : only the tests that use QCD from the collision data sideband (suffix d, see run_tests.sh); logs in .cache/tests_*.log. Two run at once, three processes each.
cd "$(dirname "$(readlink -f "$0")")/.."; O=$1; t() { n=$1; shift; ./env.sh python "$@" > .cache/tests_$n.log 2>&1; }
t model_data tests/test_model_data.py $O; t sideband_vs_sim scripts/sideband_vs_sim.py $O; t strict_cover scripts/strict_cover.py $O 6
t nulldft tests/scan_test.py $O nulldft 0/8 3 & a=$!; t nulldt tests/scan_test.py $O nulldt 0/8 3 & wait $a $!
t nulldyft tests/scan_test.py $O nulldyft 0/8 3 & a=$!; t nulldxft tests/scan_test.py $O nulldxft 0/8 3 10 & wait $a $!
t closuredft tests/scan_test.py $O closuredft 0/1 3 & a=$!; t closuredyft tests/scan_test.py $O closuredyft 0/1 3 & wait $a $!
