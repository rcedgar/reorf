#!/bin/bash
# Build bin/reorf, then run the correctness tests. Run from bash/.
# Arguments go to test_orfs.py, e.g. ./test_orfs.bash --seed 7 --rounds 3
set -e
make -s -C .. -j 16
python3 ../py/test_orfs.py "$@"
