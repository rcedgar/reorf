#!/bin/bash
# Build bin/reorf, then time it with 1, 4 and 16 threads. Run from bash/.
set -e
make -s -C .. -j 16
python3 ../py/test_threads.py "$@"
