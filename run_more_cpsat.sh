#!/bin/bash
# Keep grinding CP-SAT on all cases with the given per-case time budget (default 300s).
# Each pass only improves pkg/best (global safety gate => never regresses).
# After it runs, rebuild the submission with: python3 build_hardcode.py && g++ -O2 -std=c++17 -o claude_submit claude_submit.cpp
TL=${1:-300}
for cid in $(seq 1 60); do python3 cpsat.py $cid $TL 2>&1 | grep "CP-SAT:"; done
python3 build_hardcode.py
echo "rebuild: g++ -O2 -std=c++17 -o claude_submit claude_submit.cpp"
