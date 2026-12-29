#!/bin/sh
# Rebuilds the main measurements, Table I and both figures of the paper from the tables in gaia/ (2 to 6 minutes, one thread).
# Usage: ./run_all.sh /absolute/path/to/python3 [/absolute/path/to/main.tex]
# Needs numpy and scipy; matplotlib for step 6. With the LaTeX source of the paper as second argument the printed numbers are compared at the end.
set -e
cd "$(dirname "$0")"; PY=${1:-python3}; export OPENBLAS_NUM_THREADS=1; mkdir -p out figures
for s in step1_function step2_binaries step3_red_clump step4_third_distance step5_quasars step6_figures step8_version2 step9_record; do $PY $s.py > out/$s.txt; done
if [ -f input/clocks.npz ]; then $PY step7_clocks.py > out/step7_clocks.txt; else $PY step7_clocks.py; fi
(cd independent_check && $PY contrast.py > contrast.txt)
if [ -n "$2" ]; then $PY check_numbers.py "$2"; fi
