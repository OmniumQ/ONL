#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python run.py
python graph.py
python dynamic_dimension.py
python R2_recheck/run.py
python legacy_recheck/regress.py
python assemble.py
