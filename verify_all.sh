#!/bin/sh
# Verify every graph file (A^2 identity on all pairs), rebuild the 1029 graph two ways, and regenerate the switchings.
set -e
cd "$(dirname "$0")/code"
PY=${PYTHON:-python3}
$PY -B verify_srg.py 1029,500,235,250 ../graphs/srg1029_500_235_250.g6 ../graphs/srg1029_500_235_250_second_descendant.g6
$PY -B verify_srg.py 1030,490,225,240 ../graphs/srg1030_490_225_240.g6
$PY -B verify_srg.py 1030,525,260,275 ../graphs/srg1030_525_260_275.g6
$PY -B verify_srg.py 1030,504,253,240 ../graphs/srg1030_504_253_240.g6 ../graphs/srg1030_504_253_240_mixed.g6
$PY -B verify_srg.py 1030,490,225,240 ../graphs/srg1030_490_225_240_mixed.g6
$PY -B verify_srg.py 1029,500,235,250 ../counts/srg1029_geometry_20261124/srg1029_affine_80.g6
$PY -B independent_rebuild.py
$PY -B audit_1029.py
$PY -B switchings.py --random 5
