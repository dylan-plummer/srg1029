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
$PY -B verify_srg.py 1029,500,235,250 ../counts/schedule_trades_20261125/graphs/srg1029_affine_new54.g6 ../counts/schedule_trades_20261125/graphs/S1_1029_500.g6 ../counts/schedule_trades_20261125/graphs/S2_1029_500.g6 ../counts/schedule_trades_20261125/graphs/S3_1029_500.g6
$PY -B verify_srg.py 1030,490,225,240 ../counts/schedule_trades_20261125/graphs/S1_1030_490.g6 ../counts/schedule_trades_20261125/graphs/S2_1030_490.g6 ../counts/schedule_trades_20261125/graphs/S3_1030_490.g6
$PY -B verify_srg.py 1030,504,253,240 ../graphs/srg1030_504_253_240_triangle.g6 ../counts/schedule_trades_20261125/graphs/S1_1030_504.g6 ../counts/schedule_trades_20261125/graphs/S2_1030_504.g6 ../counts/schedule_trades_20261125/graphs/S3_1030_504.g6
$PY -B independent_rebuild.py
$PY -B audit_1029.py
$PY -B switchings.py --random 5
$PY -B verify_srg.py 1030,504,253,240 ../graphs/srg1030_504_253_240_pencils_h1.g6 ../graphs/srg1030_504_253_240_pencils_h2.g6 ../graphs/srg1030_504_253_240_pencils_h3.g6
$PY -B independent_triangle.py 1
$PY -B independent_pencils.py 1
$PY -B verify_srg.py 1030,525,260,275 ../graphs/srg1030_525_260_275_radial.g6
$PY -B verify_srg.py 1030,504,253,240 ../graphs/srg1030_504_253_240_radial.g6
$PY -B independent_radial.py 1
# Longer: no induced srg(189,100,55,50) in the 134 seeds (about 30 minutes on 4 cores):
#   PYTHON=$PY no189/run.sh
#   (cd ../counts/radial1030_20261201/restriction && python check.py)   # the original census, needs g++
# Longer: the 1134 new descendants (about 25 minutes on 6 cores, needs pynauty):
#   (cd ../counts/schedule_trades_20261125 && python export_deck.py)   # writes graphs/all_1134_1029.g6.gz, SHA-256 per record in descendant_index.tsv
#   python independent_new_classes.py ../counts/srg1029_geometry_20261124/srg1029_affine_80.g6 \
#       ../counts/schedule_trades_20261125/graphs/srg1029_affine_new54.g6 ../counts/schedule_trades_20261125/graphs/all_1134_1029.g6.gz
