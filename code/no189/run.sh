#!/bin/sh
# Independent check that no affine seed graph contains an induced srg(189,100,55,50) (about 30 minutes, 4 cores).
# Step 0 only enumerates orbit representatives: it compiles the census program of counts/radial1030_20261201/
# restriction/ with its output filter removed (all 21,225 representatives are printed). Steps 1-3 are our own code.
set -e
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
TMP=${TMPDIR:-/tmp}/no189_$$; mkdir -p "$TMP"
sed 's/if (good.size()>=17) {/if (true) {/' ../../counts/radial1030_20261201/restriction/nine_sets.cpp > "$TMP/all.cpp"
g++ -O3 -std=c++20 "$TMP/all.cpp" -o "$TMP/all" && "$TMP/all" > "$TMP/all_reps.txt"
$PY -B burnside.py                                          # step 1: 21,225 orbits
$PY -B partner_lists.py "$TMP/all_reps.txt" "$TMP/our_lists.tsv" 4   # step 2: inequivalence + our partner lists
cmp "$TMP/our_lists.tsv" our_lists.tsv && echo "lists identical to the stored our_lists.tsv"
$PY -B final_check.py "$TMP/our_lists.tsv"                  # step 3: the 134 stored seed graphs
