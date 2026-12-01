# Independent check: no induced srg(189,100,55,50) in the 134 seed graphs

Our own code, written from `counts/radial1030_20261201/restriction/RESULTS.md`; `run.sh` reruns everything
(about 30 minutes on 4 cores; needs g++, numpy and OR-Tools).

1. `burnside.py`: Burnside's lemma over all 98,784 elements of AGL(2,7) gives 21,225 orbits on the 9-subsets of
   AG(2,7) (`step1.log`).
2. `partner_lists.py`: the 21,225 representatives printed by the census program (its output filter removed; this is
   the only use of its code) have 21,225 distinct canonical forms under AGL(2,7), so they are a complete set of orbit
   representatives. For each representative T and each of the 70 four-sets D of directions, a CP-SAT model decides
   whether a 9-set T' exists with every point of T' having exactly 5 neighbors in T and every point of T exactly 5 in
   T' (z ~ w iff z = w or slope(w - z) in D); every witness is verified. The lists equal the census lists for all
   21,225 representatives; 1,926 have at least 17 sets (`step2.log`, `our_lists.tsv`).
3. `final_check.py`: reads the stored adjacency of all 134 seed graphs, checks that the link between any two label
   blocks is "same point, or slope in a 4-set D_ef", and records the D_ef. Every label needs at least 17 distinct
   sets, and no label of any seed admits a 9-set with partners for all of them, even after any change of affine
   coordinates (all 336 permutations of the directions induced by GL(2,7)). A positive control checks that the test
   detects hosts (`step3.log`).
