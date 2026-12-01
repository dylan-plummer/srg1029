"""Step 3 of the independent check: no label class of any of the 134 seed graphs can host the 9-set of an induced
srg(189,100,55,50). Uses only the stored seed adjacency matrices and our own partner lists from step 2.
For each seed and labels e != f, read off the link between the label blocks (vertex 49e + 7x + y <-> label e, point
(x, y)): check that (e,z) ~ (f,w) iff z = w or slope(w - z) lies in a 4-set D_ef, and record D_ef. A 9-set T in block e
must admit a partner for every D_ef (f != e). For an affine map h, the admissible sets of hT are the images of those of
T under the permutation of directions induced by the linear part of h, so it suffices to test, for every orbit
representative R and every induced permutation pi, whether pi(need_e) is contained in the list of R.
usage: final_check.py OUR_LISTS.tsv"""
import sys
from itertools import combinations
from pathlib import Path
import numpy as np
from partner_lists import slope, MASKS
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify_srg import decode_graph6

ROOT = Path(__file__).resolve().parents[2]
FILES = [ROOT / 'counts/srg1029_geometry_20261124/srg1029_affine_80.g6',
         ROOT / 'counts/schedule_trades_20261125/graphs/srg1029_affine_new54.g6']
MIDX = {m: i for i, m in enumerate(MASKS)}


def direction_perms():
    vec = [(1, k) for k in range(7)] + [(0, 1)]
    perms = set()
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if (a * d - b * c) % 7:
                        perms.add(tuple(slope(a * x + b * y, c * x + d * y) for (x, y) in vec))
    assert len(perms) == 336
    return [np.array([MIDX[tuple(sorted(p[i] for i in m))] for m in MASKS]) for p in perms]


def bits(ks):
    lo = hi = 0
    for k in ks:
        if k < 64: lo |= 1 << k
        else: hi |= 1 << (k - 64)
    return lo, hi


def main():
    rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if l.strip()]
    assert len(rows) == 21225
    lists = [list(map(int, r[2].split())) if r[2] else [] for r in rows]
    LL = [bits(L) for L in lists if len(L) >= 17]
    Llo = np.array([x for x, _ in LL], dtype=np.uint64); Lhi = np.array([y for _, y in LL], dtype=np.uint64)
    PI = direction_perms()
    # positive control: 17 admissible sets of one representative, moved by a direction permutation, must be detected
    big = next(L for L in lists if len(L) >= 17)
    inv = {tuple(p): None for p in PI}
    for p in PI[:5]:
        moved = [int(np.flatnonzero(p == k)[0]) for k in big[:17]]          # pi^{-1}(subset): pi(moved) = subset
        assert any(np.any(((np.uint64(bits(q[moved])[0]) & ~Llo) | (np.uint64(bits(q[moved])[1]) & ~Lhi)) == 0) for q in PI)
    print('positive control: hosts are detected for moved admissible lists', flush=True)
    pts = [(x, y) for x in range(7) for y in range(7)]
    lines = [l.strip() for f in FILES for l in open(f, 'rb') if l.strip()]
    assert len(lines) == 134
    hosts = 0; minneed = 99; tested = 0
    for gi, line in enumerate(lines):
        A = decode_graph6(line).astype(bool)
        needs = {}
        for e in range(21):
            need = set()
            for f in range(21):
                if f == e: continue
                B = A[49 * e:49 * e + 49, 49 * f:49 * f + 49]
                D = sorted({slope(pts[w][0] - pts[z][0], pts[w][1] - pts[z][1]) for z in range(49) for w in range(49) if z != w and B[z, w]})
                assert len(D) == 4
                expect = np.array([[z == w or slope(pts[w][0] - pts[z][0], pts[w][1] - pts[z][1]) in D for w in range(49)] for z in range(49)])
                assert np.array_equal(B, expect), (gi, e, f)
                need.add(MIDX[tuple(D)])
            needs[e] = need
        for e, need in needs.items():
            minneed = min(minneed, len(need)); tested += 1
            ok = False
            for pi in PI:
                lo, hi = bits(pi[list(need)])
                if np.any(((np.uint64(lo) & ~Llo) | (np.uint64(hi) & ~Lhi)) == 0):
                    ok = True; break
            if ok:
                hosts += 1; print(f'graph {gi} label {e}: a 9-set with all {len(need)} partners EXISTS', flush=True)
        if gi % 20 == 0:
            print(f'  graph {gi} done', flush=True)
    print(f'seed graphs 134, labels tested {tested}, smallest number of distinct D_ef per label {minneed}, '
          f'representatives with >= 17 admissible sets {len(LL)}, labels that could host a 9-set: {hosts}', flush=True)
    assert minneed >= 17 and hosts == 0
    print('RESULT no label class of any of the 134 seed graphs can host a 9-set: no induced srg(189,100,55,50)')


if __name__ == '__main__':
    main()
