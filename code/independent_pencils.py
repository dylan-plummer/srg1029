"""Independent check of the two-pencil switching (written from the text only).

For a schedule, choose two directions d, e and a set F of seven labels that is a spanning 2-factor of K7
in both labelings L_d and L_e.  Choose h lines of direction d (union S) and h lines of direction e (union T),
h in {1,2,3}, m = h(7-h).  The switching set Y (infinity outside) is F x (S minus T), (E minus F) x (T minus S),
and E x R for 25 - m points R chosen among the points in both or neither.  Checks:
  * Y gives a +-1 eigenvector for -21 of the 1030 Seidel matrix and a strongly regular graph of degree 525;
  * the common-factor counts (unordered pairs of directions with a common factor) for the three new
    schedules are 28, 42, 28, and each such factor is a 2-factor in exactly two directions;
  * our own Burnside count of the orbits of the group K = {(x,y) -> (lx+a, ly+b)} of order 294 on the data
    (S, T, R) for fixed ordered d, e, F:  2,945,447,068, 116,343,288, 21,669,396 for h = 1, 2, 3;
  * the totals for the 54 new seeds: orbit count x sum over seeds of (ordered choices / projective image),
    where each new schedule has one seed with image of order 7 and 17 with trivial image;
  * the combined degree-504 lower bound.
Usage: independent_pencils.py [trials]
"""
import sys
import random
from fractions import Fraction
from itertools import combinations
from math import comb
import numpy as np
from independent_triangle import PIS, POINTS, labellings, graph, srg_check, two_factors

from pathlib import Path
STARTERS = Path(__file__).resolve().parent.parent / 'counts' / 'srg1029_geometry_20261124' / 'starters.txt'
ORIG = [0, 1, 7, 3, 18, 14, 20, 19, 17, 2, 8, 5, 16, 6, 9, 12, 13, 15, 11, 4, 10]


def lines_of(d, c):
    if d == 7:
        return {(c, y) for y in range(7)}
    return {(x, (d * x + c) % 7) for x in range(7)}


def common_factors(L):
    facs = [set(two_factors(L, d)) for d in range(8)]
    pairs = {}
    for a, b in combinations(range(8), 2):
        for F in facs[a] & facs[b]:
            pairs.setdefault((a, b), []).append(F)
    for (a, b), Fs in pairs.items():
        for F in Fs:
            assert sum(F in facs[d] for d in range(8)) == 2
    return pairs


def pencil_switch(A, d, e, F, h, rng):
    S = set().union(*(lines_of(d, c) for c in rng.sample(range(7), h)))
    T = set().union(*(lines_of(e, c) for c in rng.sample(range(7), h)))
    m = h * (7 - h)
    other = [z for z in POINTS if (z in S) == (z in T)]
    assert len(S - T) == len(T - S) == m and len(other) == 49 - 2 * m
    R = set(rng.sample(other, 25 - m))
    w = np.ones(1030, dtype=np.int64)
    for i, z in enumerate(POINTS):
        for lab in range(21):
            neg = (z in R) or (z in S - T and lab in F) or (z in T - S and lab not in F)
            if neg:
                w[21 * i + lab] = -1
    assert all(np.sum(w[lab:1029:21] == -1) == 25 for lab in range(21))
    Sd = np.zeros((1030, 1030), dtype=np.int64)
    Sd[:1029, :1029] = 1 - np.eye(1029, dtype=np.int64) - 2 * A
    Sd[1029, :1029] = Sd[:1029, 1029] = 1
    assert np.array_equal(Sd @ w, -21 * w)
    G = ((w[:, None] * Sd * w[None, :]) < 0).astype(np.int64)
    srg_check(G, 525, 260, 275)


def poly_coeff(cycles, k):
    """Coefficient of z^k in prod (1 + z^c)."""
    p = [1] + [0] * k
    for c in cycles:
        for i in range(k, c - 1, -1):
            p[i] += p[i - c]
    return p[k]


def plane_orbits(h):
    """Burnside over K on (S, T, R), with S a set of h vertical lines x = c and T of h horizontal lines y = c."""
    m = h * (7 - h)
    total = 0
    order = 0
    for l in range(1, 7):
        for a in range(7):
            for b in range(7):
                order += 1
                fx = lambda x: (l * x + a) % 7
                fy = lambda y: (l * y + b) % 7
                for Sx in combinations(range(7), h):
                    if {fx(x) for x in Sx} != set(Sx):
                        continue
                    for Ty in combinations(range(7), h):
                        if {fy(y) for y in Ty} != set(Ty):
                            continue
                        other = [(x, y) for x in range(7) for y in range(7) if (x in Sx) == (y in Ty)]
                        seen, cyc = set(), []
                        for z in other:
                            if z in seen:
                                continue
                            n, u = 0, z
                            while u not in seen:
                                seen.add(u)
                                u = (fx(u[0]), fy(u[1]))
                                n += 1
                            cyc.append(n)
                        total += poly_coeff(cyc, 25 - m)
    assert order == 294 and total % 294 == 0
    return total // 294


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rng = random.Random(1030)
    counts = []
    starters = [list(map(int, l.split()[1:])) for l in open(STARTERS) if l.startswith('HIT')]
    assert len(starters) == 16 and starters[0] == ORIG
    early = [sum(len(v) for v in common_factors(labellings(p)).values()) for p in starters]
    print(f'earlier 16 starters: (pair, common factor) choices {early}', flush=True)
    tested = [p for p, n in zip(starters, early) if n][:1]
    for name, pi in [('earlier starter with common factors', q) for q in tested] + [(f'new schedule {i}', p) for i, p in enumerate(PIS, 1)]:
        L = labellings(pi)
        A = graph(L)
        pairs = common_factors(L)
        n = sum(len(v) for v in pairs.values())
        if name.startswith('new'):
            counts.append(n)
        for h in (1, 2, 3):
            for _ in range(trials):
                (d, e), Fs = rng.choice(sorted(pairs.items()))
                if rng.random() < 0.5:
                    d, e = e, d
                pencil_switch(A, d, e, rng.choice(Fs), h, rng)
        print(f'{name}: {n} (pair, common factor) choices; pencil switchings h=1,2,3 -> srg(1030,525,260,275)', flush=True)
    assert counts == [28, 42, 28]
    orbits = [plane_orbits(h) for h in (1, 2, 3)]
    assert orbits == [2945447068, 116343288, 21669396]
    weight = sum(2 * n * (Fraction(1, 7) + 17) for n in counts)      # ordered choices; images of order 7 and 1
    assert weight == 3360
    new = [o * 3360 for o in orbits]
    assert new == [9896702148480, 390913447680, 72809170560]
    old = [4948351074240, 195456723840, 36404585280]
    assert [x // o for x, o in zip(old, orbits)] == [1680] * 3 and all(x % o == 0 for x, o in zip(old, orbits))
    total = 265553727072224 + sum(new) + sum(old) + 10692159521400
    assert total == 291786523743704
    print(f'plane orbits {orbits}; new-seed totals {new}; earlier-seed totals = 1680 x orbits; '
          f'degree-504 lower bound {total:,}')


if __name__ == '__main__':
    main()
