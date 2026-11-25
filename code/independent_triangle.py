"""Independent check of the three new cyclic schedules and the triangle switching (written from the text only).

For each new permutation pi of the 21 edges of K7 (lexicographic indices):
  * the labellings L_t(e) = pi(e - t), t in F7, and L_inf = id are balanced: two distinct edges meet in
    exactly 4 of the 8 labellings;
  * the graph on E x AG(2,7) is srg(1029,500,235,250);
  * the number of admissible partitions (three labellings, E = F1+F2+F3, F_i a 2-factor of K7 in its own
    labelling), summed over the C(8,3) triples of labellings, is 966, 980, 1001;
  * random triangle switchings (three lines of the three slopes with distinct pairwise intersections,
    F_i on the whole of line i, all 21 labels on 18 random positions off the triangle) give a +-1
    eigenvector for -21 of the 1030 Seidel matrix and a strongly regular graph of degree 525 or 504.
Also evaluates the class count  sum_s P_s * 294 * C(31,18) * (1/2058 + 17/294).
Usage: independent_triangle.py [trials per schedule]
"""
import sys
import random
from fractions import Fraction
from itertools import combinations, product
from math import comb
import numpy as np

PIS = [
    [0, 18, 13, 5, 8, 6, 3, 20, 14, 2, 7, 11, 9, 19, 10, 15, 17, 4, 1, 12, 16],
    [0, 13, 20, 12, 17, 10, 3, 15, 14, 4, 7, 6, 5, 19, 9, 18, 1, 16, 8, 2, 11],
    [0, 5, 2, 20, 9, 18, 6, 4, 12, 19, 16, 8, 13, 17, 7, 10, 1, 14, 3, 15, 11],
]
EDGES = list(combinations(range(7), 2))
INDEX = {e: i for i, e in enumerate(EDGES)}
INF = 7                      # slope index of the vertical direction


def shift(i, t):
    a, b = EDGES[i]
    return INDEX[tuple(sorted(((a - t) % 7, (b - t) % 7)))]


def labellings(pi):
    """L[d][e] = edge index of the label of e in slope d (d = 0..6 finite, 7 vertical)."""
    L = [[pi[shift(e, t)] for e in range(21)] for t in range(7)]
    L.append(list(range(21)))
    return L


def meets(i, j):
    return bool(set(EDGES[i]) & set(EDGES[j]))


def check_balance(L):
    for e, f in combinations(range(21), 2):
        assert sum(meets(L[d][e], L[d][f]) for d in range(8)) == 4


POINTS = list(product(range(7), repeat=2))


def slope(z, w):
    dx, dy = (w[0] - z[0]) % 7, (w[1] - z[1]) % 7
    return INF if dx == 0 else dy * pow(dx, -1, 7) % 7


def graph(L):
    disj = np.array([[[e != f and not meets(L[d][e], L[d][f]) for f in range(21)] for e in range(21)]
                     for d in range(8)], dtype=np.int64)
    A = np.zeros((1029, 1029), dtype=np.int64)
    for i, z in enumerate(POINTS):
        for j, w in enumerate(POINTS):
            block = (1 - np.eye(21, dtype=np.int64)) if i == j else disj[slope(z, w)]
            A[21 * i:21 * i + 21, 21 * j:21 * j + 21] = block          # vertex (e, z) = 21*index(z) + e
    return A


def srg_check(A, k, lam, mu):
    n = len(A)
    assert np.array_equal(A, A.T) and not A.diagonal().any() and np.all(A.sum(1) == k), (k, set(A.sum(1)))
    assert np.array_equal(A @ A, (k - mu) * np.eye(n, dtype=np.int64) + (lam - mu) * A + mu)


def two_factors(L, d):
    out = []
    for F in combinations(range(21), 7):
        deg = [0] * 7
        for e in F:
            for v in EDGES[L[d][e]]:
                deg[v] += 1
        if all(x == 2 for x in deg):
            out.append(frozenset(F))
    assert len(out) == 465
    return out


def partitions(L):
    facs = [set(two_factors(L, d)) for d in range(8)]
    total, examples = 0, []
    full = frozenset(range(21))
    for a, b, c in combinations(range(8), 3):
        for F1 in facs[a]:
            for F2 in facs[b]:
                if F1 & F2:
                    continue
                F3 = full - F1 - F2
                if F3 in facs[c]:
                    total += 1
                    examples.append(((a, F1), (b, F2), (c, F3)))
    return total, examples


def line(d, c):
    """Points of the line of slope d through (0, c) (d finite) or x = c (d vertical)."""
    if d == INF:
        return {(c, y) for y in range(7)}
    return {(x, (d * x + c) % 7) for x in range(7)}


def triangle_switch(A, example, rng):
    while True:
        lines = [line(d, rng.randrange(7)) for (d, _) in example]
        corners = [lines[0] & lines[1], lines[1] & lines[2], lines[0] & lines[2]]
        if all(len(c) == 1 for c in corners) and len(set().union(*corners)) == 3:
            break
    tri = set().union(*lines)
    off = [z for z in POINTS if z not in tri]
    assert len(tri) == 18 and len(off) == 31
    full = set(rng.sample(off, 18))
    w = np.ones(1030, dtype=np.int64)
    for i, z in enumerate(POINTS):
        for e in range(21):
            neg = z in full or any(z in ln and e in F for ln, (_, F) in zip(lines, example))
            if neg:
                w[21 * i + e] = -1
    assert all(np.sum(w[e:1029:21] == -1) == 25 for e in range(21))
    S = np.zeros((1030, 1030), dtype=np.int64)
    S[:1029, :1029] = 1 - np.eye(1029, dtype=np.int64) - 2 * A
    S[1029, :1029] = S[:1029, 1029] = 1
    assert np.array_equal(S @ w, -21 * w)
    T = w[:, None] * S * w[None, :]
    G = (T < 0).astype(np.int64)
    k = int(G.sum(1)[0])
    if k == 525:
        srg_check(G, 525, 260, 275)
    else:
        srg_check(G, 504, 253, 240)
    return k


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    rng = random.Random(20261125)
    P = []
    for s, pi in enumerate(PIS, 1):
        L = labellings(pi)
        check_balance(L)
        A = graph(L)
        srg_check(A, 500, 235, 250)
        total, examples = partitions(L)
        P.append(total)
        degs = [triangle_switch(A, rng.choice(examples)[:], rng) for _ in range(trials)]
        print(f'schedule {s}: balanced, srg(1029,500,235,250), admissible partitions {total}, '
              f'{trials} random triangle switchings -> srg degrees {degs}', flush=True)
    assert P == [966, 980, 1001]
    N = sum(p * 294 * comb(31, 18) * (Fraction(1, 2058) + Fraction(17, 294)) for p in P)
    assert N.denominator == 1
    print(f'triangle-switch classes: {int(N):,}')


if __name__ == '__main__':
    main()
