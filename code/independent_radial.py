"""Independent check of the radial switchings (written from counts/radial1030_20261201/RESULTS.md only).

Fix the plane origin. For each direction d choose a set B_d of labels whose images under the labelling L_d form
a spanning regular subgraph of K7, such that every label lies in exactly four of the eight B_d. The switching
set Y (infinity outside) is: all 21 labels at the origin, and B_d at the six other points of the line through the
origin in direction d. Counted family: split the eight labellings into two groups of four. On the first group
B_d is a triangle plus a disjoint four-cycle (105 choices per labelling); on the second group B_d is the
complement of such a factor, and the two groups of factors have the same sum of label indicator vectors.
Checks:
  * random members (all three new schedules, placement = identity) give a +-1 eigenvector for -21 of the 1030
    Seidel matrix, a strongly regular graph of degree 525, |Aut| = 6 (bliss), and points with 7 / 14 / 21
    labels in Y in numbers 24 / 24 / 1;
  * our own count of balanced choices for every split of the eight labellings into 4 + 4, by a meet-in-the-
    middle tally of the sums of indicator vectors; reports the splits that give 548428, 550930, 551109.
Usage: independent_radial.py [trials per schedule]
"""
import sys
import random
from itertools import combinations
import numpy as np
import igraph as ig
from independent_triangle import PIS, POINTS, EDGES, labellings, graph, srg_check, slope

ORIGIN = (0, 0)
CLAIMED = [548428, 550930, 551109]


def tri_c4_factors(L, d):
    """Label sets F (|F| = 7) whose L_d-images are a triangle plus a disjoint 4-cycle on the 7 symbols."""
    out = []
    for tri in combinations(range(7), 3):
        rest = [v for v in range(7) if v not in tri]
        a = rest[0]
        for b, c, dd in [(rest[1], rest[2], rest[3]), (rest[1], rest[3], rest[2]), (rest[2], rest[1], rest[3])]:
            cyc = [a, b, c, dd]                       # 4-cycle a-b-c-dd-a (three distinct cycles on 4 points)
            edges = {tuple(sorted(p)) for p in combinations(tri, 2)}
            edges |= {tuple(sorted((cyc[i], cyc[(i + 1) % 4]))) for i in range(4)}
            inv = {L[d][e]: e for e in range(21)}     # label of an edge of K7 in chart d
            idx = {EDGES[i]: i for i in range(21)}
            out.append(frozenset(inv[idx[x]] for x in edges))
    assert len(out) == 105 and len(set(out)) == 105
    return out


def switched(A, Y):
    n = len(A) + 1                                     # infinity = last vertex, isolated
    G = np.zeros((n, n), dtype=np.int64); G[:-1, :-1] = A
    y = np.zeros(n, dtype=bool); y[list(Y)] = True
    cross = np.logical_xor.outer(y, y)
    G = np.where(cross, 1 - G, G); np.fill_diagonal(G, 0)
    return G


def radial_Y(B):
    """B[d] = set of labels on the six non-origin points of the line through the origin in direction d."""
    Y = set()
    for i, z in enumerate(POINTS):
        labs = range(21) if z == ORIGIN else B[slope(ORIGIN, z)]
        Y |= {21 * i + e for e in labs}
    return Y


def tally(facs4):
    """Counts of the sums of indicator vectors over ordered choices of one factor per labelling."""
    enc = lambda F: sum(5 ** e for e in F)            # base-5 code; multiplicities <= 4
    P = [np.array([enc(F) for F in fs], dtype=np.int64) for fs in facs4]
    left = (P[0][:, None] + P[1][None, :]).ravel()
    right = (P[2][:, None] + P[3][None, :]).ravel()
    s = (left[:, None] + right[None, :]).ravel()
    vals, cnt = np.unique(s, return_counts=True)
    return dict(zip(vals.tolist(), cnt.tolist()))


def decompose(facs4, v):
    """One ordered choice (one factor per labelling) whose indicator sum has base-5 code v."""
    enc = lambda F: sum(5 ** e for e in F)
    P = [[enc(F) for F in fs] for fs in facs4]
    right = {}
    for k, a in enumerate(P[2]):
        for l, b in enumerate(P[3]):
            right.setdefault(a + b, (k, l))
    for i, a in enumerate(P[0]):
        for j, b in enumerate(P[1]):
            if v - a - b in right:
                k, l = right[v - a - b]
                return [facs4[0][i], facs4[1][j], facs4[2][k], facs4[3][l]]
    return None


def main():
    trials = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rng = random.Random(1)
    for s, pi in enumerate(PIS):
        L = labellings(pi)
        A = graph(L)
        srg_check(A, 500, 235, 250)
        facs = [tri_c4_factors(L, d) for d in range(8)]
        G1, G2 = (0, 1, 2, 3), (4, 5, 6, 7)
        t1, t2 = tally([facs[d] for d in G1]), tally([facs[d] for d in G2])
        common = sorted(set(t1) & set(t2))
        c0 = sum(t1[v] * t2[v] for v in common)
        print(f'schedule {s + 1}: balanced choices, labellings L_0..L_3 vs L_4,L_5,L_6,L_inf: {c0} (claimed {CLAIMED[s]}); {len(common)} common sums', flush=True)
        for t in range(trials):
            v = rng.choice(common)
            f, g = decompose([facs[d] for d in G1], v), decompose([facs[d] for d in G2], v)
            assert f and g
            B = {}
            for d, F in zip(G1, f): B[d] = set(F)
            for d, F in zip(G2, g): B[d] = set(range(21)) - set(F)
            assert all(sum(e in B[d] for d in range(8)) == 4 for e in range(21))
            Y = radial_Y(B)
            assert len(Y) == 525
            S = 1 - 2 * np.pad(A, ((0, 1), (0, 1))) - np.eye(1030, dtype=np.int64)
            x = np.array([-1 if v in Y else 1 for v in range(1030)])
            assert np.array_equal(S @ x, -21 * x)
            G = switched(A, Y)
            srg_check(G, 525, 260, 275)
            gi = ig.Graph.Adjacency(G.tolist(), mode='undirected')
            aut = int(gi.count_automorphisms(sh='fl'))
            per_point = {}
            for i, z in enumerate(POINTS):
                k = sum((21 * i + e) in Y for e in range(21))
                per_point[k] = per_point.get(k, 0) + 1
            assert aut == 6 and per_point == {21: 1, 7: 24, 14: 24}, (aut, per_point)
            print(f'schedule {s + 1} trial {t}: srg(1030,525,260,275), |Aut| = {aut}, points by #labels {per_point}', flush=True)
        if c0 != CLAIMED[s]:
            cache = {}
            def tal(G):
                if G not in cache: cache[G] = tally([facs[d] for d in G])
                return cache[G]
            def count(G1x):
                G2x = tuple(d for d in range(8) if d not in G1x)
                a, b = tal(G1x), tal(G2x)
                return sum(c * b.get(v, 0) for v, c in a.items())
            counts = {G: count(G) for G in combinations(range(8), 4) if 0 in G}
            hits = [k for k, v in counts.items() if v == CLAIMED[s]]
            print(f'  over the 35 splits: claimed value attained by {hits}', flush=True)
            assert hits, 'claimed count not attained by any split'
    print('total 2*17*sum =', 2 * 17 * sum(CLAIMED), '(claimed 56,115,878)')
    assert 2 * 17 * sum(CLAIMED) == 56115878
    assert 291786523743704 + 56115878 == 291786579859582


if __name__ == '__main__':
    main()
