"""Regular two-graph on 1030 points and its regular members, from the 1029 graph G.

Border G with an isolated point oo.  The Seidel matrix of G+oo has eigenvalues 49^309 and (-21)^721, so it is a
regular two-graph Omega on 1030 points.  The label classes {e} x F_7^2 (21 cocliques of size 49) and the point classes
E x {z} (49 Delsarte cliques of size 21) are equitable: each vertex has 25 neighbours in every other label class
and 10 neighbours in every point class not containing it.  Hence switching G+oo on ANY 10 label classes is regular of
degree 490, and on ANY 25 point classes is regular of degree 525.  Switching to isolate a vertex v and deleting v gives
the descendant of Omega at v.  The script rebuilds these graphs from graphs/srg1029_500_235_250.g6 (vertex index
= 49*label + 7*x + y), checks them, and compares them with the stored files.
python switchings.py [--random N]
"""
import sys
from pathlib import Path
import numpy as np
from verify_srg import read_graph6, check_srg


def check(M, *prm):
    return check_srg(np.asarray(M, dtype=np.uint8), prm)

G6 = Path(__file__).resolve().parent.parent / 'graphs'


def bordered():
    A = read_graph6(G6 / 'srg1029_500_235_250.g6').astype(np.int64)
    B = np.zeros((1030, 1030), dtype=np.int64); B[:1029, :1029] = A
    return B


def switch(B, inside):
    s = np.where(inside, -1, 1)
    S = 1 - np.eye(len(B), dtype=np.int64) - 2 * B
    return ((1 - np.eye(len(B), dtype=np.int64) - S * np.outer(s, s)) // 2)


def main():
    B = bordered(); v = np.arange(1029)
    S = 1 - np.eye(1030) - 2 * B
    ev, mult = np.unique(np.round(np.linalg.eigvalsh(S), 6), return_counts=True)
    print('Seidel spectrum of G+oo', dict(zip(ev, mult)))
    jobs = [(np.r_[v // 49 < 10, False], (1030, 490, 225, 240), 'srg1030_490_225_240.g6'),
            (np.r_[v % 49 < 25, False], (1030, 525, 260, 275), 'srg1030_525_260_275.g6')]
    for inside, prm, name in jobs:
        M = switch(B, inside)
        check(M, *prm)
        stored = read_graph6(G6 / name)
        print(name, prm, 'rebuilt and stored agree:', bool((M == stored).all()))
        if prm[1] == 525:
            C = 1 - M - np.eye(1030, dtype=np.int64); check(C, 1030, 504, 253, 240)
            print('srg1030_504_253_240.g6 complement agrees:', bool((C == read_graph6(G6 / 'srg1030_504_253_240.g6')).all()))
    D = switch(B, B[0].astype(bool))[1:, 1:]
    check(D, 1029, 500, 235, 250)
    print('descendant at vertex 0 agrees with stored:',
          bool((D == read_graph6(G6 / 'srg1029_500_235_250_second_descendant.g6')).all()))
    if '--random' in sys.argv:
        rng = np.random.default_rng(1); N = int(sys.argv[sys.argv.index('--random') + 1])
        for _ in range(N):
            lab = rng.choice(21, 10, replace=False); pts = rng.choice(49, 25, replace=False)
            check(switch(B, np.r_[np.isin(v // 49, lab), False]), 1030, 490, 225, 240)
            check(switch(B, np.r_[np.isin(v % 49, pts), False]), 1030, 525, 260, 275)
        print(N, 'random label/point switchings regular and strongly regular')


if __name__ == '__main__':
    main()
