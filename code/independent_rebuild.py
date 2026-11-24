"""Independent rebuild of srg(1029,500,235,250) from the displayed permutation only (numpy).
Checks the balance lemma, builds the graph from the definition, checks the SRG identity and spectrum, and compares
with graphs/srg1029_500_235_250.g6.  python independent_rebuild.py"""
import itertools
from pathlib import Path
import numpy as np
from verify_srg import read_graph6, check_srg

E = list(itertools.combinations(range(7), 2)); idx = {e: i for i, e in enumerate(E)}
pi = [0, 1, 7, 3, 18, 14, 20, 19, 17, 2, 8, 5, 16, 6, 9, 12, 13, 15, 11, 4, 10]


def lab(i, t):
    if t == 7:
        return E[i]
    a, b = E[i]
    return E[pi[idx[tuple(sorted(((a - t) % 7, (b - t) % 7)))]]]


def slope(dx, dy):
    return 7 if dx == 0 else dy * pow(dx, -1, 7) % 7


counts = {sum(bool(set(lab(i, t)) & set(lab(j, t))) for t in range(8)) for i, j in itertools.combinations(range(21), 2)}
assert counts == {4}
print('balance lemma: every pair meets in exactly 4 of 8 labellings')
V = [(i, x, y) for i in range(21) for x in range(7) for y in range(7)]
A = np.zeros((1029, 1029), dtype=np.uint8)
for u, (i, x, y) in enumerate(V):
    for w, (j, X, Y) in enumerate(V):
        if i != j and ((x, y) == (X, Y) or not set(lab(i, slope((X - x) % 7, (Y - y) % 7))) & set(lab(j, slope((X - x) % 7, (Y - y) % 7)))):
            A[u, w] = 1
check_srg(A, (1029, 500, 235, 250))
ev, mult = np.unique(np.round(np.linalg.eigvalsh(A.astype(float)), 6), return_counts=True)
print('srg(1029,500,235,250) verified; spectrum', {float(e): int(m) for e, m in zip(ev, mult)})
stored = read_graph6(Path(__file__).resolve().parent.parent / 'graphs' / 'srg1029_500_235_250.g6')
print('identical to stored graph6:', bool((A == stored).all()))
