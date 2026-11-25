"""Independent check that the new seeds and their descendants are new (nauty certificates).

Inputs: the 80 earlier seed graphs, the 54 new seed graphs, and the 1134 new descendants
(regenerate with counts/schedule_trades_20261125/export_deck.py; not stored in git, see README).
Checks, for every graph, the identity A^2 = 250I - 15A + 250J, and then:
  * the 54 new seeds are pairwise non-isomorphic and differ from the 80 earlier seeds;
    their automorphism groups have orders 2058 (3 graphs) and 294 (51 graphs);
  * the 1134 descendants are pairwise non-isomorphic;
  * no earlier seed is isomorphic to a new descendant.  If an earlier two-graph were isomorphic to a
    new one, the earlier seed (its descendant at infinity) would be a descendant of the new two-graph,
    so the 54 new two-graphs are new and so are all their descendants.
Usage: independent_new_classes.py OLD80.g6 NEW54.g6 ALL1134.g6.gz [workers]
"""
import gzip
import os
import sys
from collections import Counter
from multiprocessing import Pool

os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import numpy as np
import pynauty


def decode(line):
    data = line.strip()
    assert data[0] == 126
    n = ((data[1] - 63) << 12) | ((data[2] - 63) << 6) | (data[3] - 63)
    bits = np.unpackbits(np.frombuffer(bytes(c - 63 for c in data[4:]), dtype=np.uint8)[:, None], axis=1)[:, 2:].ravel()
    iu = np.triu_indices(n, 1)
    # graph6 order: for j, for i < j
    cols = np.concatenate([np.full(j, j) for j in range(n)])
    rows = np.concatenate([np.arange(j) for j in range(n)])
    A = np.zeros((n, n), dtype=np.float32)
    A[rows, cols] = bits[:len(rows)]
    return A + A.T


def work(line):
    A = decode(line)
    n = len(A)
    assert n == 1029 and np.all(A.sum(1) == 500) and not A.diagonal().any()
    assert np.array_equal(A @ A, 250 * np.eye(n, dtype=np.float32) - 15 * A + 250)
    g = pynauty.Graph(n, adjacency_dict={i: np.nonzero(A[i])[0].tolist() for i in range(n)})
    _, size, exp, _, _ = pynauty.autgrp(g)
    return pynauty.certificate(g), round(size * 10 ** exp)


def lines(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rb') as f:
        return [l for l in f if l.strip()]


def main():
    old, new, desc = (lines(p) for p in sys.argv[1:4])
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    assert (len(old), len(new), len(desc)) == (80, 54, 1134)
    with Pool(workers) as pool:
        r_old = pool.map(work, old)
        r_new = pool.map(work, new)
        r_desc = pool.map(work, desc, chunksize=8)
    c_old = {c for c, _ in r_old}
    c_new = [c for c, _ in r_new]
    c_desc = [c for c, _ in r_desc]
    assert len(c_old) == 80 and len(set(c_new)) == 54 and not (set(c_new) & c_old)
    assert sorted(Counter(o for _, o in r_new).items()) == [(294, 51), (2058, 3)]
    assert len(set(c_desc)) == 1134
    assert not (c_old & set(c_desc))
    assert set(c_new) <= set(c_desc)
    print('all 1268 graphs are srg(1029,500,235,250)')
    print('54 new seeds: pairwise non-isomorphic, none isomorphic to the 80 earlier seeds, |Aut| 2058 x3, 294 x51')
    print('1134 new descendants: pairwise non-isomorphic, none isomorphic to an earlier seed; '
          f'|Aut| distribution {sorted(Counter(o for _, o in r_desc).items())}')


if __name__ == '__main__':
    main()
