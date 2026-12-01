"""Step 2 of the independent check (our own code; the census copy only supplies the 21,225 orbit representatives).
(a) the representatives are pairwise inequivalent under AGL(2,7): canonical form = min over all 98,784 affine maps of
    the image bitmask; with Burnside's count 21,225 this makes them a complete set of orbit representatives;
(b) for every representative T and every 4-set D of the 8 directions, decide with CP-SAT whether a 9-set T' exists such
    that, in the graph z ~ w iff z = w or slope(w - z) in D, every point of T' has exactly 5 neighbors in T and every
    point of T has exactly 5 neighbors in T'. Compare the resulting lists with the census lists.
Points are p = 7x + y <-> (x, y); slope(dx, dy) = dy/dx, vertical = 7; D indexes combinations(range(8), 4).
usage: partner_lists.py ALL_REPS.txt OUT.tsv WORKERS"""
import sys
from itertools import combinations
from multiprocessing import Pool
import numpy as np
from ortools.sat.python import cp_model

INV = {1: 1, 2: 4, 3: 5, 4: 2, 5: 3, 6: 6}
def slope(dx, dy):
    dx, dy = dx % 7, dy % 7
    return 7 if dx == 0 else dy * INV[dx] % 7
DIR = np.array([[slope(w // 7 - z // 7, w % 7 - z % 7) if w != z else -1 for w in range(49)] for z in range(49)])
MASKS = list(combinations(range(8), 4))
ADJ = []
for D in MASKS:
    A = np.isin(DIR, D) | np.eye(49, dtype=bool)
    ADJ.append(A.astype(np.int64))


def partner(T, A):
    t = np.zeros(49, dtype=np.int64); t[T] = 1
    elig = np.flatnonzero(A @ t == 5)
    if len(elig) < 9:
        return False
    sub = A[np.ix_(T, elig)]                  # rows: points of T, columns: eligible points
    if (sub.sum(1) < 5).any() or ((1 - sub).sum(1) < 4).any():
        return False
    m = cp_model.CpModel(); y = [m.NewBoolVar('') for _ in elig]
    m.Add(sum(y) == 9)
    for r in sub:
        m.Add(sum(y[j] for j in np.flatnonzero(r)) == 5)
    s = cp_model.CpSolver(); s.parameters.num_workers = 1; s.parameters.max_time_in_seconds = 600
    st = s.Solve(m)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE, cp_model.INFEASIBLE), st
    if st == cp_model.INFEASIBLE:
        return False
    Tp = elig[[j for j in range(len(elig)) if s.Value(y[j])]]       # verify the witness
    tp = np.zeros(49, dtype=np.int64); tp[Tp] = 1
    assert len(Tp) == 9 and (A[np.ix_(Tp, T)].sum(1) == 5).all() and (A[np.ix_(T, Tp)].sum(1) == 5).all()
    return True


def work(line):
    w = line.split(); mask = int(w[0]); theirs = sorted(map(int, w[2:]))
    T = [p for p in range(49) if mask >> p & 1]
    assert len(T) == 9 and int(w[1]) == len(theirs)
    ours = [k for k in range(70) if partner(T, ADJ[k])]
    return mask, ours, theirs


def canon_all(masks):
    pts = [(x, y) for x in range(7) for y in range(7)]
    perms = []
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for d in range(7):
                    if (a * d - b * c) % 7:
                        for s in range(7):
                            for t in range(7):
                                perms.append([7 * ((a * x + b * y + s) % 7) + (c * x + d * y + t) % 7 for (x, y) in pts])
    P = np.array(perms, dtype=np.int64); assert len(P) == 98784
    bit = np.int64(1) << np.arange(49, dtype=np.int64)
    canon = set()
    for mask in masks:
        T = [p for p in range(49) if mask >> p & 1]
        canon.add(int((bit[P[:, T]]).sum(1).min()))
    return canon


if __name__ == '__main__':
    lines = [l for l in open(sys.argv[1]) if l.strip()]
    assert len(lines) == 21225
    canon = canon_all([int(l.split()[0]) for l in lines])
    print('distinct canonical forms among the representatives:', len(canon), flush=True)
    assert len(canon) == 21225
    with Pool(int(sys.argv[3])) as pool, open(sys.argv[2], 'w') as out:
        mism = 0; n = 0; big = 0
        for mask, ours, theirs in pool.imap(work, lines, chunksize=20):
            n += 1; big += len(ours) >= 17
            if ours != theirs:
                mism += 1; print('MISMATCH', mask, ours, theirs, flush=True)
            out.write(f'{mask}\t{len(ours)}\t' + ' '.join(map(str, ours)) + '\n')
            if n % 2000 == 0:
                print(f'  {n} representatives, mismatches {mism}', flush=True)
    print(f'representatives {n}; lists equal to the census: {n - mism}; mismatches {mism}; with >= 17 sets: {big}', flush=True)
