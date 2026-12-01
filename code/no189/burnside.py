"""Step 1 of the independent check: the number of AGL(2,7)-orbits on 9-subsets of AG(2,7), by Burnside's lemma.
For each group element, the number of fixed 9-sets is the coefficient of x^9 in prod over cycles of (1 + x^len)."""
from collections import Counter
from math import comb
P = [(x, y) for x in range(7) for y in range(7)]
idx = {p: i for i, p in enumerate(P)}
types = Counter()
G = 0
for a in range(7):
    for b in range(7):
        for c in range(7):
            for d in range(7):
                if (a * d - b * c) % 7 == 0:
                    continue
                for s in range(7):
                    for t in range(7):
                        perm = [idx[((a * x + b * y + s) % 7, (c * x + d * y + t) % 7)] for (x, y) in P]
                        seen = [False] * 49; cyc = []
                        for i in range(49):
                            if not seen[i]:
                                L = 0; j = i
                                while not seen[j]:
                                    seen[j] = True; j = perm[j]; L += 1
                                cyc.append(L)
                        types[tuple(sorted(cyc))] += 1; G += 1
def fixed9(cyc):
    poly = [1] + [0] * 9
    for L in cyc:
        new = poly[:]
        for k in range(10 - L):
            new[k + L] += poly[k]
        poly = new
    return poly[9]
total = sum(n * fixed9(c) for c, n in types.items())
assert G == 98784 and total % G == 0
print('|AGL(2,7)| =', G, '| cycle types', len(types), '| orbits on 9-subsets =', total // G, '| C(49,9) =', comb(49, 9))
