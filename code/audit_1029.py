"""Verify the distributed graph6 and its Cayley difference counts using only Python's standard library."""
import hashlib
from collections import Counter
from itertools import combinations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
G6 = HERE.parent / 'graphs' / 'srg1029_500_235_250.g6'
DEGREE = 500
IDENTITY = (0, 0, 0, 1)


def decode(blob):
    data = blob.rstrip(b'\r\n')
    assert data[0] == 126 and all(63 <= c <= 126 for c in data)
    n = sum((data[1+j]-63) << (6*(2-j)) for j in range(3))
    assert n == 1029 and len(data) == 4+(n*(n-1)//2+5)//6
    rows = [0]*n
    index = 0
    for j in range(1,n):
        for i in range(j):
            if (data[4+index//6]-63) >> (5-index%6) & 1:
                rows[i] |= 1 << j
                rows[j] |= 1 << i
            index += 1
    return rows


def multiply(g,h):
    a,b,c,s=g
    A,B,C,S=h
    return ((a+A)%7, (b+s*B+c*A)%7, (c+s*C)%7, (s*S)%7)


def inverse(g):
    a,b,c,s=g
    inv_s=pow(s,-1,7)
    return (-a%7, ((c*a-b)*inv_s)%7, -inv_s*c%7, inv_s)


def verify():
    blob=G6.read_bytes()
    print('graph6 SHA256',hashlib.sha256(blob).hexdigest())
    rows=decode(blob)
    assert all(row.bit_count()==DEGREE and not ((row>>i)&1) for i,row in enumerate(rows))
    counts=Counter((bool((rows[j]>>i)&1),(rows[i]&rows[j]).bit_count())
                   for j in range(len(rows)) for i in range(j))
    assert counts=={(True,235):257250,(False,250):271656}
    print('all unordered pairs',sum(counts.values()),dict(counts))

    elems=list(product(range(7),range(7),range(7),(1,2,4)))
    edges=list(combinations(range(7),2))
    def vertex(g):
        a,b,c,s=g
        return 49*edges.index(tuple(sorted((c,(c+s)%7))))+7*a+b
    index={g:vertex(g) for g in elems}
    assert len(set(index.values()))==1029 and index[IDENTITY]==0
    D=[g for g in elems if (rows[0]>>index[g])&1]
    assert len(D)==DEGREE and set(D)=={inverse(g) for g in D}
    assert all(multiply(g,inverse(g))==multiply(inverse(g),g)==IDENTITY for g in elems)
    for g,i in index.items():
        translated=sum(1<<index[multiply(g,d)] for d in D)
        assert translated==rows[i]
    inverse_d=[inverse(d) for d in D]
    multiplicity=Counter(multiply(g,h) for g in D for h in inverse_d)
    assert multiplicity[IDENTITY]==500
    selected=set(D)
    assert all(multiplicity[g]==(235 if g in selected else 250) for g in elems if g!=IDENTITY)
    census=Counter(multiplicity.values())
    print('all 1029 left translates agree with graph6')
    print('group difference multiplicity -> number of group elements',dict(sorted(census.items())))
    h=next(g for g in elems if any(multiply(multiply(g,d),inverse(g)) not in selected for d in D))
    d=next(d for d in D if multiply(multiply(h,d),inverse(h)) not in selected)
    print('conjugacy witness: h, d in D, h*d*h^-1 outside D',h,d,multiply(multiply(h,d),inverse(h)))
    (HERE.parent/'graphs'/'connection_set.tsv').write_text('a\tb\tc\ts\n'+''.join('\t'.join(map(str,g))+'\n' for g in D))


if __name__=='__main__':
    verify()
