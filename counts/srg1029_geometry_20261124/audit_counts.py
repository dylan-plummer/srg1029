"""Independent standard-library checks on graph6 files, odd subsets and orbit totals."""
import csv
import hashlib
from collections import Counter, defaultdict
from itertools import product
from math import comb
from pathlib import Path

HERE=Path(__file__).resolve().parent


def decode(data):
    data=data.rstrip(b'\r\n')
    n=int(''.join(format(c-63,'06b') for c in data[1:4]),2)
    assert data[:1]==b'~' and len(data)==4+(comb(n,2)+5)//6
    bits=''.join(format(c-63,'06b') for c in data[4:])
    adj=[0]*n
    for j in range(1,n):
        off=comb(j,2)
        earlier=int(bits[off:off+j][::-1],2)
        adj[j]|=earlier
        while earlier:
            lo=earlier&-earlier
            adj[lo.bit_length()-1]|=1<<j
            earlier-=lo
    return adj


def members(mask):
    while mask:
        lo=mask&-mask
        yield lo.bit_length()-1
        mask-=lo


def edge_cliques(rows,u,v):
    common=rows[u]&rows[v]
    return sum((rows[w]&common).bit_count() for w in members(common))//2


def odd_fives(rows,p,q):
    # An admissible third point makes (p,q,w) odd. Join two such points
    # when together with p they make an odd triple. Count its triangles.
    allbits=(1<<len(rows))-1
    neighbours=rows[q]^rows[p]
    if (rows[p]>>q)&1: neighbours ^= allbits
    neighbours &= ~((1<<p)|(1<<q))
    sub={}
    for w in members(neighbours):
        row=rows[w]^rows[p]
        if (rows[p]>>w)&1: row ^= allbits
        sub[w]=row&neighbours
    acc=0
    for w,row in sub.items():
        for j in members(row>>(w+1)):
            acc+=(row&sub[j+w+1]).bit_count()
    assert acc%3==0
    return acc//3


def direct_burnside(order):
    # Each projective C3 on the eight directions is conjugate to a diagonal
    # group (its two eigendirections are rational in F7). Scalars are present.
    ss=(1,2,4) if order>294 else (1,)
    cs=range(7) if order==6174 else (0,)
    dist=Counter()
    for a,b,c,s,u in product(range(7),range(7),cs,ss,range(1,7)):
        remaining=set(product(range(7),repeat=2)); lens=[]
        while remaining:
            p=next(iter(remaining));ct=0
            while p in remaining:
                remaining.remove(p);ct+=1
                x,y=p;p=((a+u*x)%7,(b+u*(s*y+c*x))%7)
            lens.append(ct)
        dist[tuple(sorted(lens))]+=1
    assert sum(dist.values())==order
    total=0
    for parts,ct in dist.items():
        # Coefficient for 24 points, grouping the cycles of equal lengths.
        polynomial={0:1}
        for size,m in Counter(parts).items():
            new=Counter()
            for power,coeff in polynomial.items():
                for k in range(min(m,(24-power)//size)+1):
                    new[power+k*size]+=coeff*comb(m,k)
            polynomial=new
        total+=ct*polynomial.get(24,0)
    assert total%order==0
    return total//order


def main():
    for path in sorted(HERE.glob('srg1030*.g6')):
        k,lam,mu=map(int,path.stem.split('_')[1:])
        rows=decode(path.read_bytes())
        assert all(r.bit_count()==k for r in rows)
        assert all((rows[i]&r).bit_count()==(lam if r>>i&1 else mu)
                   for j,r in enumerate(rows) for i in range(j))
        print('all pairs verified',path.name,flush=True)
    with (HERE/'pivot_certificates.tsv').open() as f:
        witnesses=defaultdict(list)
        for r in list(csv.reader(f,delimiter='\t'))[1:]:
            idx,q,p,h=map(int,r);witnesses[idx].append((q,p,h))
    with (HERE/'affine_audit.tsv').open() as f:
        summary=list(csv.DictReader(f,delimiter='\t'))
    native={int(x) for r in summary for x in r['sorted_4_clique_counts_through_one_vertex_per_fibre'].split(',')}
    signatures=defaultdict(list)
    for r in summary:signatures[r['sorted_4_clique_counts_through_one_vertex_per_fibre']].append(int(r['class']))
    ambiguous={i for ids in signatures.values() if len(ids)>1 for i in ids}
    extra={}
    with (HERE/'srg1029_affine_80.g6').open('rb') as f:
        for idx,info in enumerate(summary,1):
            blob=next(f)
            assert hashlib.sha256(blob).hexdigest()==info['graph6_sha256']
            rows=decode(blob)
            if idx in ambiguous:
                # The ambiguous classes are both vertex-transitive. This multiset
                # therefore provides a graph invariant independent of the vertex.
                extra[idx]=Counter(edge_cliques(rows,0,v) for v in members(rows[0]))
            rows.append(0)
            for q,p,n in witnesses[idx]:
                assert n not in native and odd_fives(rows,p,q)==n
    assert len(ambiguous)==2 and len(set(tuple(sorted(v.items())) for v in extra.values()))==2
    print('pair of classes sharing vertex four-clique counts separated by edge counts',sorted(ambiguous))
    print('odd-five certificates independently checked',sum(map(len,witnesses.values())))
    sums=Counter()
    orbit_counts={o:direct_burnside(o) for o in (294,882,6174)}
    with (HERE/'two_graph_counts.tsv').open() as f:
        for r in list(csv.reader(f,delimiter='\t'))[1:]:
            idx,order,old,desc,n490,n525=map(int,r)
            assert old==len(witnesses[idx]) and desc==old+1
            assert n490*(order//294)==comb(21,10) and n525==orbit_counts[order]
            sums.update({1029:desc,490:n490,504:n525})
    print('independent fixed-set enumeration and totals',dict(sums))


if __name__=='__main__':
    main()
