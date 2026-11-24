"""Distinguish the two-graph descendants, then count fibre and layer switchings."""
from collections import Counter
from itertools import combinations, product
from math import comb
from extensions import G6, HERE, read_graph6


def triangles_through_neighbourhood(rows, vertex):
    # Each triangle of the induced graph on the neighbours is one 4-clique through vertex.
    pool=rows[vertex]
    total=0
    while pool:
        lo=pool & -pool
        i=lo.bit_length()-1
        pool ^= lo
        later=pool & rows[i]
        while later:
            lo=later & -later
            j=lo.bit_length()-1
            later ^= lo
            total+=(later & rows[j]).bit_count()
    return total


def cycles(perm):
    remaining=set(range(len(perm)))
    answer=[]
    while remaining:
        j=next(iter(remaining)); size=0
        while j in remaining:
            remaining.remove(j);size+=1;j=perm[j]
        answer.append(size)
    return tuple(sorted(answer))


def fixed_subsets(lengths,size):
    poly=[1]+[0]*size
    for d in lengths:
        for i in range(size,d-1,-1):
            poly[i]+=poly[i-d]
    return poly[-1]


def main():
    original=read_graph6(G6.read_bytes())
    desc=read_graph6((HERE/'srg1029_second_descendant.g6').read_bytes())
    a=triangles_through_neighbourhood(original,0)
    counts={j:triangles_through_neighbourhood(desc,j) for j in (0,1,48,1028)}
    assert any(c!=a for c in counts.values())
    print('4-cliques through every original vertex',a,'in second descendant',counts)
    plane=list(product(range(7),repeat=2))
    plane_cycles=Counter()
    for a,b,c,s,u in product(range(7),range(7),range(7),(1,2,4),range(1,7)):
        perm=[7*((u*x+a)%7)+(u*(c*x+s*y)+b)%7 for x,y in plane]
        plane_cycles[cycles(perm)]+=1
    terms=sum(n*fixed_subsets(typ,24) for typ,n in plane_cycles.items())
    assert sum(plane_cycles.values())==6174 and terms%6174==0
    print('degree 490 fibre-switch classes',comb(21,10)//21, 'of',comb(21,10),'labelled cuts')
    print('degree 525 plane-switch classes',terms//6174,'of',comb(49,24),'labelled cuts')
    for typ,n in sorted(plane_cycles.items()):
        print('cycles', sorted(Counter(typ).items()), 'multiplicity',n,'fixed cuts',fixed_subsets(typ,24))


if __name__=='__main__':
    main()
