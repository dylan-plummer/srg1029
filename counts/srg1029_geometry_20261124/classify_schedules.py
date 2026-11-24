"""Classify affine-plane assignments of the balanced C7:C3 starters up to graph isomorphism."""
import csv
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path

import pynauty

HERE=Path(__file__).resolve().parent
E=list(combinations(range(7),2))
SLOPES=tuple(range(8))


def pgl():
    group=set()
    for a,b,c,d in product(range(7),repeat=4):
        if (a*d-b*c)%7==0:continue
        def direction(x,y):
            return (y*pow(x%7,-1,7))%7 if x%7 else 7
        row=tuple(direction(a+b*t,c+d*t) for t in range(7))+(direction(b,d),)
        group.add(row)
    assert len(group)==336
    return group


def placements():
    group=pgl()
    remain=set(permutations(SLOPES));reps=[]
    while remain:
        rep=min(remain);reps.append(rep)
        remain.difference_update(tuple(rep[i] for i in g) for g in group)
    assert len(reps)==120
    return reps


def schedules(starter):
    def edge(e,t):
        if t==7:return e
        i=E.index(tuple(sorted((p-t)%7 for p in e)))
        return E[starter[i]]
    stars=[[[i for i,e in enumerate(E) if j in edge(e,t)] for j in range(7)] for t in SLOPES]
    for e,f in combinations(range(21),2):
        assert sum(any(e in star and f in star for star in row) for row in stars)==4
    return stars


def representation(stars):
    # Coloured vertices: objects, slopes, 56 stars, affine points and affine lines.
    blocks=[range(21),range(21,29),range(29,85),range(85,134),range(134,190)]
    adjacency={i:set() for i in range(190)}
    def link(i,j):adjacency[i].add(j);adjacency[j].add(i)
    for d in SLOPES:
        for j,star in enumerate(stars[d]):
            sid=29+7*d+j
            for obj in star:link(obj,sid)
        for h in range(7):
            line=134+7*d+h;link(21+d,line)
    for x,y in product(range(7),repeat=2):
        for d in SLOPES:
            h=x if d==7 else (y-d*x)%7
            link(85+7*x+y,134+7*d+h)
    def graph(assignment):
        adj={i:v.copy() for i,v in adjacency.items()}
        for d,o in enumerate(assignment):
            for j in range(7):
                sid=29+7*o+j
                adj[21+d].add(sid);adj[sid].add(21+d)
        return pynauty.Graph(190,adjacency_dict=adj,vertex_coloring=[set(c) for c in blocks])
    return graph


def main():
    starters=[tuple(map(int,line.split()[1:])) for line in (HERE/'starters.txt').read_text().splitlines() if line.startswith('HIT ')]
    places=placements()
    classes={};standard=set();counts=Counter()
    with (HERE/'schedules.tsv').open('w') as out:
        writer=csv.writer(out,delimiter='\t',lineterminator='\n')
        writer.writerow(['starter_ordinal','schedules_at_slopes_0_to_7','isomorphism_class','automorphism_order'])
        orders=[]
        for i,starter in enumerate(starters):
            make=representation(schedules(starter))
            for perm in places:
                g=make(perm);cert=pynauty.certificate(g)
                if cert not in classes:
                    classes[cert]=len(classes)
                    _,size,exp,_,_=pynauty.autgrp(g)
                    orders.append(round(size*10**exp))
                idx=classes[cert]
                if perm==SLOPES:standard.add(idx)
                counts[idx]+=1
                writer.writerow([i+1,''.join(map(str,perm)),idx+1,orders[idx]])
    print('starters',len(starters),'direction assignments modulo PGL',len(places),'uncoloured graph classes',len(classes))
    print('original assignment',len(standard),'classes',sorted(i+1 for i in standard))
    print('full group orders',sorted(Counter(orders).items()))
    print('indexed assignments per class',sorted(Counter(counts.values()).items()))


if __name__=='__main__':
    main()
