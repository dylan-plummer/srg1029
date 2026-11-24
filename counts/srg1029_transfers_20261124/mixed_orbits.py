"""Count both mixed switching families up to ordinary graph isomorphism."""
import csv
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

import pynauty

HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'srg1029_geometry_20261124'
sys.path.insert(0,str(OLD))
from classify_schedules import E, representation, schedules
from switch_classes import cycles, fixed_subsets

def joint_action(gens, points):
    ix={x:i for i,x in enumerate(points)}
    generators=[tuple(ix[g[x]] for x in points) for g in gens]
    identity=tuple(range(len(points)))
    seen={identity};todo=[identity]
    while todo:
        p=todo.pop()
        for g in generators:
            q=tuple(g[x] for x in p)
            if q not in seen:seen.add(q);todo.append(q)
    return seen

def nontrivial_slices():
    groups=defaultdict(list)
    for subset in combinations(range(21),10):
        deg=[0]*7; weights=[0]*21
        for e in subset:
            a,b=E[e];deg[a]+=1;deg[b]+=1;weights[e]=5
        key=bytes(12+weights[e]-deg[a]-deg[b] for e,(a,b) in enumerate(E))
        groups[key].append(sum(1<<i for i in subset))
    return [tuple(v) for v in groups.values() if len(v)>1]

def representative(typ):
    p=[];start=0
    for k in typ:
        p.extend(start+(j+1)%k for j in range(k));start+=k
    return p

def induced_edge_map(p):
    return [E.index(tuple(sorted((p[a],p[b])))) for a,b in E]

def map_mask(x,mapping):
    answer=0
    while x:
        lo=x&-x
        answer|=1<<mapping[lo.bit_length()-1];x^=lo
    return answer

@cache
def fixed_factors(typ):
    p=induced_edge_map(representative(typ))
    return sum(map_mask(f,p)==f for f in FACTORS)

@cache
def pencil_orbits(typ):
    p=induced_edge_map(representative(typ))
    total=0
    for blocks in SLICES:
        images=[map_mask(m,p) for m in blocks]
        if set(images)!=set(blocks):continue
        loc=cycles(tuple(blocks.index(x) for x in images))
        for parts,number in LINE_ACTION.items():
            ways=1
            for k in parts:ways*=sum(l for l in loc if k%l==0)
            total+=number*(ways-loc.count(1))
    assert total%42==0
    return total//42

def symbols(stars,perm):
    data=[frozenset(row) for row in stars]
    return tuple(data.index(frozenset(perm[i] for i in s)) for s in stars)

def main():
    global SLICES,FACTORS,LINE_ACTION
    SLICES=nontrivial_slices()
    FACTORS=[]
    for subset in combinations(range(21),7):
        deg=[0]*7
        for i in subset:
            a,b=E[i];deg[a]+=1;deg[b]+=1
        if deg==[2]*7:FACTORS.append(sum(1<<i for i in subset))
    assert len(FACTORS)==465
    LINE_ACTION=Counter(cycles([(a*x+b)%7 for x in range(7)]) for a in range(1,7) for b in range(7))
    starters=[list(map(int,l.split()[1:])) for l in (OLD/'starters.txt').read_text().splitlines() if l.startswith('HIT ')]
    reps={}
    with (OLD/'schedules.tsv').open() as f:
        for r in csv.DictReader(f,delimiter='\t'):reps.setdefault(int(r['isomorphism_class']),r)
    totals=Counter()
    with (HERE/'mixed_orbits.tsv').open('w') as out:
        wr=csv.writer(out,delimiter='\t',lineterminator='\n')
        wr.writerow(['seed','order','direction_orbits','mixed_490','mixed_504'])
        for idx,r in sorted(reps.items()):
            stars=schedules(starters[int(r['starter_ordinal'])-1])
            assignment=list(map(int,r['schedules_at_slopes_0_to_7']))
            graph=representation(stars)(assignment)
            gens,m,e,_,_=pynauty.autgrp(graph)
            group=joint_action(gens,list(range(29))+list(range(85,134)))
            assert len(group)==round(m*10**e)==int(r['automorphism_order'])
            unseen=set(range(8));n490=n504=directions=0
            while unseen:
                d=min(unseen);directions+=1
                unseen-=set(g[21+d]-21 for g in group)
                stab=[g for g in group if g[21+d]==21+d]
                tile=stars[assignment[d]]
                labels={tuple(g[:21]) for g in stab}
                sym={p:cycles(symbols(tile,p)) for p in labels}
                terms=sum(pencil_orbits(typ) for typ in sym.values())
                assert terms%len(labels)==0
                n490+=terms//len(labels)
                def height(p):
                    x,y=divmod(p,7)
                    return x if d==7 else (y-d*x)%7
                layers=[[p for p in range(49) if height(p)==h] for h in (0,1)]
                rest=[p for p in range(49) if height(p)>1]
                flaggroup=[g for g in stab if all(height(g[29+line[0]]-29)==h for h,line in enumerate(layers))]
                assert len(stab)==42*len(flaggroup) and len(flaggroup)==7*len(labels)
                terms=0
                for g in flaggroup:
                    local=cycles([rest.index(g[29+p]-29) for p in rest])
                    terms+=fixed_factors(sym[tuple(g[:21])])*fixed_subsets(local,18)
                assert terms%len(flaggroup)==0
                n504+=terms//len(flaggroup)
            wr.writerow([idx,len(group),directions,n490,n504]);out.flush()
            totals.update({490:n490,504:n504})
    print('symbol cycle types and mixed pencil orbits',pencil_orbits.cache_info().currsize)
    print('mixed orbits',dict(totals))
    print('including previous exact counts',{490:16124160+totals[490],504:9827862212192+totals[504]})
if __name__=='__main__':main()
