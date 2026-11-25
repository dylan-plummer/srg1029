"""Make degree-504 graphs using a two-factor in each of three different directions."""
import csv
import json
from itertools import combinations
from math import comb
from decompose import here, schedules
from catalogue import adjacency
from extensions import encode, switch
from classify_schedules import representation
import numpy as np
import pynauty


def factor_families(stars):
    # Distinct symbol names in each direction have no effect on the condition.
    bitstars = [[sum(1 << e for e in star) for star in row] for row in stars]
    factors=[set() for _ in stars]
    for edges in combinations(range(21),7):
        mask=sum(1<<e for e in edges)
        for d,row in enumerate(bitstars):
            if all((mask&h).bit_count()==2 for h in row):
                factors[d].add(mask)
    assert all(len(f)==465 for f in factors)
    return factors


def partitions(factors):
    result = 0
    example = None
    full = (1<<21)-1
    for d,e,f in combinations(range(8),3):
        for a in factors[d]:
            for b in factors[e]:
                if a&b: continue
                c=full^a^b
                if c not in factors[f]: continue
                result += 1
                if example is None: example=[(d,a),(e,b),(f,c)]
    return result,example


def line(d, point):
    x,y=divmod(point,7)
    return x if d==7 else (y-d*x)%7


def make_example(starter,example):
    ls = [(d,0 if i<2 else 1,mask) for i,(d,mask) in enumerate(example)]
    outside=[v for v in range(49) if all(line(d,v)!=a for d,a,_ in ls)]
    assert len(outside)==31
    selected=set(outside[:18])
    cut=[int(p in selected or any(line(d,p)==a and mask>>e&1 for d,a,mask in ls))
         for e in range(21) for p in range(49)]+[0]
    assert sum(cut)==525
    A=adjacency(starter,range(8))
    B=np.zeros((1030,1030),dtype=np.uint8);B[:1029,:1029]=A
    C=1-switch(B,np.array(cut,dtype=np.uint8))-np.eye(1030,dtype=np.uint8)
    (here/'graphs'/'S1_triangle_1030_504.g6').write_bytes(encode(C))
    witness={'lines':[{'direction':d,'intercept':a,'edges':[e for e in range(21) if mask>>e&1]} for d,a,mask in ls],
             'full_plane_positions':sorted(selected)}
    (here/'triangle_example.json').write_text(json.dumps(witness,indent=2)+'\n')


def main():
    starters=json.loads((here/'new_starters.json').read_text())
    totals=[]; families=[schedules(s) for s in starters]
    for i,ss in enumerate(families):
        count,example=partitions(factor_families(ss))
        assert count>0
        print('schedule',i+1,'direction-labelled partitions',count,flush=True)
        totals.append(count)
        if i==0:make_example(starters[0],example)
    seen=set();new=0
    with (here/'triangle_counts.tsv').open('w') as f:
        print('class\tgroup_order\tpartitions\ttriangle_classes',file=f)
        for r in csv.DictReader((here/'placements.tsv').open(),delimiter='\t'):
            cls=int(r['class'])
            if cls in seen:continue
            seen.add(cls);idx=int(r['schedule'])-1
            generators,_,_,_,_=pynauty.autgrp(representation(families[idx])(tuple(map(int,r['assignment']))))
            # A group element preserving this cut must preserve its three slopes.
            # Verify on generators that the slope image has size one or is cyclic
            # of order seven, with no invariant three-subset in the latter case.
            ident=tuple(range(8));slope_gens=[tuple(p[21+d]-21 for d in range(8)) for p in generators]
            image={ident};queue=[ident]
            for p in queue:
                for h in slope_gens:
                    g=tuple(h[i] for i in p)
                    if g not in image:image.add(g);queue.append(g)
            order=int(r['group_order'])
            assert order==294*len(image)
            for g in image-{ident}:
                assert all(set(ds)!={g[d] for d in ds} for ds in combinations(range(8),3))
            raw=totals[idx]*294*comb(31,18)
            assert raw%order==0
            classes=raw//order;new+=classes
            print(cls,order,totals[idx],classes,sep='\t',file=f)
    print('triangle_classes',new,flush=True)

if __name__=='__main__':main()
