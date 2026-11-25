"""Switch a 1030 two-graph using a common two-factor in two pencils of affine lines."""
import csv
import json
import sys
from collections import Counter
from itertools import combinations, product
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
PREV=HERE.parent/'schedule_trades_20261125'
sys.path.insert(0,str(PREV))
from triangle_cuts import factor_families, line
from decompose import schedules
from catalogue import adjacency
from extensions import encode, switch

AFFINE=[(l,a,b) for l in range(1,7) for a,b in product(range(7),repeat=2)]


def permute(values, l, offset):
    return frozenset((l*x+offset)%7 for x in values)


def fixed_full(affine, s, t):
    l,a,b=affine
    unseen={(x,y) for x,y in product(range(7),repeat=2) if (x in s)==(y in t)}
    k=25-len(s)*(7-len(s))
    poly=[1]+[0]*k
    while unseen:
        x,y=next(iter(unseen))
        length=0
        while (x,y) in unseen:
            unseen.remove((x,y))
            length+=1
            x,y=(l*x+a)%7,(l*y+b)%7
        for i in range(k,length-1,-1):
            poly[i]+=poly[i-length]
    return poly[k]


def orbits(h):
    sub=[frozenset(c) for c in combinations(range(7),h)]
    total=0
    for l,a,b in AFFINE:
        sx=[s for s in sub if permute(s,l,a)==s]
        ty=[t for t in sub if permute(t,l,b)==t]
        for s,t in product(sx,ty):
            total+=fixed_full((l,a,b),s,t)
    size,r=divmod(total,len(AFFINE))
    assert not r
    return size


def witness(starter, ds, mask, h):
    d,e=ds
    s=set(range(h))
    t=set(range(h))
    category=[(line(d,z) in s)-(line(e,z) in t) for z in range(49)]
    m=h*(7-h)
    full=[z for z,v in enumerate(category) if v==0][:25-m]
    cut=np.array([int(z in full or (category[z]==1 and (mask>>i)&1) or
                      (category[z]==-1 and not (mask>>i)&1))
                  for i in range(21) for z in range(49)]+[0],dtype=np.uint8)
    assert sum(map(int,cut))==525
    base=np.zeros((1030,1030),dtype=np.uint8)
    base[:1029,:1029]=adjacency(starter,range(8))
    graph=1-switch(base,cut)-np.eye(1030,dtype=np.uint8)
    (HERE/f'pencils_h{h}_1030_504.g6').write_bytes(encode(graph))
    return {'h':h,'directions':ds,'factor':[i for i in range(21) if mask>>i&1],
            'intercepts':[sorted(s),sorted(t)],'full_positions':full}


def main():
    starters=json.loads((PREV/'new_starters.json').read_text())
    ws=[orbits(h) for h in (1,2,3)]
    print('plane orbits for h=1,2,3',ws)
    choices=[]
    witnesses=[]
    for idx,starter in enumerate(starters):
        ff=factor_families(schedules(starter))
        both=[(d,e,mask) for d,e in combinations(range(8),2) for mask in sorted(ff[d]&ff[e])]
        assert all(sum(mask in f for f in ff)==2 for d,e,mask in both)
        choices.append(2*len(both))
        print('schedule',idx+1,'unordered pair/common factor choices',len(both))
        if idx==0:
            d,e,mask=both[0]
            witnesses=[witness(starter,[d,e],mask,h) for h in (1,2,3)]
    records={}
    for row in csv.DictReader((PREV/'placements.tsv').open(),delimiter='\t'):
        records.setdefault(int(row['class']),row)
    total=Counter()
    with (HERE/'pencil_counts.tsv').open('w') as f:
        print('class\tschedule\ttwo_graph_order\th1\th2\th3',file=f)
        for cl,row in records.items():
            j=int(row['schedule'])-1
            g=int(row['group_order'])
            counts=[]
            for h,w in enumerate(ws,1):
                n,r=divmod(choices[j]*w*294,g)
                assert not r
                total[h]+=n
                counts.append(n)
            print(cl,j+1,g,*counts,sep='\t',file=f)
    print('classes by h',dict(total),'total',sum(total.values()))
    (HERE/'pencil_examples.json').write_text(json.dumps(witnesses,indent=1)+'\n')


if __name__=='__main__':
    main()
