"""Burnside counts of two-pencil and triangle cuts on all 134 archived affine seeds."""
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import comb

import pynauty
from pencils import *
from audit_triangles import all_cycles
from classify_schedules import representation
from decompose import source as OLD
sys.path.insert(0,str(HERE.parent/'srg1029_transfers_20261124'))
from mixed_orbits import joint_action, map_mask


@cache
def flags(starter):
    edges,cycles=all_cycles()
    ff=[]
    for d in range(8):
        pi=(list(range(21)) if d==7 else
            [starter[edges.index(tuple(sorted(((a-d)%7,(b-d)%7))))] for a,b in edges])
        ff.append({sum(1<<i for i,j in enumerate(pi) if c>>j&1) for c in cycles})
    both=[(d,e,m) for d,e in combinations(range(8),2) for m in ff[d]&ff[e]]
    triples=[]
    for d,e,f in combinations(range(8),3):
        for a in ff[d]:
            for b in ff[e]:
                if a&b:
                    continue
                c=((1<<21)-1)^a^b
                if c in ff[f]:
                    triples.append(((d,a),(e,b),(f,c)))
    return both,triples


def coordinate_matrices():
    matrices={}
    for a,b,c,d in product(range(7),repeat=4):
        if (a*d-b*c)%7==0:
            continue
        def slope(x,y):
            return y*pow(x%7,-1,7)%7 if x%7 else 7
        action=tuple(slope(a+b*t,c+d*t) for t in range(7))+(slope(b,d),)
        matrices[action]=(a,b,c,d)
    assert len(matrices)==336
    return matrices


@cache
def pencil_fixed(h,ratio):
    """Sum fixed labelled plane choices over a coset of the scalar-affine group."""
    sub=[sum(1<<i for i in c) for c in combinations(range(7),h)]
    def send(mask,l,a):
        return sum(1<<((l*i+a)%7) for i in range(7) if mask>>i&1)
    good={(l,a):[x for x in sub if send(x,l,a)==x] for l in range(1,7) for a in range(7)}
    fixed=0
    for l,a,b in AFFINE:
        k=ratio*l%7
        u=[(l*x+a)%7 for x in range(7)]
        v=[(k*y+b)%7 for y in range(7)]
        for s,t in product(good[l,a],good[k,b]):
            free={7*x+y for x,y in product(range(7),repeat=2) if (s>>x&1)==(t>>y&1)}
            w=1
            while free:
                p=next(iter(free))
                size=0
                while p in free:
                    free.remove(p)
                    p=7*u[p//7]+v[p%7]
                    size+=1
                w*=1+(1<<(60*size))
            fixed+=(w >> (60*(25-h*(7-h))))%2**60
    # The trace induced on orbits of translations and scalar dilations
    # equals the above coset average.
    n,r=divmod(fixed,294)
    assert not r
    return n


def run(phase, reps):
    matrices=coordinate_matrices()
    total=Counter()
    with (HERE/f'{phase}_combined.tsv').open('w') as out:
        print('class\tgroup\th1\th2\th3\ttriangles',file=out)
        for cls,starter,assignment,order in reps:
            both,tri=flags(tuple(starter))
            graph=representation(schedules(starter))(assignment)
            generators,sz,pow10,*_=pynauty.autgrp(graph)
            quotient=joint_action(generators,list(range(29)))
            assert len(quotient)*294==round(sz*10**pow10)==order
            active=sum(([(assignment.index(d),assignment.index(e),m),(assignment.index(e),assignment.index(d),m)]
                        for d,e,m in both),[])
            positions=[tuple((assignment.index(d),v) for d,v in triad) for triad in tri]
            allmasks={m for triad in positions for d,m in triad}|{m for d,e,m in active}
            res=[0]*4
            for g in quotient:
                ds=tuple(x-21 for x in g[21:29])
                a,b,c,d=matrices[ds]
                maps={m:map_mask(m,g[:21]) for m in allmasks}
                def scale(direction):
                    for z in range(49):
                        if line(direction,z)==1:
                            x,y=divmod(z,7)
                            return line(direction,7*((a*x+b*y)%7)+(c*x+d*y)%7)
                ratios=Counter(scale(j)*pow(scale(i),-1,7)%7 for i,j,m in active
                               if ds[i]==i and ds[j]==j and maps[m]==m)
                for h in (1,2,3):
                    res[h-1]+=sum(n*pencil_fixed(h,q) for q,n in ratios.items())
                for t in positions:
                    tset=set(t)
                    if any((ds[i],maps[m]) not in tset for i,m in t):
                        continue
                    fixed=sum(ds[i]==i for i,m in t)
                    if fixed==3:
                        f=comb(31,18)
                    elif fixed==1:
                        f=sum(comb(5,k)*comb(13,(18-k)//2) for k in (0,2,4))
                    else:
                        assert fixed==0
                        f=comb(10,6)
                    res[3]+=f
            assert all(n%len(quotient)==0 for n in res)
            classes=[n//len(quotient) for n in res]
            total.update(dict(enumerate(classes)))
            print(cls,order,*classes,sep='\t',file=out,flush=True)
    return [total[i] for i in range(4)]


def reps(old):
    if old:
        starters=[list(map(int,l.split()[1:])) for l in (OLD/'starters.txt').read_text().splitlines() if l.startswith('HIT ')]
        path=OLD/'schedules.tsv'
        keys=('isomorphism_class','starter_ordinal','schedules_at_slopes_0_to_7','automorphism_order')
    else:
        starters=json.loads((PREV/'new_starters.json').read_text())
        path=PREV/'placements.tsv'
        keys=('class','schedule','assignment','group_order')
    seen=set()
    for row in csv.DictReader(path.open(),delimiter='\t'):
        cl,st,assign,order=(row[k] for k in keys)
        if cl in seen:
            continue
        seen.add(cl)
        yield int(cl),starters[int(st)-1],list(map(int,assign)),int(order)


if __name__=='__main__':
    last=run('new',reps(False))
    print('54 recent seeds',last,flush=True)
    assert last==[9896702148480,390913447680,72809170560,10419905349000]
    first=run('old',reps(True))
    print('80 earlier seeds',first,flush=True)
    print('two-pencil new classes across 134',sum(first[:3])+sum(last[:3]))
    print('triangle new classes on older 80',first[3])
    delta=sum(first)+sum(last[:3])
    print('increment over srg1029/README table',delta,'new total degree 504',265553727072224+delta)
