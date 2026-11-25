"""Check the two-pencil census via stabilizers, and replay ordinary graph6 witnesses."""
import csv
import json
import sys
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

HERE=Path(__file__).resolve().parent
PREV=HERE.parent/'schedule_trades_20261125'
sys.path.insert(0,str(PREV))
from audit import decode, native
from audit_triangles import all_cycles


def plane_count(h):
    subsets=[sum(1<<i for i in c) for c in combinations(range(7),h)]
    unseen=set(product(subsets,repeat=2))
    def move(mask,m,k):
        return sum(1<<((m*i+k)%7) for i in range(7) if mask>>i&1)
    perms=[(m,a,b) for m in range(1,7) for a,b in product(range(7),repeat=2)]
    answer=0
    while unseen:
        s,t=min(unseen)
        orbit=set()
        fixed=[]
        for m,a,b in perms:
            pair=(move(s,m,a),move(t,m,b))
            orbit.add(pair)
            if pair==(s,t):
                fixed.append((m,a,b))
        assert len(orbit)*len(fixed)==294 and orbit<=unseen
        unseen-=orbit
        avail={p for p in range(49) if ((s>>(p//7))^(t>>(p%7)))&1==0}
        k=25-h*(7-h)
        numerator=0
        for m,a,b in fixed:
            todo=set(avail)
            lengths=[]
            while todo:
                u=min(todo)
                length=0
                while u in todo:
                    todo.remove(u)
                    x,y=divmod(u,7)
                    u=7*((m*x+a)%7)+(m*y+b)%7
                    length+=1
                lengths.append(length)
            # Pack coefficients into digits large enough to prevent carries.
            generating_integer=1
            for length in lengths:
                generating_integer*=1+(1<<(60*length))
            numerator+=(generating_integer>>(60*k))%2**60
        assert numerator%len(fixed)==0
        answer+=numerator//len(fixed)
    return answer


def intersections(starter):
    edges,cycles=all_cycles()
    by_label={}
    for d in range(8):
        local=(list(range(21)) if d==7 else
               [starter[edges.index(tuple(sorted(((a-d)%7,(b-d)%7))))] for a,b in edges])
        for c in cycles:
            working=sum(1<<i for i,j in enumerate(local) if c>>j&1)
            by_label.setdefault(working,[]).append(d)
    return {m:ds for m,ds in by_label.items() if len(ds)>=2}


def main():
    schedules=json.loads((PREV/'new_starters.json').read_text())
    witnesses=json.loads((HERE/'pencil_examples.json').read_text())
    shapes=[plane_count(h) for h in (1,2,3)]
    possible=[intersections(s) for s in schedules]
    assert all(len(ds)==2 for sets in possible for ds in sets.values())
    counted=Counter()
    for row in csv.DictReader((HERE/'pencil_counts.tsv').open(),delimiter='\t'):
        s=int(row['schedule'])-1
        order=int(row['two_graph_order'])
        for h,w in enumerate(shapes,1):
            integral,remainder=divmod(294*len(possible[s])*2*w,order)
            assert remainder==0 and integral==int(row[f'h{h}'])
            counted[h]+=integral
    print('independent plane orbit counts',shapes,'independent common-factor counts',list(map(len,possible)))
    print('independent class totals',dict(counted),sum(counted.values()))
    base=native(schedules[0])+[0]
    for w in witnesses:
        h=w['h']
        ds=w['directions']
        assert ds==possible[0][sum(1<<e for e in w['factor'])]
        file=HERE/f'pencils_h{h}_1030_504.g6'
        comp=decode(file.read_bytes())
        # Recover the cut directly from adjacency to infinity in the complemented graph.
        cut={i for i in range(1029) if not (comp[-1]>>i & 1)}
        assert len(cut)==525
        counts=Counter()
        for p in range(49):
            x,y=divmod(p,7)
            marks=[v for v in range(21) if 49*v+p in cut]
            t=[(x if d==7 else (y-d*x)%7) in r for d,r in zip(ds,w['intercepts'])]
            target=(set(w['factor']) if t==[True,False] else
                    set(range(21))-set(w['factor']) if t==[False,True] else
                    set(range(21)) if p in w['full_positions'] else set())
            assert marks==sorted(target)
            counts[len(marks)]+=1
        assert counts[7]==counts[14]==h*(7-h)
        assert all(r.bit_count()==504 for r in comp)
        for i,j in combinations(range(1030),2):
            edge=(comp[i]>>j)&1
            assert edge==(1^(base[i]>>j&1)^(i in cut)^(j in cut))
            assert (comp[i]&comp[j]).bit_count()==(253 if edge else 240)
        print('verified',file.name,dict(sorted(counts.items())),sha256(file.read_bytes()).hexdigest())


if __name__=='__main__':
    main()
