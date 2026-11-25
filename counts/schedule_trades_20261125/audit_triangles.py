"""Replay triangle counts from cycle decompositions and verify the exported graph edge by edge."""
import csv,json
from collections import Counter
from hashlib import sha256
from itertools import combinations,permutations
from math import comb
from audit import decode,here,native


def all_cycles():
    E=list(combinations(range(7),2))
    def cycle(v):
        return sum(1<<E.index(tuple(sorted((v[i-1],v[i])))) for i in range(len(v)))
    large={cycle(v) for v in permutations(range(7))}
    small={cycle(v[:3])|cycle(v[3:]) for v in permutations(range(7))}
    assert len(large)==360 and len(small)==105 and large.isdisjoint(small)
    return E,large|small


def graph_census(starter):
    E,cycles=all_cycles()
    full=(1<<21)-1; masks={}
    for d in range(8):
        perm=(list(range(21)) if d==7 else [starter[E.index(tuple(sorted(((a-d)%7,(b-d)%7))))] for a,b in E])
        for cycle in cycles:
            mask=sum(1<<i for i,j in enumerate(perm) if cycle>>j&1)
            masks[mask]=masks.get(mask,0)|(1<<d)
    # Enumerate unlabelled partitions into three masks before assigning distinct slopes.
    result=0
    for a,abits in masks.items():
        for b,bbits in masks.items():
            if a>=b or a&b:continue
            c=full^a^b
            if c<=b or c not in masks:continue
            cbits=masks[c]
            for i in range(8):
                if not abits>>i&1:continue
                for j in range(8):
                    if i!=j and bbits>>j&1:result+=(cbits&~((1<<i)|(1<<j))).bit_count()
    return result


def main():
    starters=json.loads((here/'new_starters.json').read_text())
    counts=[graph_census(s) for s in starters]
    assert counts==[966,980,1001]
    reps={}
    for r in csv.DictReader((here/'placements.tsv').open(),delimiter='\t'):
        reps.setdefault(int(r['class']),(int(r['schedule'])-1,int(r['group_order'])))
    total=sum(7*7*6*comb(31,18)*counts[i]//order for i,order in reps.values())
    assert total==10419905349000
    witness=json.loads((here/'triangle_example.json').read_text())
    cut=set()
    for i in range(1029):
        e,point=divmod(i,49);x,y=divmod(point,7)
        if point in witness['full_plane_positions'] or any(e in side['edges'] and
           (x if side['direction']==7 else (y-side['direction']*x)%7)==side['intercept']
           for side in witness['lines']):cut.add(i)
    E,_=all_cycles()
    for side in witness['lines']:
        d=side['direction']
        ends=Counter()
        for e in side['edges']:
            a,b=E[e]
            label=e if d==7 else starters[0][E.index(tuple(sorted(((a-d)%7,(b-d)%7))))]
            ends.update(E[label])
        assert ends==dict.fromkeys(range(7),2)
    assert len(cut)==525
    assert Counter(sum(49*e+z in cut for e in range(21)) for z in range(49))=={0:13,7:15,14:3,21:18}
    base=native(starters[0])+[0]
    blob=(here/'graphs'/'S1_triangle_1030_504.g6').read_bytes()
    rows=decode(blob)
    assert len(rows)==1030 and all(r.bit_count()==504 for r in rows)
    for j in range(1030):
        for i in range(j):
            a=((rows[j]>>i)&1)
            assert a==(1^((base[j]>>i)&1)^(int(j in cut)!=int(i in cut)))
            assert (rows[i]&rows[j]).bit_count()==(253 if a else 240)
    print('partitions',*counts,'classes',total)
    print('all 1030 degrees and 529935 pairs verified',sha256(blob).hexdigest())

if __name__=='__main__':main()
