"""Count inherited mixed switchings using the joint action on points, labels and directions."""
from collections import Counter
from itertools import combinations
from math import comb
import json,sys,csv
from pathlib import Path
from decompose import here,source,schedules
from classify_schedules import representation,E
from switch_classes import cycles,fixed_subsets
sys.path.insert(0,str(here.parent/'srg1029_transfers_20261124'))
from mixed_orbits import joint_action,symbols,induced_edge_map,map_mask
import pynauty
def main():
    reps={}
    for row in csv.DictReader((here/'placements.tsv').open(),delimiter='\t'):reps.setdefault(int(row['class']),row)
    starters=json.loads((here/'new_starters.json').read_text())
    factors=[sum(1<<i for i in c) for c in combinations(range(21),7) if all(sum(a in E[i] for i in c)==2 for a in range(7))]
    assert len(factors)==465
    totals=Counter();U=7497*8+735*75;B=465*comb(35,18)
    with (here/'mixed.tsv').open('w') as out:
        print('class\torder\tmixed_490\tmixed_504',file=out)
        for cls,row in reps.items():
            st=schedules(starters[int(row['schedule'])-1]);assignment=list(map(int,row['assignment']))
            g=representation(st)(assignment);generators,size,e,*_=pynauty.autgrp(g)
            group=joint_action(generators,list(range(29))+list(range(85,134)));order=len(group)
            assert order==round(size*10**e) and order in (294,2058)
            unseen=set(range(8));m490=m504=0
            while unseen:
                d=min(unseen);unseen-={p[21+d]-21 for p in group}
                stabilizer=[p for p in group if p[21+d]==21+d]
                lab={p[:21] for p in stabilizer}
                assert len(lab) in (1,7) and U%len(lab)==0
                m490+=U//len(lab)
                def line(v):
                    x,y=divmod(v,7);return x if d==7 else (y-d*x)%7
                anchors=[next(v for v in range(49) if line(v)==a) for a in (0,1)]
                rest=[v for v in range(49) if line(v)>=2];ix={x:i for i,x in enumerate(rest)}
                flag=[p for p in stabilizer if all(line(p[29+v]-29)==a for a,v in enumerate(anchors))]
                assert 42*len(flag)==len(stabilizer)
                fixed=0
                for p in flag:
                    h=induced_edge_map(symbols(st[assignment[d]],p[:21]))
                    two=sum(map_mask(f,h)==f for f in factors)
                    fixed+=two*fixed_subsets(cycles([ix[p[29+v]-29] for v in rest]),18)
                assert fixed%len(flag)==0
                m504+=fixed//len(flag)
            if order==294:assert m490==8*U and m504==8*B//7
            else:assert m490==8*U//7 and m504==(8*B+30*3*210)//49
            print(cls,order,m490,m504,sep='\t',file=out)
            totals.update({490:m490,504:m504})
    print(dict(totals))
if __name__=='__main__':main()
