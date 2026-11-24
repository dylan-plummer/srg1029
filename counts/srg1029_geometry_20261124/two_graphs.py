"""Pin the affine descendant intrinsically, and count switchings in each two-graph."""
import csv
from collections import Counter

import pynauty

from classify_schedules import HERE, representation, schedules
from extensions import read_graph6
from switch_classes import cycles, fixed_subsets, triangles_through_neighbourhood


def actions(generators, domain):
    start=domain.start; n=len(domain)
    perms=[tuple(g[i]-start for i in domain) for g in generators]
    assert all(sorted(p)==list(range(n)) for p in perms)
    identity=tuple(range(n));seen={identity};todo=[identity]
    while todo:
        cur=todo.pop()
        for g in perms:
            other=tuple(g[i] for i in cur)
            if other not in seen:
                seen.add(other);todo.append(other)
    return seen


def subset_orbits(group, k):
    dist=Counter(cycles(g) for g in group)
    numerator=sum(ct*fixed_subsets(key,k) for key,ct in dist.items())
    assert numerator%len(group)==0
    return numerator//len(group)


def point_reps(group):
    left=set(range(len(next(iter(group)))));reps=[]
    while left:
        j=min(left);reps.append(j)
        left.difference_update(g[j] for g in group)
    return reps


def main():
    starters=[tuple(map(int,line.split()[1:])) for line in (HERE/'starters.txt').read_text().splitlines() if line.startswith('HIT ')]
    with (HERE/'schedules.tsv').open() as f:
        reps={}
        for row in csv.DictReader(f,delimiter='\t'):
            reps.setdefault(int(row['isomorphism_class']),row)
    with (HERE/'affine_audit.tsv').open() as f:
        native={int(x) for r in csv.DictReader(f,delimiter='\t') for x in r['sorted_4_clique_counts_through_one_vertex_per_fibre'].split(',')}
    total=Counter()
    with (HERE/'srg1029_affine_80.g6').open('rb') as source,(HERE/'two_graph_counts.tsv').open('w') as counts,(HERE/'pivot_certificates.tsv').open('w') as pivots:
        wr=csv.writer(counts,delimiter='\t',lineterminator='\n')
        pc=csv.writer(pivots,delimiter='\t',lineterminator='\n')
        wr.writerow(['class','group_order','old_vertex_orbits','descendants_1029','cuts_490','cuts_525'])
        pc.writerow(['class','old_vertex','witness_vertex','odd_5_sets_through_pair'])
        for idx,info in sorted(reps.items()):
            rows=read_graph6(next(source));rows.append(0)
            graph=representation(schedules(starters[int(info['starter_ordinal'])-1]))(list(map(int,info['schedules_at_slopes_0_to_7'])))
            gens,size,exp,_,_=pynauty.autgrp(graph)
            layer_group=actions(gens,range(21))
            plane_group=actions(gens,range(85,134))
            labels=point_reps(layer_group)
            order=round(size*10**exp)
            assert order==int(info['automorphism_order'])
            for e in labels:
                q=49*e
                cut=rows[q]
                other=cut^((1<<1030)-1)
                switched=[r^(other if cut>>j&1 else cut) for j,r in enumerate(rows)]
                assert switched[q]==0 and all(r.bit_count()==500 for j,r in enumerate(switched) if j!=q)
                opts=[i*49 for i in range(21) if i!=e]+[i for i in range(1029) if i%49]
                for p in opts:
                    h=triangles_through_neighbourhood(switched,p)
                    if h not in native:
                        pc.writerow([idx,q,p,h])
                        break
                else: raise ValueError(('unable to distinguish',idx,q))
            c1=subset_orbits(layer_group,10);c2=subset_orbits(plane_group,24)
            wr.writerow([idx,order,len(labels),1+len(labels),c1,c2])
            for key,val in zip(('descendants','490','525'),(1+len(labels),c1,c2)):total[key]+=val
            counts.flush();pivots.flush()
    print('native four-clique values',len(native),'two-graphs',len(reps),'counts',dict(total))


if __name__=='__main__':
    main()
