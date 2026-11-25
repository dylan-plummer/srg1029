"""Distinguish all the old and new switching classes by four-cliques in pointed descendants."""
import csv,json
from collections import Counter
from pathlib import Path
from catalogue import adjacency
from decompose import here,source,schedules
from classify_schedules import representation
from extensions import encode,read_graph6
from switch_classes import triangles_through_neighbourhood as local_count
from two_graphs import actions,subset_orbits,point_reps
import numpy as np
import pynauty

def read_table(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))

def switch_at(rows,q):
    enlarged=rows+[0];cut=enlarged[q];other=cut^((1<<1030)-1)
    return [r^(other if cut>>j&1 else cut) for j,r in enumerate(enlarged)]

def witness(rows,q,native):
    switched=switch_at(rows,q)
    for v in ([i*49 for i in range(21) if i*49!=q]+[i for i in range(1029) if i%49]):
        val=local_count(switched,v)
        if val not in native:return v,val
    raise ValueError(f'Unable to distinguish descendant {q}')

def main():
    native={int(x) for r in read_table(source/'affine_audit.tsv') for x in r['sorted_4_clique_counts_through_one_vertex_per_fibre'].split(',')}
    starters=json.loads((here/'new_starters.json').read_text());reps={}
    for r in read_table(here/'placements.tsv'):reps.setdefault(int(r['class']),r)
    data=[]
    with (here/'native.tsv').open('w') as f:
        print('class\tcounts_at_one_vertex_per_label',file=f)
        for idx,r in reps.items():
            st=starters[int(r['schedule'])-1];perm=tuple(map(int,r['assignment']))
            rows=read_graph6(encode(adjacency(st,perm)))
            graph=representation(schedules(st))(perm)
            gens,*_=pynauty.autgrp(graph)
            labels=actions(gens,range(21));planes=actions(gens,range(85,134))
            signatures=[local_count(rows,49*i) for i in range(21)]
            native.update(signatures)
            print(idx,','.join(map(str,signatures)),sep='\t',file=f,flush=True)
            data.append((idx,rows,point_reps(labels),subset_orbits(labels,10),subset_orbits(planes,24)))
    total=Counter()
    with (here/'pivot_witnesses.tsv').open('w') as f,(here/'two_graph_counts.tsv').open('w') as counts:
        print('series\tclass\tpivot\twitness\tfour_cliques',file=f)
        print('class\tdescendants\tclass_cuts_490\tclass_cuts_504',file=counts)
        for idx,rows,reps,c1,c2 in data:
            for r in reps:
                q=49*r;v,k=witness(rows,q,native)
                print('new',idx,q,v,k,sep='\t',file=f)
            n=1+len(reps)
            print(idx,n,c1,c2,sep='\t',file=counts,flush=True)
            total.update({'descendants':n,'class cuts 490':c1,'class cuts 504':c2})
        oldgraphs=(source/'srg1029_affine_80.g6').read_bytes().splitlines()
        changed=0
        for r in read_table(source/'pivot_certificates.tsv'):
            idx,q,v,k=map(int,(r[x] for x in ('class','old_vertex','witness_vertex','odd_5_sets_through_pair')))
            if k in native:
                v,k=witness(read_graph6(oldgraphs[idx-1]),q,native);changed+=1
                print('old',idx,q,v,k,sep='\t',file=f)
    print('joint native values',len(native),'old witness replacements',changed,dict(total))
if __name__=='__main__':main()
