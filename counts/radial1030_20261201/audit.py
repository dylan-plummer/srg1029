"""Check the exported graphs, their automorphisms, the cut and the count independently."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np

HERE = Path(__file__).resolve().parent
PAIRS = list(combinations(range(7), 2))


def verify_file(path, k, lam, mu):
    graph=nx.read_graph6(path)
    assert len(graph)==1030 and all(val==k for _,val in graph.degree())
    neighbors=[sum(1<<j for j in graph[i]) for i in range(len(graph))]
    adj=ig.Graph(len(graph), graph.edges())
    auto=adj.count_automorphisms()
    assert auto==6
    for i,row in enumerate(neighbors):
        for j in range(i):
            assert (row&neighbors[j]).bit_count()==(lam if (row>>j)&1 else mu)
    print(path.name, (len(graph),k,lam,mu), 'pairs',1030*1029//2,'group order',auto,flush=True)
    return neighbors


def chart(starter, d):
    if d==7:
        return PAIRS
    def translated(pair):
        return PAIRS.index(tuple(sorted((v-d)%7 for v in pair)))
    return [PAIRS[starter[translated(e)]] for e in PAIRS]


def verify_geometry(recipe, neighbors):
    labels=[chart(recipe['starter'],d) for d in recipe['placement']]
    negative=[{j for j in range(21) if neighbors[-1]>>(21*i+j)&1} for i in range(49)]
    assert negative[0]==set(range(21))
    counts=Counter(map(len,negative))
    assert counts=={21:1,7:24,14:24}
    assert all(sum(i in s for s in negative)==25 for i in range(21))
    for mask,d in zip(recipe['factor_masks'],range(8)):
        G=nx.Graph()
        G.add_edges_from(e for i,e in enumerate(chart(recipe['starter'],d)) if mask>>i&1)
        assert sorted(map(len,nx.connected_components(G)))==[3,4] and set(dict(G.degree()).values())=={2}
    for d,edges in enumerate(labels):
        for h in range(7):
            points=[7*i+j for i in range(7) for j in range(7) if (i if d==7 else (j-d*i)%7)==h]
            incidence=Counter(v for p in points for e in negative[p] for v in edges[e])
            assert len(incidence)==7 and len(set(incidence.values()))==1
    for c in range(1,7):
        perm=[21*(7*((c*(p//7))%7)+((c*(p%7))%7))+e for p in range(49) for e in range(21)]+[1029]
        for i in range(1030):
            assert all((neighbors[i]>>j ^ neighbors[perm[i]]>>perm[j])&1==0 for j in range(i))
    print('negative labels per plane point',dict(sorted(counts.items())),'all 56 line tests passed; six scalars verified')


def graded_factors(labels):
    # Generate from all seven-edge subsets, identifying the disconnected two-factors directly.
    bank=[]
    for ids in combinations(range(21),7):
        degree=[0]*7
        for i in ids:
            a,b=labels[i]
            degree[a]+=1; degree[b]+=1
        if degree!=[2]*7:
            continue
        edges={labels[i] for i in ids}
        if not any({(a,b),(a,c),(b,c)}<=edges for a,b,c in combinations(range(7),3)):
            continue
        # Reversing labels here gives a different partition into count buckets.
        bank.append(sum(1<<(3*(20-i)) for i in ids))
    assert len(bank)==105
    return np.array(bank,dtype=np.uint64)


def half_buckets(tables):
    partial=[]
    for x,y in [(tables[0],tables[1]),(tables[2],tables[3])]:
        a=(x[:,None]+y).ravel()
        keys = a & 63
        partial.append({int(k):a[keys==k] for k in np.unique(keys)})
    return partial


def sums_at(parts,k):
    blocks=[(u[:,None]+parts[1][k-j]).ravel() for j,u in parts[0].items() if k-j in parts[1]]
    return np.concatenate(blocks) if blocks else np.empty(0,dtype=np.uint64)


def audit_count(starter):
    banks=[graded_factors(chart(starter,d)) for d in range(8)]
    left,right=half_buckets(banks[:4]), half_buckets(banks[4:])
    total=0
    for i in range(5):
        for j in range(5):
            key=8*i+j
            x,counts=np.unique(sums_at(left,key),return_counts=True)
            y,mult=np.unique(sums_at(right,key),return_counts=True)
            _,u,v=np.intersect1d(x,y,assume_unique=True,return_indices=True)
            total+=int(counts[u]@mult[v])
    return total


def main():
    args=argparse.ArgumentParser(description=__doc__)
    args.add_argument('--count',action='store_true')
    opts=args.parse_args()
    recipe=json.loads((HERE/'recipe.json').read_text())
    a=verify_file(HERE/'srg1030_525.g6',525,260,275)
    b=verify_file(HERE/'srg1030_504.g6',504,253,240)
    assert all((x^y)==(1<<1030)-1-(1<<i) for i,(x,y) in enumerate(zip(a,b)))
    verify_geometry(recipe,a)
    if opts.count:
        import csv
        prior=HERE.parent/'schedule_trades_20261125'
        with (prior/'placements.tsv').open() as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        classes={int(r['class']) for r in rows if int(r['group_order'])==294}
        assert len(classes)==51
        for j,starter in enumerate(json.loads((prior/'new_starters.json').read_text())):
            small={int(r['class']) for r in rows if int(r['group_order'])==294 and int(r['schedule'])==j+1}
            assert len(small)==17
            value=audit_count(starter)
            assert value==recipe['counts'][j]
            print('independent count, schedule',j+1,value,flush=True)


if __name__=='__main__':
    main()
