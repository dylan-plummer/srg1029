"""First cyclic sheet modulo symbol relabelling and dihedral position changes."""
from itertools import combinations,permutations
from pathlib import Path
import networkx as nx
edges=list(combinations(range(7),2))
def signature(seq):
    return tuple(sorted(sum(1<<j for j,e in enumerate(seq) if i in e) for i in range(7)))
def main():
    seen=set();types=0
    for graph in nx.graph_atlas_g():
        if len(graph)!=7 or graph.number_of_edges()!=7:continue
        if sum(x*(x-1)//2 for _,x in graph.degree())!=11:continue
        es=tuple(sorted(tuple(sorted(e)) for e in graph.edges()));types+=1
        for tail in permutations(es[1:]):
            seq=(es[0],)+tail
            if seq[1]>seq[-1]:continue
            if any(sum(bool(set(seq[j])&set(seq[(j+d)%7])) for j in range(7))!=(3 if d==1 else 4) for d in (1,2,3)):continue
            key=min(signature(s[i:]+s[:i]) for s in (seq,seq[::-1]) for i in range(7))
            if key in seen:continue
            seen.add(key)
            print('SHEET',*map(edges.index,seq))
    print('shapes',types,'first sheets',len(seen),file=__import__('sys').stderr)
if __name__=='__main__':main()
