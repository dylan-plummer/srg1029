"""Search for small changes in a balanced collection of triangular graphs."""
import sys,json
from itertools import combinations
from pathlib import Path
import pynauty as pn
import numpy as np
here=Path(__file__).resolve().parent
source=here.parent/'srg1029_geometry_20261124'
sys.path.insert(0,str(source))
from classify_schedules import schedules

def canonical(ss):
    adj={i:set() for i in range(85)}
    for d,stars in enumerate(ss):
        for i,star in enumerate(stars):
            j=29+7*d+i
            adj[j]=set(star)|{21+d}
            for k in adj[j]:adj[k].add(j)
    g=pn.Graph(85,adjacency_dict=adj,vertex_coloring=[set(range(21)),set(range(21,29)),set(range(29,85))])
    return pn.certificate(g)

def color_group(matrix):
    adj={i:set() for i in range(21)};colors=[set(range(21))];idx=21
    for z in range(1,int(matrix.max())+1):
        color=set()
        for a,b in combinations(range(21),2):
            if matrix[a,b]!=z:continue
            adj[idx]={a,b};adj[a].add(idx);adj[b].add(idx);color.add(idx);idx+=1
        if color:colors.append(color)
    g=pn.Graph(idx,adjacency_dict=adj,vertex_coloring=colors)
    return [p[:21] for p in pn.autgrp(g)[0]]
def tiles(ss):
    mat=[]
    for stars in ss:
        n=np.zeros((21,21),dtype=int)
        for st in stars:
            for a,b in combinations(st,2):n[a,b]=n[b,a]=1
        mat.append(n)
    return np.array(mat)
def main():
    seeds=[schedules(list(map(int,l.split()[1:]))) for l in (source/'starters.txt').read_text().splitlines() if l.startswith('HIT')]
    seen={canonical(ss) for ss in seeds};print('distinct initial families',len(seen),flush=True)
    for ix,ss in enumerate(seeds):
        t=tiles(ss)
        for k in range(2,5):
            for group in combinations(range(8),k):
                for perm in color_group(t[list(group)].sum(axis=0)):
                    changed=[[[perm[e] for e in star] for star in row] if d in group else row for d,row in enumerate(ss)]
                    sig=canonical(changed)
                    if sig not in seen:
                        print('FOUND',ix,group,perm,flush=True)
                        assert np.array_equal(tiles(changed).sum(axis=0),4*(np.ones((21,21))-np.eye(21)))
                        (here/'new_schedule.json').write_text(json.dumps(changed)+'\n')
                        return
    print('no isomorphism class outside catalogue')
if __name__=='__main__':main()
