"""Test the necessary 5-regular links from one nine-point label fibre."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE.parents[1]
sys.path.insert(0,str(WORK/'srg1029_geometry_20261124'))
from classify_schedules import pgl, placements, schedules


def feasible_sets(domains, masks):
    actions=np.array([[masks.index(tuple(sorted(g[i] for i in row))) for row in masks]
                      for g in pgl()],np.uint8)
    packed=set()
    for line in domains.splitlines():
        _, size, *good=map(int,line.split())
        assert len(set(good))==size
        row=np.zeros(70,np.uint8)
        row[good]=1
        packed.update(map(bytes,np.packbits(row[actions],axis=1)))
    mat=np.frombuffer(b''.join(packed),np.uint8).reshape(-1,9)
    matrix=np.unpackbits(mat,axis=1)[:,:70]
    flags=[int.from_bytes(np.packbits(col,bitorder='little').tobytes(),'little') for col in matrix.T]
    return (1<<len(matrix))-1, flags, len(matrix)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        binary=Path(tmp)/'nine_sets'
        subprocess.run(['g++','-O3','-std=c++20',str(HERE/'nine_sets.cpp'),'-o',str(binary)],check=True)
        data=subprocess.check_output([binary],text=True)
    masks=list(combinations(range(8),4))
    full,flags,count=feasible_sets(data,masks)
    print('Local direction domains after projective changes of coordinates',count)
    old=WORK/'srg1029_geometry_20261124/starters.txt'
    seeds=[list(map(int,row.split()[1:])) for row in old.read_text().splitlines() if row.startswith('HIT')]
    seeds+=json.loads((WORK/'schedule_trades_20261125/new_starters.json').read_text())
    placements_to_test=placements()
    hist=Counter()
    for seed in seeds:
        raw=schedules(seed)
        disjoint=np.array([[[not any(i in star and j in star for star in stars)
                             for j in range(21)] for i in range(21)] for stars in raw])
        for placement in placements_to_test:
            links=disjoint[list(placement)]
            failures=0
            for e in range(21):
                need={masks.index(tuple(np.flatnonzero(links[:,e,f]))) for f in range(21) if e!=f}
                assert len(need)>=17
                survivors=full
                for m in need:
                    survivors &= flags[m]
                failures+=not survivors
            hist[failures]+=1
    assert hist=={21:2280}
    print('Presentations with each of their 21 label fibres ruled out',hist[21])


if __name__=='__main__':
    main()
