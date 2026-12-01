"""Count and construct radial sign switchings of the 1030-point affine two-graphs."""
import argparse
from itertools import combinations, product
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parent
EDGES = list(combinations(range(7), 2))
POINTS = list(product(range(7), repeat=2))
PLACEMENT = (0, 1, 2, 3, 4, 5, 7, 6)


def two_factors():
    """All 105 choices of a triangle and an undirected four-cycle on its complement."""
    outputs = []
    for triangle in combinations(range(7), 3):
        a, b, c, d = sorted(set(range(7))-set(triangle))
        for x, y, z in [(b,c,d), (b,d,c), (c,b,d)]:
            cycle = [(a,x),(x,y),(y,z),(z,a)]
            selected = set(combinations(triangle,2)) | {tuple(sorted(e)) for e in cycle}
            outputs.append(sum(1<<EDGES.index(e) for e in selected))
    assert len(set(outputs)) == 105
    return outputs


def charts(starter):
    labels = []
    for t in range(7):
        def shift(edge):
            return tuple(sorted((v-t)%7 for v in edge))
        labels.append([starter[EDGES.index(shift(e))] for e in EDGES])
    return labels + [list(range(21))]


def banks(labels):
    return [sorted(sum(((f>>p)&1)<<i for i,p in enumerate(chart)) for f in two_factors())
            for chart in labels]


def code(mask):
    return sum(((mask>>i)&1)<<(3*i) for i in range(21))


def recover(half, target):
    left = {code(a)+code(b): (a,b) for a,b in product(*half[:2])}
    for c,d in product(*half[2:]):
        key = target-code(c)-code(d)
        if key in left:
            return [*left[key],c,d]
    raise ValueError("join witness was absent")


def slope(x,y):
    return y*pow(x,-1,7)%7 if x else 7


def graph(labels, masks, placement):
    """Give the graph in point-major order; infinity is last."""
    ordered = [labels[i] for i in placement]
    edges = np.array([sum(1<<v for v in e) for e in EDGES])
    disjoint = np.array([(edges[c][:,None]&edges[c])==0 for c in ordered])
    A = np.zeros((1030,1030),dtype=np.bool_)
    word = np.zeros(1030,dtype=np.bool_)
    selected = [m if i<4 else (1<<21)-1-m for i,m in enumerate(masks)]
    for i,(x,y) in enumerate(POINTS):
        cells = slice(21*i,21*i+21)
        mask = (1<<21)-1 if (x,y)==(0,0) else selected[placement[slope(x,y)]]
        word[cells] = [(mask>>j)&1 for j in range(21)]
        for h,(u,v) in enumerate(POINTS):
            A[cells,21*h:21*h+21] = (~np.eye(21,dtype=bool) if i==h else
                                      disjoint[slope((u-x)%7,(v-y)%7)])
    return A ^ word[:,None] ^ word


def encode(graph):
    n=len(graph)
    bits=graph[np.tril_indices(n,-1)]
    bits=np.pad(bits,(0,-len(bits)%6)).reshape(-1,6)
    return bytes([126,63+(n>>12),63+((n>>6)&63),63+(n&63)]) + bytes(
        np.asarray(63+bits@np.array([32,16,8,4,2,1]),dtype=np.uint8)) + b'\n'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--count',action='store_true',help='recompute the exact three join counts and witness')
    args=parser.parse_args()
    starters=json.loads((CAMPAIGN/'schedule_trades_20261125/new_starters.json').read_text())
    if args.count:
        counts=[]
        with tempfile.TemporaryDirectory() as temp:
            binary=Path(temp)/'count'
            subprocess.run(['g++','-O3','-std=c++17',str(HERE/'count.cpp'),'-o',str(binary)],check=True)
            for i,starter in enumerate(starters):
                tables=banks(charts(starter))
                data='\n'.join(' '.join(map(str,t)) for t in tables)
                n,match=map(int,subprocess.check_output([binary],input=data,text=True).split())
                counts.append(n)
                print('schedule',i+1,'balanced choices',n,flush=True)
                if i==0:
                    witness={'starter':starter,'placement':PLACEMENT,
                             'factor_masks':recover(tables[:4],match)+recover(tables[4:],match)}
        print('new classes on 51 minimal-group placements, both orientations',34*sum(counts))
        (HERE/'recipe.json').write_text(json.dumps(dict(witness,counts=counts),indent=2)+'\n')
    data=json.loads((HERE/'recipe.json').read_text())
    A=graph(charts(data['starter']),data['factor_masks'],data['placement'])
    (HERE/'srg1030_525.g6').write_bytes(encode(A))
    (HERE/'srg1030_504.g6').write_bytes(encode(~(A|np.eye(len(A),dtype=bool))))


if __name__=='__main__':
    main()
