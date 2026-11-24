"""Construct two regular switchings with cuts that mix both old partitions."""
from itertools import combinations
from math import comb
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'srg1029_geometry_20261124'))
from extensions import build, encode, read_graph6, switch


def check(matrix,k,lam,mu):
    blob=encode(matrix)
    assert np.array_equal(matrix,matrix.T) and not matrix.diagonal().any()
    rows=read_graph6(blob)
    assert all(r.bit_count()==k for r in rows)
    assert all((rows[j]&rows[i]).bit_count()==(lam if rows[j]>>i&1 else mu)
               for j in range(len(rows)) for i in range(j))
    (HERE/f'mixed_{k}_{lam}_{mu}.g6').write_bytes(blob)
    print(k,'checked',comb(len(rows),2),'vertex pairs')


def main():
    edges=list(combinations(range(7),2))
    pts=list(range(49))
    # Use the vertical slope; its labelling is the identity.
    u={e for e in edges if 0 in e and 1 not in e}
    v={e for e in edges if 1 in e and 0 not in e}
    w=set(sorted(set(edges)-u-v)[:5])
    cut=np.array([e in (u|w if p//7 in (0,1,2) else v|w) for e in edges for p in pts])
    A=build()
    check(switch(A,np.r_[cut,False].astype(np.uint8)),490,225,240)
    cycle={tuple(sorted((j,(j+1)%7))) for j in range(7)}
    cut=np.array([e in cycle if p<7 else e not in cycle if p<14 else p<32 for e in edges for p in pts])
    B=switch(A,np.r_[cut,False].astype(np.uint8))
    check(1-B-np.eye(1030,dtype=np.uint8),504,253,240)

    # One thin and one thick line. All other positions are monochromatic.
    labelled=8*7*6*(360+105)*comb(35,18)
    print('504 distinct labelled mixed cuts per seed',labelled)
    print('504 new isomorphism classes at least',sum(number*((labelled+size-1)//size) for size,number in ((294,32),(882,40),(6174,8))))


if __name__=='__main__':main()
