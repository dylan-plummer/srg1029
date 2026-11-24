"""Write one graph6 for a selected affine class, switching set or descendant."""
import argparse
from itertools import islice
from pathlib import Path

import numpy as np

from extensions import HERE, encode, read_graph6, switch


def subset(text,count,upper):
    try:
        vals=tuple(map(int,text.split(',')))
    except ValueError as exc:
        raise ValueError('supply comma-separated integers') from exc
    if len(set(vals))!=count or len(vals)!=count or min(vals)<0 or max(vals)>=upper:
        raise ValueError(f'expected {count} distinct integers in 0 through {upper-1}')
    return vals


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('class_id',type=int,choices=range(1,81),metavar='CLASS')
    p.add_argument('output',type=Path)
    choice=p.add_mutually_exclusive_group(required=True)
    choice.add_argument('--pivot',type=int,metavar='0..1029',
                        help='delete a pivot, using 1029 for the original affine graph')
    choice.add_argument('--fibres',metavar='LIST',help='10 negative edge fibres for degree 490')
    choice.add_argument('--positions',metavar='LIST',help='25 negative plane positions for degree 525')
    p.add_argument('--complement',action='store_true')
    args=p.parse_args()
    with (HERE/'srg1029_affine_80.g6').open('rb') as f:
        data=next(islice(f,args.class_id-1,None))
    rows=read_graph6(data)
    A=np.zeros((1030,1030),dtype=np.uint8)
    for i,row in enumerate(rows):
        A[i,:1029]=np.unpackbits(np.frombuffer(row.to_bytes(129,'little'),dtype=np.uint8),bitorder='little')[:1029]
    if args.pivot is not None:
        if not 0<=args.pivot<=1029:p.error('pivot must be in 0 through 1029')
        A=switch(A,A[args.pivot].copy())
        A=np.delete(np.delete(A,args.pivot,axis=0),args.pivot,axis=1)
        k=500
    else:
        try:
            if args.fibres is not None:
                negative=np.isin(np.arange(1029)//49,subset(args.fibres,10,21));k=490
            else:
                negative=np.isin(np.arange(1029)%49,subset(args.positions,25,49));k=525
        except ValueError as exc:
            p.error(str(exc))
        A=switch(A,np.r_[negative,False].astype(np.uint8))
    if args.complement:
        A=1-A-np.eye(len(A),dtype=np.uint8);k=len(A)-1-k
    assert not A.diagonal().any() and np.array_equal(A.T,A) and np.all(A.sum(1)==k)
    args.output.write_bytes(encode(A))


if __name__=='__main__':
    main()
