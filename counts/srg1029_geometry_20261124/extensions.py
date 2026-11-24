"""Two regular switchings and a second descendant of the bordered 1029 graph."""
import hashlib
import sys
from collections import Counter
from math import comb
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/'srg1029_construction_20261124'
sys.path.insert(0,str(SOURCE))
from audit_1029 import G6, decode


def encode(matrix):
    n=len(matrix)
    j,i=np.tril_indices(n,-1)
    bits=matrix[j,i]
    bits=np.pad(bits,(0,(-len(bits))%6)).reshape((-1,6))
    payload=bits@np.array([32,16,8,4,2,1],dtype=np.uint8)
    return bytes([126,63+(n>>12),63+((n>>6)&63),63+(n&63)])+(payload+63).tobytes()+b'\n'


def read_graph6(blob):
    data=blob.strip()
    n=((data[1]-63)<<12)+((data[2]-63)<<6)+data[3]-63
    rows=[0]*n
    bit=0
    for j in range(n):
        for i in range(j):
            if (data[4+bit//6]-63) & (32>>(bit%6)):
                rows[i]|=1<<j
                rows[j]|=1<<i
            bit+=1
    return rows


def build():
    rows=decode(G6.read_bytes())
    n=len(rows)
    matrix=np.zeros((n+1,n+1),dtype=np.uint8)
    for i,row in enumerate(rows):
        matrix[i,:n]=[(row>>j)&1 for j in range(n)]
    return matrix


def verify(matrix,k,lam,mu,filename):
    assert np.array_equal(matrix,matrix.T) and not matrix.diagonal().any()
    blob=encode(matrix)
    (HERE/filename).write_bytes(blob)
    rows=read_graph6((HERE/filename).read_bytes())
    assert all(r.bit_count()==k for r in rows)
    hist=Counter(((rows[j]>>i)&1,(rows[i]&rows[j]).bit_count()) for j in range(len(rows)) for i in range(j))
    assert hist=={(1,lam):len(rows)*k//2,(0,mu):comb(len(rows),2)-len(rows)*k//2}
    print(filename,dict(hist),hashlib.sha256(blob).hexdigest(),flush=True)


def switch(matrix,inside):
    return matrix ^ inside[:,None] ^ inside[None,:]


def main():
    matrix=build()
    vertices=np.arange(1029)
    for cut,k,lam,mu in [(vertices//49<10,490,225,240),(vertices%49<25,525,260,275)]:
        switched=switch(matrix,np.r_[cut,False].astype(np.uint8))
        verify(switched,k,lam,mu,f'srg1030_{k}_{lam}_{mu}.g6')
        if k==525:
            comp=1-switched-np.eye(1030,dtype=np.uint8)
            verify(comp,504,253,240,'srg1030_504_253_240.g6')
    desc=switch(matrix,matrix[0].copy())
    assert not desc[0].any()
    verify(desc[1:,1:],500,235,250,'srg1029_second_descendant.g6')


if __name__=='__main__':
    main()
