"""Classify direction assignments and export one graph per new unordered schedule."""
import csv,json
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from decompose import here,source,schedules
import numpy as np
import pynauty
from classify_schedules import placements,representation
from extensions import encode,switch

def adjacency(starter,assignment):
    labels=schedules(starter)
    blocks=[]
    for d in assignment:
        incidence=np.array([[e in star for star in labels[d]] for e in range(21)],dtype=np.int16)
        blocks.append(incidence@incidence.T==0)
    blocks.append(~np.eye(21,dtype=bool))
    points=np.array(list(product(range(7),repeat=2)))
    diff=(points[:,None,:]-points[None,:,:])%7;x,y=diff.transpose(2,0,1)
    inv=np.array([0,1,4,5,2,3,6])
    slope=np.where(x==0,7,inv[x]*y%7);np.fill_diagonal(slope,8)
    return np.stack(blocks)[slope].transpose(2,0,3,1).reshape(1029,1029).astype(np.uint8)

def main():
    starters=json.loads((here/'new_starters.json').read_text())
    reps=[];known={};places=placements()
    with (here/'placements.tsv').open('w') as w:
        table=csv.writer(w,delimiter='\t',lineterminator='\n');table.writerow(('schedule','assignment','class','group_order'))
        for i,st in enumerate(starters,1):
            template=representation(schedules(st))
            for seq in places:
                g=template(seq);sig=pynauty.certificate(g)
                if sig not in known:
                    _,sz,ex,*_=pynauty.autgrp(g)
                    known[sig]=(len(known)+1,round(sz*10**ex))
                    reps.append((i,seq,*known[sig]))
                table.writerow((i,''.join(map(str,seq)),*known[sig]))
    print('classes',len(reps),'group orders',Counter(r[3] for r in reps),flush=True)
    output=here/'graphs';output.mkdir(exist_ok=True)
    for i,st in enumerate(starters,1):
        A=adjacency(st,range(8));B=np.zeros((1030,1030),dtype=np.uint8);B[:1029,:1029]=A
        a=np.arange(1029)
        X=switch(B,np.r_[a//49<10,False].astype(np.uint8))
        Y=switch(B,np.r_[a%49<25,False].astype(np.uint8))
        comp=1-Y-np.eye(1030,dtype=np.uint8)
        for key,mat in [('1029_500',A),('1030_490',X),('1030_504',comp)]:
            blob=encode(mat);(output/f'S{i}_{key}.g6').write_bytes(blob)
            print(i,key,sha256(blob).hexdigest())
if __name__=='__main__':main()
