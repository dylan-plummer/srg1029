"""Export any member of the two counted mixed families, checking its adjacency identity."""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
OLD=HERE.parent/'srg1029_geometry_20261124'
sys.path.insert(0,str(OLD))
from classify_schedules import E,schedules
from extensions import switch,encode
sys.path.insert(0,str(HERE.parents[1]/'code'))
from verify_srg import decode_graph6,check_srg

def mask(graph):
    return sum(1<<E.index(e) for e in graph)

def local_data(seed,d):
    with (OLD/'schedules.tsv').open() as f:
        info=next(row for row in csv.DictReader(f,delimiter='\t') if int(row['isomorphism_class'])==seed)
    starters=[list(map(int,r.split()[1:])) for r in (OLD/'starters.txt').read_text().splitlines() if r.startswith('HIT')]
    stars=schedules(starters[int(info['starter_ordinal'])-1])[int(info['schedules_at_slopes_0_to_7'][d])]
    local=[E.index(tuple(s for s,star in enumerate(stars) if i in star)) for i in range(21)]
    with (OLD/'srg1029_affine_80.g6').open('rb') as f:
        for _ in range(seed):blob=next(f)
    return np.pad(decode_graph6(blob.rstrip()),((0,1),(0,1))),local

def valid_mask(m):
    if not 0<=m<1<<21:raise ValueError('A mask must use only the 21 local edges of K7.')
    return np.array([int(m>>j&1) for j in range(21)])

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('degree',type=int,choices=[490,504]);ap.add_argument('output',type=Path)
    ap.add_argument('--seed',type=int,choices=range(1,81),default=1,metavar='1..80')
    ap.add_argument('--slope',type=int,choices=range(8),default=7)
    ap.add_argument('--slices',nargs=7,type=lambda s:int(s,0),help='seven 10-edge masks for degree 490')
    ap.add_argument('--lines',nargs=2,type=int,help='thin and thick line indices for degree 504')
    ap.add_argument('--factor',type=lambda s:int(s,0),help='spanning 2-factor mask for degree 504')
    ap.add_argument('--positions',nargs=18,type=int,help='monochromatic negative points for degree 504')
    args=ap.parse_args();a,local=local_data(args.seed,args.slope)
    heights=np.array([p//7 if args.slope==7 else (p%7-args.slope*(p//7))%7 for p in range(49)])
    incidence=np.array([[i in edge for i in range(7)] for edge in E],dtype=int)
    if args.degree==490:
        if any(v is not None for v in (args.lines,args.factor,args.positions)):ap.error('Use --slices for degree 490.')
        left={e for e in E if 0 in e and 1 not in e};right={e for e in E if 1 in e and 0 not in e}
        common=set(sorted(set(E)-left-right)[:5])
        masks=args.slices or [mask(left|common)]*3+[mask(right|common)]*4
        if len(set(masks))<2:ap.error('The mixed cut needs at least two distinct slices.')
        u=np.array([valid_mask(m) for m in masks])
        key=5*u-u@incidence@incidence.T
        if not np.all(u.sum(1)==10) or not np.all(key==key[0]):ap.error('The slices fail the incidence condition.')
        cut=u[heights][:,local].T;pars=(1030,490,225,240)
    else:
        if args.slices is not None:ap.error('Use --lines, --factor, and --positions for degree 504.')
        thin,thick=args.lines or (0,1)
        if thin==thick or not 0<=thin<7 or not 0<=thick<7:ap.error('Specify two distinct affine lines from 0 to 6.')
        outside=np.flatnonzero((heights!=thin)&(heights!=thick)).tolist()
        positions=args.positions if args.positions is not None else outside[:18]
        if len(set(positions))!=18 or not set(positions)<=set(outside):ap.error('Choose 18 distinct positions outside the two lines.')
        hamilton=mask({tuple(sorted((j,(j+1)%7))) for j in range(7)})
        u=valid_mask(args.factor if args.factor is not None else hamilton)
        if not np.all(u@incidence==2):ap.error('The mask must give degree two at every local symbol.')
        cut=np.zeros((21,49),dtype=np.uint8);cut[:,positions]=1
        cut[:,heights==thin]=u[local,None];cut[:,heights==thick]=1-u[local,None]
        pars=(1030,504,253,240)
    graph=switch(a,np.r_[cut.ravel(),0].astype(np.uint8))
    if args.degree==504:graph=1-graph-np.eye(1030,dtype=np.uint8)
    data=encode(graph)
    check_srg(decode_graph6(data.rstrip()),pars)
    args.output.write_bytes(data)
    print('verified',pars,'written to',args.output)
if __name__=='__main__':main()
