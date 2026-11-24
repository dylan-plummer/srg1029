"""Export and check one full graph per classified starter/direction assignment."""
import csv
import hashlib
from itertools import combinations, product

import numpy as np

from classify_schedules import E, schedules
from extensions import HERE, G6, encode
from switch_classes import triangles_through_neighbourhood


def main():
    starters=[tuple(map(int,line.split()[1:])) for line in (HERE/'starters.txt').read_text().splitlines() if line.startswith('HIT ')]
    coords=np.array(list(product(range(7),repeat=2)))
    delta=(coords[:,None,:]-coords[None,:,:])%7
    x,y=delta[:,:,0],delta[:,:,1]
    inv=np.array([0]+[pow(i,-1,7) for i in range(1,7)])
    direction=y*inv[x]%7
    direction[x==0]=7
    np.fill_diagonal(direction,8)
    with (HERE/'schedules.tsv').open() as f:
        reps={}
        for info in csv.DictReader(f,delimiter='\t'):
            reps.setdefault(int(info['isomorphism_class']),info)
    signatures=set(); local_tiles={}
    for h,starter in enumerate(starters,1):
        graphs=[]
        for stars in schedules(starter):
            incidence=np.array([[i in star for star in stars] for i in range(21)],dtype=np.int16)
            graphs.append((incidence@incidence.T==0).astype(np.uint8))
        local_tiles[h]=graphs

    with (HERE/'srg1029_affine_80.g6').open('wb') as out,(HERE/'affine_audit.tsv').open('w') as report:
        writer=csv.writer(report,delimiter='\t',lineterminator='\n')
        writer.writerow(('class','graph6_sha256','sorted_4_clique_counts_through_one_vertex_per_fibre'))
        for idx,info in sorted(reps.items()):
            perm=list(map(int,info['schedules_at_slopes_0_to_7']))
            local=local_tiles[int(info['starter_ordinal'])]
            tiles=np.stack([local[i] for i in perm]+[1-np.eye(21,dtype=np.uint8)])
            A=tiles[direction].transpose(2,0,3,1).reshape(1029,1029)
            assert np.array_equal(A,A.T) and not A.diagonal().any() and np.all(A.sum(axis=1)==500)
            blob=encode(A);out.write(blob)
            if idx==1: assert blob==G6.read_bytes()
            rows=[int.from_bytes(packed.tobytes(),'little') for packed in np.packbits(A,axis=1,bitorder='little')]
            for i in range(0,1029,49):
                assert all((rows[i]&r).bit_count()==(500 if j==i else (235 if A[i,j] else 250))
                           for j,r in enumerate(rows))
            signature=tuple(sorted(triangles_through_neighbourhood(rows,i) for i in range(0,1029,49)))
            signatures.add(signature)
            writer.writerow((idx,hashlib.sha256(blob).hexdigest(),','.join(map(str,signature))))
    print(len(reps),'verified representatives;',len(signatures),'distinct four-clique signatures',flush=True)


if __name__=='__main__':
    main()
