"""Export one record per new ordinary graph on 1029 vertices."""
import csv
import gzip
import json
from collections import defaultdict
from hashlib import sha256
import numpy as np
from catalogue import adjacency
from decompose import here
from extensions import encode,switch


def main():
    starters=json.loads((here/'new_starters.json').read_text())
    reps={}
    for row in csv.DictReader((here/'placements.tsv').open(),delimiter='\t'):
        reps.setdefault(int(row['class']),row)
    pivots=defaultdict(list)
    for row in csv.DictReader((here/'pivot_witnesses.tsv').open(),delimiter='\t'):
        if row['series']=='new':pivots[int(row['class'])].append(int(row['pivot']))
    path=here/'graphs'/'all_1134_1029.g6.gz'
    num=0
    with path.open('wb') as raw,gzip.GzipFile(fileobj=raw,mode='wb',mtime=0,compresslevel=5) as out,(here/'descendant_index.tsv').open('w') as index:
        print('record\tclass\tisolate_vertex\tsha256',file=index)
        for i,r in sorted(reps.items()):
            A=adjacency(starters[int(r['schedule'])-1],tuple(map(int,r['assignment'])))
            B=np.zeros((1030,1030),dtype=np.uint8);B[:1029,:1029]=A
            for pivot in [1029]+sorted(pivots[i]):
                switched=switch(B,B[pivot])
                assert not switched[pivot].any()
                remaining=np.arange(1030)!=pivot
                blob=encode(switched[remaining,:][:,remaining])
                num+=1
                print(num,i,pivot,sha256(blob).hexdigest(),sep='\t',file=index)
                out.write(blob)
    assert num==1134
    print('records',num,'gzip bytes',path.stat().st_size,'sha256',sha256(path.read_bytes()).hexdigest())


if __name__=='__main__':main()
