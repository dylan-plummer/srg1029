"""Find all four-vertex regular Godsil--McKay cells via binary adjacency columns."""
from collections import defaultdict,Counter
from itertools import combinations
from pathlib import Path
import sys
root=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(root/'schedule_trades_20261125'))
from audit import decode

def cells(rows):
    for parity in (0,1):
        columns=[x^(parity<<i) for i,x in enumerate(rows)]
        pairs={};extra=defaultdict(list);ans=set()
        for j,b in enumerate(columns):
            for i in range(j):
                key=b^columns[i]
                if key not in pairs:pairs[key]=(i,j);continue
                for u,v in [pairs[key],*extra[key]]:
                    s=tuple(sorted((u,v,i,j)))
                    if len(set(s))<4 or s in ans:continue
                    deg=[sum(rows[a]>>h&1 for h in s) for a in s]
                    if len(set(deg))==1:ans.add(s)
                extra[key].append((i,j))
        print(parity,len(ans),next(iter(ans),None),flush=True)
for p in sys.argv[1:]:
 print(Path(p).name,flush=True);cells(decode(Path(p).read_bytes()))
