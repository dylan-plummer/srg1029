"""Independently reconstruct every exported edge and verify all common-neighbour counts."""
import csv,json
from collections import Counter
from hashlib import sha256
from itertools import combinations,product
from pathlib import Path
here=Path(__file__).resolve().parent
def decode(raw):
    raw=raw.rstrip(b'\r\n')
    assert raw[0]==126 and all(63<=x<=126 for x in raw)
    n=0
    for x in raw[1:4]:n=64*n+x-63
    nbits=n*(n-1)//2
    assert len(raw)==4+(nbits+5)//6
    rows=[0]*n
    for j in range(n):
        for i in range(j):
            index=j*(j-1)//2+i
            if (raw[4+index//6]-63)>>(5-index%6)&1:
                rows[i]|=1<<j;rows[j]|=1<<i
    assert not nbits%6 or not (raw[-1]-63)&((1<<(6-nbits%6))-1)
    return rows
def native(st):
    E=list(combinations(range(7),2))
    sets=[]
    for d in range(8):
        masks=[]
        for a,b in E:
            label=(a,b) if d==7 else E[st[E.index(tuple(sorted(((a-d)%7,(b-d)%7))))]]
            masks.append(sum(1<<z for z in label))
        sets.append(masks)
    for a,b in combinations(range(21),2):
        assert sum(bool(row[a]&row[b]) for row in sets)==4
    D=[[7 if x==0 else y*pow(x,-1,7)%7 for y in range(7)] for x in range(7)]
    rows=[]
    for i in range(1029):
        e,rem=divmod(i,49);x,y=divmod(rem,7);row=0
        for f in range(21):
            if f==e:continue
            for u,v in product(range(7),repeat=2):
                d=D[(u-x)%7][(v-y)%7]
                if (x,y)==(u,v) or not sets[d][e]&sets[d][f]:row|=1<<(49*f+7*u+v)
        rows.append(row)
    return rows
def cuts(base,n,comp):
    B=base+[0];allbits=(1<<1030)-1
    side=sum(1<<i for i in range(1029) if (i%49<25 if comp else i//49<10))
    return [(x^(allbits^side if side>>i&1 else side)^(allbits^(1<<i) if comp else 0)) for i,x in enumerate(B)]
def main():
    st=json.loads((here/'new_starters.json').read_text())
    for k,s in enumerate(st,1):
        r=native(s)
        for tag,expected,val,lam,mu in [('1029_500',r,500,235,250),('1030_490',cuts(r,1030,False),490,225,240),('1030_504',cuts(r,1030,True),504,253,240)]:
            p=here/'graphs'/f'S{k}_{tag}.g6';blob=p.read_bytes();rows=decode(blob)
            assert rows==expected
            assert all(v.bit_count()==val and not (v>>i&1) for i,v in enumerate(rows))
            hist=Counter(((a>>j&1),(a&rows[j]).bit_count()) for i,a in enumerate(rows) for j in range(i))
            n=len(rows);m=n*val//2
            assert hist=={(1,lam):m,(0,mu):n*(n-1)//2-m}
            print(p.name,hist[(1,lam)],hist[(0,mu)],sha256(blob).hexdigest(),flush=True)
if __name__=='__main__':main()
