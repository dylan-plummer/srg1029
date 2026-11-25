"""Unordered supports for a regular eight-chart development of balanced triangular graphs."""
from itertools import combinations
from collections import Counter
E=list(combinations(range(7),2))
T=[[int(i!=j and bool(set(a)&set(b))) for j,b in enumerate(E)] for i,a in enumerate(E)]
def cross(a,b):return sum(T[x][y] for x in a for y in b)
def options(n):
    return [p for p in combinations(range(1,21),n) if sum(T[0][x] for x in p)==n//2 and cross(p,p)==n*(n-1)//2]
def supports(groups,cyclic=False):
    four=options(4)
    if not cyclic:
        four=[a for a in four if all(T[i][j]+T[k][l]==1 for i,j,k,l in ((a[0],a[1],a[2],a[3]),(a[0],a[2],a[1],a[3]),(a[0],a[3],a[1],a[2])))]
    partial=[];pool=set(range(1,21))
    def visit(remaining,rank,left):
        if rank==len(groups):yield tuple(partial);return
        size=groups[rank]
        for a in (four if size==4 else combinations(sorted(remaining),size)):
            if not set(a)<=remaining or (rank and size==groups[rank-1] and a<=partial[-1]):continue
            if size>4 and (sum(T[0][x] for x in a)!=size//2 or cross(a,a)!=size*(size-1)//2):continue
            if any(cross(a,b)!=len(a)*len(b)//2 for b in partial):continue
            partial.append(a);yield from visit(remaining-set(a),rank+1,left);partial.pop()
    return visit(pool,0,None)
if __name__=='__main__':
    for sh in [(4,4,4,4,4),(4,4,4,8)]:
        n=0
        for sets in supports(sh):
            n+=1
            if n==1:print(sh,sets,flush=True)
        print(sh,n,flush=True)
