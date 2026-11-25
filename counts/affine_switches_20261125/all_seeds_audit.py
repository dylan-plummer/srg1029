"""Independent incidence-flag orbit enumeration for all archived seeds."""
from functools import cache
from itertools import permutations

import pynauty
from all_seeds import reps
from pencils import *
from classify_schedules import representation


@cache
def independent_flags(starter):
    ff=factor_families(schedules(starter))
    full=(1<<21)-1
    both=[(i,j,m) for i,j in permutations(range(8),2) for m in ff[i]&ff[j]]
    triples=[((a,i),(b,j),(full^a^b,k)) for i,j,k in combinations(range(8),3)
             for a in ff[i] for b in ff[j] if not (a&b) and full^a^b in ff[k]]
    return both,triples


def subset_count(perm,k):
    unseen=set(perm)
    coeff=[1]+[0]*k
    while unseen:
        z=min(unseen)
        m=0
        while z in unseen:
            unseen.remove(z)
            z=perm[z]
            m+=1
        for j in range(k,m-1,-1):
            coeff[j]+=coeff[j-m]
    return coeff[k]


@cache
def pencil_orbits(h,ratios):
    # First orbit representatives of ordered intercept subsets. Burnside only
    # on the stabilizer of each such representative acting on its free cells.
    sub=[frozenset(x) for x in combinations(range(7),h)]
    unseen=set(product(sub,repeat=2))
    actions=[(p,p*q%7,i,j) for q in ratios for p in range(1,7) for i,j in product(range(7),repeat=2)]
    n=0
    while unseen:
        s,t=min(unseen,key=lambda k:(sorted(k[0]),sorted(k[1])))
        orbit=set()
        fixed=[]
        free={(x,y) for x,y in product(range(7),repeat=2) if (x in s)==(y in t)}
        for a,b,i,j in actions:
            nexts=frozenset((a*x+i)%7 for x in s)
            nextt=frozenset((b*y+j)%7 for y in t)
            orbit.add((nexts,nextt))
            if (nexts,nextt)==(s,t):
                fixed.append({v:((a*v[0]+i)%7,(b*v[1]+j)%7) for v in free})
        assert orbit<=unseen and len(orbit)*len(fixed)==len(actions)
        unseen-=orbit
        raw=sum(subset_count(p,25-h*(7-h)) for p in fixed)
        assert raw%len(fixed)==0
        n+=raw//len(fixed)
    return n


@cache
def triangles_orbits(symmetries):
    remainder=[(u,v,(1-u-v)%7) for u,v in product(range(1,7),repeat=2) if (1-u-v)%7]
    assert len(remainder)==31
    total=0
    for h in symmetries:
        total+=subset_count({p:tuple(p[j] for j in h) for p in remainder},18)
    assert total%len(symmetries)==0
    return total//len(symmetries)


def coordinates_map(g,d,z):
    return line(d,g[85+z]-85)


def check(old):
    phase='old' if old else 'new'
    rows={int(r['class']):list(map(int,[r['h1'],r['h2'],r['h3'],r['triangles']]))
          for r in csv.DictReader((HERE/f'{phase}_combined.tsv').open(),delimiter='\t')}
    accum=[0]*4
    for idx,st,seq,order in reps(old):
        generators,*_=pynauty.autgrp(representation(schedules(st))(seq))
        # Representatives retaining an actual plane permutation, obtained by
        # generator multiplication until every joint label/direction action occurs.
        identity=tuple(range(190))
        images={identity[:29]:identity}
        queue=[identity]
        for p in queue:
            for gen in generators:
                key=tuple(gen[j] for j in p[:29])
                if key not in images:
                    g=tuple(gen[j] for j in p)
                    images[key]=g
                    queue.append(g)
        assert len(queue)*294==order
        both,tri=independent_flags(tuple(st))
        both={(seq.index(d),seq.index(e),m) for d,e,m in both}
        tri={tuple(sorted((m,seq.index(i)) for m,i in t)) for t in tri}
        masks={m for t in tri for m,d in t}|{m for d,e,m in both}
        maps=[{m:sum(1<<g[i] for i in range(21) if m>>i&1) for m in masks} for g in queue]
        classes=[0]*4
        while both:
            d,e,m=min(both)
            image=set()
            ratios=set()
            for g,mp in zip(queue,maps):
                flag=(g[21+d]-21,g[21+e]-21,mp[m])
                image.add(flag)
                if flag!=(d,e,m):
                    continue
                def unit(f):
                    z=next(z for z in range(49) if line(f,z)==1)
                    return (coordinates_map(g,f,z)-coordinates_map(g,f,0))%7
                ratios.add(unit(e)*pow(unit(d),-1,7)%7)
            assert image<=both
            both-=image
            for h in (1,2,3):
                classes[h-1]+=pencil_orbits(h,tuple(sorted(ratios)))
        while tri:
            t=min(tri)
            image=set()
            sym=set()
            for g,mp in zip(queue,maps):
                objs=tuple((mp[m],g[21+d]-21) for m,d in t)
                flag=tuple(sorted(objs))
                image.add(flag)
                if flag==t:
                    sym.add(tuple(t.index(f) for f in objs))
            assert image<=tri
            tri-=image
            classes[3]+=triangles_orbits(tuple(sorted(sym)))
        assert classes==rows[idx],(idx,classes,rows[idx])
        accum=[a+b for a,b in zip(accum,classes)]
    return accum


if __name__=='__main__':
    for old in (True,False):
        print('80' if old else '54','seeds, independently checked',check(old),flush=True)
