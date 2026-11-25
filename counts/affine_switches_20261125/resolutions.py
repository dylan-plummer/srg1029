"""Resolve the stars of the 2-(21,6,4) design in all possible ways."""
import sys,json
from pathlib import Path
from itertools import combinations
here=Path(__file__).resolve().parent
src=here.parent/'schedule_trades_20261125';sys.path.insert(0,str(src))
from novel import read_starters,source
from decompose import schedules,canonical

def charts(pool):
    meet=[sum(1<<j for j,b in enumerate(pool) if (a&b).bit_count()==1 and j>i) for i,a in enumerate(pool)]
    output=[]
    def extend(part,avail,once,twice):
        if len(part)==7:
            assert twice==(1<<21)-1;output.append(part);return
        while avail.bit_count()>=7-len(part):
            bit=avail&-avail;avail-=bit;j=bit.bit_length()-1
            if pool[j]&twice:continue
            extend(part+(j,),avail&meet[j],once|pool[j],twice|(once&pool[j]))
    extend((),(1<<len(pool))-1,0,0)
    return output

def main():
    sts=json.loads((src/'new_starters.json').read_text())+read_starters(source/'starters.txt')
    known={canonical(schedules(st)) for st in sts};seen=set()
    for st in sts:
        ss=schedules(st);key=canonical(ss)
        if key in seen:continue
        seen.add(key)
        pool=[sum(1<<x for x in star) for d in ss for star in d]
        assert len(set(pool))==len(pool)
        cs=charts(pool);opts=[[] for _ in pool]
        for i,c in enumerate(cs):
            for v in c:opts[v].append((i,sum(1<<x for x in c)))
        count=0
        def build(uncovered,part):
            nonlocal count
            if not uncovered:
                count+=1
                result=[[[x for x in range(21) if pool[j]>>x&1] for j in cs[i]] for i in part]
                sig=canonical(result)
                if sig not in known:
                    known.add(sig);(here/f'resolution_{len(known)}.json').write_text(json.dumps(result))
                return
            v=min((i for i in range(56) if uncovered>>i&1),key=lambda i:sum(mask&uncovered==mask for _,mask in opts[i]))
            for k,mask in opts[v]:
                if uncovered&mask==mask:build(uncovered^mask,part+[k])
        build((1<<56)-1,[])
        print(len(seen),len(cs),count,'schedules so far',len(known),flush=True)
if __name__=='__main__':main()
