"""Find schedules outside the unordered catalogue of the sixteen old starters."""
import json,sys
from pathlib import Path
from decompose import canonical,schedules,source
def read_starters(p):
    return [list(map(int,l.split()[1:])) for l in Path(p).read_text().splitlines() if l.startswith('HIT') and len(l.split())==22]
if __name__=='__main__':
    old={canonical(schedules(s)) for s in read_starters(source/'starters.txt')}
    distinct={};observed=set()
    for s in read_starters(sys.argv[1]):
        key=canonical(schedules(s))
        observed.add(key)
        if key not in old:distinct.setdefault(key,s)
    print('old schedules',len(old),'cyclic schedules',len(observed),'shared',len(old&observed),'new',len(distinct))
    for s in list(distinct.values())[:3]:print(s)
    if len(sys.argv)>2 and distinct:Path(sys.argv[2]).write_text(json.dumps(list(distinct.values()),indent=1)+'\n')
