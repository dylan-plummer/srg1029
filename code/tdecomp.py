"""Find T copies of the triangular graph T(m) on one label set (copy 0 = identity) such that every
pair of distinct labels is adjacent (shares a symbol) in exactly `a` copies.  CP-SAT."""
import sys, itertools, time
from ortools.sat.python import cp_model
m,T,a,workers,tl=map(int,sys.argv[1:6])
E=list(itertools.combinations(range(m),2)); n=len(E)
md=cp_model.CpModel()
z={(t,l,i):md.NewBoolVar('') for t in range(1,T) for l in range(n) for i in range(m)}
def Z(t,l,i): return (i in E[l]) if t==0 else z[t,l,i]
for t in range(1,T):
    for l in range(n): md.Add(sum(z[t,l,i] for i in range(m))==2)
    for i in range(m): md.Add(sum(z[t,l,i] for l in range(n))==m-1)
    # bijection: each symbol pair used by exactly one label
    for i,j in E:
        p=[]
        for l in range(n):
            b=md.NewBoolVar(''); md.AddBoolAnd([z[t,l,i],z[t,l,j]]).OnlyEnforceIf(b)
            md.AddBoolOr([z[t,l,i].Not(),z[t,l,j].Not()]).OnlyEnforceIf(b.Not()); p.append(b)
        md.AddExactlyOne(p)
    # symmetry breaking: label 0 -> {0,1} in each copy
    md.Add(z[t,0,0]==1); md.Add(z[t,0,1]==1)
for l1,l2 in itertools.combinations(range(n),2):
    terms=[]; const=len(set(E[l1])&set(E[l2]))
    for t in range(1,T):
        for i in range(m):
            w=md.NewBoolVar(''); md.AddMultiplicationEquality(w,[z[t,l1,i],z[t,l2,i]]); terms.append(w)
    md.Add(const+sum(terms)==a)
s=cp_model.CpSolver(); s.parameters.num_workers=workers; s.parameters.max_time_in_seconds=tl
t0=time.time(); r=s.Solve(md); print('m',m,'T',T,'a',a,s.StatusName(r),round(time.time()-t0,1),flush=True)
if r in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    for t in range(1,T):
        print('copy',t,[tuple(i for i in range(m) if s.Value(z[t,l,i])) for l in range(n)])
