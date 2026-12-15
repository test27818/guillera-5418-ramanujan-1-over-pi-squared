"""Necessary cancellations on every pole line, using arbitrary cross-ratios."""
from matrices6 import *
import itertools
groups=[[],['012'],['012','345'],['012','034'],['012','034','135'],
        ['012','034','135','245'],['0123'],['0123','045']]
def lineinfo(t,rs,j):
    gs=[tuple(int(i) for i in g if int(i)!=j) for g in groups[t] if str(j)in g]
    gs.extend([(i,)for i in range(6) if i!=j and not any(i in g for g in gs)])
    A=[tuple(sum(x[i]for i in g)for g in gs) for x in rs if not x[j]]
    B=[[v-min(col)for v in col]for col in zip(*A)]
    B=[row for row in B if any(row)]
    if not B:return ()
    B.sort(key=lambda r:tuple(sorted(r)))
    return tuple(sorted(zip(*B)))
@lru_cache(None)
def binary(r):
    q=[o]
    for root,e in zip((None,z,o,a,b),r):
        if root is None:continue
        for _ in range(e):
            q=[v-root*w for v,w in zip([z]+q,q+[z])]
    return q+[z]*(sum(r)+1-len(q))
def strip(f):
    if not f:return f
    for r in (a,b,a-1,b-1,a-b):
        while not f%r:f=f//r
    return f//f.content()
@lru_cache(None)
def obstruct(info):
    if not info:return False
    mult=Counter(info);m=len(mult)
    if min(mult.values())>1:return False
    l=len(info[0]);d=sum(info[0])
    M=list(zip(*(binary(r)for r in mult)))
    S=basis(M)
    if l<=3:
        n=fmpz_mat([[int(x(0,0,0,0))for x in w] for w in M])
        ker,dim=n.nullspace()
        return any(v==1 and not any(ker[j,i] for i in range(dim)) for j,v in enumerate(mult.values()))
    if len(S)<m:return False
    F=condense(M)
    v=strip(F(S))
    if v.is_constant():return True
    for u in combinations(range(d+1),m):
        h=strip(F(u))
        if h and h.is_constant():return True
        if l==4:
            v=v.gcd(h)
            if v.is_constant():return True
    return False
if __name__=='__main__':
    cc=Counter()
    with open('local6.dat','w') as out:
        for i,t,rs in rows():
            if any(obstruct(lineinfo(t,rs,j))for j in range(6)):continue
            print(i,file=out)
            cc[t]+=1
    print(cc)

