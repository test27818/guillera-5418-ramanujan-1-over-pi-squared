"""Six monomial numerators on a reduced arrangement of d lines."""
import itertools as it
from collections import Counter
from time import time

def parts(n,k):
    if k==1: yield (n,);return
    for j in range(n+1):
        for a in parts(n-j,k-1):yield (j,)+a

def patterns(d):
    cols=sorted(a for a in parts(6,6) if max(a)<=d and a.count(0)>=2)
    allcols=tuple(it.permutations(range(d)))
    def rec(mat,remain):
        if len(mat)==d-1:
            if remain not in colset or remain<mat[-1]:return
            m=mat+(remain,)
            rs=tuple(zip(*m))
            if len(set(rs))<6 or (1,)*d in rs:return
            for perm in allcols:
                if tuple(sorted(zip(*(m[k] for k in perm))))<rs:return
            yield rs
            return
        pairs=[j for j in range(1,6) if all(q[j-1]==q[j] for q in mat)]
        for a in cols:
            if mat and a<mat[-1]:continue
            if any(a[i-1]>a[i] for i in pairs):continue
            if any(x>y for x,y in zip(a,remain)):continue
            yield from rec(mat+(a,),tuple(y-x for x,y in zip(a,remain)))
    colset=set(cols)
    yield from rec((),(d,)*6)

def ordinary_intersection_filter(rs):
    return all(sum(r[i]==r[j]==0 for r in rs)!=1 for i,j in it.combinations(range(len(rs[0])),2))

def basis3(rows):
    import sympy as s
    import math
    from flint import fmpz_mat
    d=len(rows[0])
    X,Y,Z=s.symbols('X Y Z')
    L=(X,Y,Z,X+Y+Z)
    powers=list(parts(d,3))
    vs=[]
    for r in (*rows,(1,)*d):
        v=s.Poly(math.prod(l**j for l,j in zip(L,r)),X,Y,Z)
        vs.append([int(v.coeff_monomial(u)) for u in powers])
    return fmpz_mat(vs).transpose()
def check4():
    c=Counter()
    from math import prod
    for rs in patterns(4):
        c['all']+=1
        if not ordinary_intersection_filter(rs):continue
        c['support']+=1
        a=basis3(rs)
        ker,n=a.nullspace()
        if n==0:continue
        c['rank'+str(7-n)]+=1
        if n!=1:continue
        v=[int(ker[i,0]) for i in range(7)]
        if not all(v):continue
        c['circuit']+=1
        if -23887872000*prod(v[:6])==v[6]**6:
            c['hit']+=1
            print('HIT',rs,v)
    print(c,flush=True)
if __name__=='__main__':
    check4()
    import sys
    if '--generate' in sys.argv:
        with open('planes5.dat','w') as fp:
            for rs in patterns(5):
                print(''.join(str(i) for r in rs for i in r),file=fp)

