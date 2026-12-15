"""Compute linear-dependence obstructions for six-line arrangements."""
from flint import fmpz_mpoly_ctx, fmpz_mat, fmpz_poly
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from collections import Counter,defaultdict
from math import prod
from pathlib import Path
R=fmpz_mpoly_ctx.get(('a','b','c','d'))
a,b,c,d=R.gens()
z=a*0
o=z+1
X=(o,z,z);Y=(z,o,z);Z=(z,z,o)
P=(o,o,z)
Q=(o,z,o)
base=[(X,Y,Z,(o,o,o),(o,a,b),(o,c,d)),(X,Y,P,Z,(o,a,o),(o,b,c)),
      (X,Y,P,Z,(o,a,o),(b,a*b,o)),(X,Y,P,Z,Q,(o,a,b)),
      (X,Y,P,Z,Q,(z,o,a)),(X,Y,P,Z,Q,(z,o,-o)),
      (X,Y,P,(o,a,z),Z,(o,b,o)),(X,Y,P,(o,a,z),Z,Q)]
def det3(u,v,w):
    return sum(u[i]*(v[(i+1)%3]*w[(i+2)%3]-v[(i+2)%3]*w[(i+1)%3]) for i in range(3))
@lru_cache(None)
def forbidden(t):
    A=[]
    for ijk in combinations(range(6),3):
        v=det3(*(base[t][j] for j in ijk))
        if v and not v.is_constant():
            for f,e in v.factor()[1]:
                if all(f!=u and f!=-u for u in A):A.append(f)
    return tuple(A)
def trim(f,t):
    if not f:return f
    f=f//f.content()
    for u in forbidden(t):
        while not f%u:
            f=f//u
    return f
powers=list(combinations_with_replacement(range(3),6))
@lru_cache(None)
def mon(t,r):
    co={():o}
    for L,m in zip(base[t],r):
        for _ in range(m):
            tmp={}
            for v,j in co.items():
                for k,w in enumerate(L):
                    if w:
                        s=tuple(sorted(v+(k,)))
                        tmp[s]=tmp.get(s,z)+j*w
            co=tmp
    return tuple(co.get(w,z)for w in powers)

def matrix_of(t,rs):
    return list(zip(*(mon(t,r) for r in (*rs,(1,)*6))))
def basis(M,j=0):
    val=(7,11,19,23)
    B=fmpz_mat([[int(x(*val)) for x in col] for col in zip(*M)])
    A,den,r=B.rref()
    return tuple(next(k for k in range(A.ncols()) if A[i,k]) for i in range(r))
def condense(M):
    n=len(M[0])
    @lru_cache(None)
    def det(S):
        if not S:return o
        j=n-len(S)
        return sum(((-1)**i*M[r][j]*det(S[:i]+S[i+1:]) for i,r in enumerate(S) if M[r][j]),z)
    return det
def trial(t,rs):
    M=matrix_of(t,rs)
    S=basis(M)
    if len(S)<7:return 'rank'+str(len(S))
    F=condense(M)
    v=trim(F(S),t)
    if v.is_constant():return 'unit'
    if t==5:return 'rank7'
    pool=[]
    for k in range(7):
        for j in range(28):
            if j in S:continue
            T=S[:k]+(j,)+S[k+1:]
            if not any(M[j]):continue
            D=trim(F(T),t)
            if not D:continue
            if D.is_constant():return 'unit'
            if t in (4,7):
                v=v.gcd(D)
                if v.is_constant():return 'gcd'
    return 'pending'
def rows():
    for i,line in enumerate(Path('candidates6.dat').read_text().splitlines()):
        t,r=line.split()
        yield i,int(t),tuple(tuple(map(int,r[j:j+6])) for j in range(0,36,6))
if __name__=='__main__':
    cc=Counter()
    for t in range(8):
        print(t,forbidden(t))
        assert all(f(7,11,19,23)for f in forbidden(t))
    with open('out6.txt','w') as file:
        for i,t,rs in rows():
            v=trial(t,rs)
            print(i,t,v,file=file)
            cc[t,v]+=1
            if i%500==0:
                file.flush()
                print(i,cc,flush=True)
    print(cc)
