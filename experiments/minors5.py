"""Exact maximal minors of the six-unit matrix for pole lines in P2."""
import itertools as it
from functools import lru_cache
from math import prod
from collections import Counter
from flint import fmpz_mpoly_ctx, fmpz_mat
from plane5 import supported
R=fmpz_mpoly_ctx.get(('a','b'))
a,b=R.gens()
z=a*0;o=z+1
X=(o,z,z);Y=(z,o,z);Z=(z,z,o)
base=[(X,Y,Z,(o,o,o),(o,a,b)), (X,Y,(o,o,z),Z,(o,a,o)),(X,Y,(o,o,z),Z,(o,z,o))]
bad=[a*b*(a-o)*(b-o)*(a-b),a*(a-o),o]
powers=sorted({tuple(sorted(x)) for x in it.product(range(3),repeat=5)})
@lru_cache(None)
def mon(t,r):
    co={():o}
    for L,m in zip(base[t],r):
        for _ in range(m):
            tmp={}
            for v,j in co.items():
                for k,c in enumerate(L):
                    if not c:continue
                    w=tuple(sorted(v+(k,)))
                    tmp[w]=tmp.get(w,z)+j*c
            co=tmp
    return tuple(co.get(w,z) for w in powers)
def dets(M):
    cols=len(M[0])
    @lru_cache(None)
    def d(rows,n):
        if n==0:return o
        return sum(((-1)**k*M[r][cols-n]*d(rows[:k]+rows[k+1:],n-1)
                    for k,r in enumerate(rows) if M[r][cols-n]),z)
    return lambda rows:d(rows,len(rows))
def pivots(M,uv):
    B=fmpz_mat([[int(x(*uv)) for x in col] for col in zip(*M)])
    A,d,r=B.rref()
    return tuple(next(j for j in range(A.ncols()) if A[i,j]) for i in range(r))
def clean(L,p):
    if not L:return L
    while True:
        g=L.gcd(p)
        if g.is_constant():break
        L=L//g
    return L//L.content()
def classify(t,rs):
    M=list(zip(*(mon(t,r)for r in (*rs,(1,)*5))))
    sub=pivots(M,(7,19))
    if len(sub)<7:
        if t==2:
            A=fmpz_mat([[int(v(7,19)) for v in row] for row in M])
            ker,n=A.nullspace()
            if n==2:
                assert sorted([[int(ker[i,j]) for i in range(7)] for j in range(2)])==sorted(
                      [[3,-3,3,-3,-3,3,0],[-1,0,0,1,1,0,3]])
                return ('free pencil',)
            assert n==1
            v=[int(ker[i,0]) for i in range(7)]
            if not all(v):return ('vanishing coefficient',)
            assert prod(v[:6])*729==v[6]**6
            return ('wrong t',)
        assert t==1 and len(sub)==6
        N=[row[0:3]+row[4:] for row in M]
        w=dets(N)(pivots(N,(7,19)))
        assert w and w.is_constant()
        assert all(row[3]-row[4]-row[5]==0 or row[3]+row[4]-row[5]==0 for row in M)
        assert any(all(row[3]+i*row[4]+j*row[5]==0 for row in M)
                   for i,j in it.product([1,-1],repeat=2))
        return ('vanishing coefficient',)
    F=dets(M)
    h=clean(F(sub),bad[t])
    if h.is_constant():return ('unit',)
    eq=[h];g=h
    for j in range(21):
        if j in sub:continue
        for k in range(7):
            u=clean(F(sub[:k]+(j,)+sub[k+1:]),bad[t])
            if u.is_constant() and u:return ('unit',)
            if u and not any(u==v or u==-v for v in eq):
                eq.append(u)
                g=g.gcd(u)
                if t==1 and g.is_constant():return ('gcd',)
    if t==1:return ('root',str(g))
    import sympy as s
    uu,vv,inv=s.symbols("a b t")
    varmap={'a':uu,'b':vv}
    parse=lambda v:s.sympify(str(v).replace('^','**'),locals=varmap)
    I=s.groebner([inv*parse(bad[t])-1]+[parse(v)for v in eq],inv,uu,vv,order='grevlex')
    if I.contains(s.S.One):return ('unit ideal',)
    return ('candidate',str(I))
if __name__=='__main__':
 cc=Counter()
 for t,rs in supported():
    test=classify(t,rs)
    cc[t,test[0]]+=1
    if test[0] not in ('gcd','unit','unit ideal'):print(t,rs,test,flush=True)
 print(cc)

