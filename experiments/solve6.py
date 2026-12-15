from matrices6 import *
from itertools import combinations
import sympy as sp
vars4=sp.symbols("a b c d")
inv=sp.Symbol('iv')
nvar=[4,3,2,2,1,0,2,1]
def tosym(u):
    return sp.Add(*(int(c)*sp.prod(a**i for a,i in zip(vars4,r)) for r,c in u.terms()))
def restrictions(t,rs,i):
    L=base[t][i]
    j=next(j for j in range(3) if L[j] and L[j].is_constant())
    A=[]
    for row in rs:
        if row[i]:continue
        q=[o]
        for v,num in zip(base[t],row):
            if num:
                u1,u2=[L[j]*v[k]-L[k]*v[j]for k in range(3) if k!=j]
                for _ in range(num):q=[r*u1+s*u2 for r,s in zip([z]+q,q+[z])]
        A.append(q)
    M=list(zip(*A))
    F=condense(M)
    for T in combinations(range(7),len(A)):
        l=F(T)
        if l:yield trim(l,t)
def gro(t,equations):
    if not equations:return []
    nv=nvar[t]
    if not nv:return [o]
    common=set()
    eq=[]
    for x in equations:
        a=trim(x,t)
        if not a:continue
        if a.is_constant():return [o]
        if str(a) not in common and str(-a) not in common:
            common.add(str(a))
            eq.append(tosym(a))
    var=vars4[:nv]
    if not eq:return []
    def trans(h):
        a=z
        for mon,c in h.terms():
           a+=int(c)*prod(v**n for v,n in zip(R.gens(),mon))
        return trim(a,t)
    for _ in range(4):
        g=sp.groebner(eq,*var,order="grevlex")
        if len(g)==1 and g.polys[0].is_ground:return [o]
        r=[trans(h)for h in g.polys]
        if any(x.is_constant() for x in r):return [o]
        if all(g.reduce(tosym(e))[1]==0 for e in r):return r
        eq=[tosym(e) for e in r]+list(g)
    return r
def trial2(t,rs):
    eq=[]
    for j in range(6):
        eq=gro(t,eq+list(restrictions(t,rs,j)))
        if eq==[o]:return 'restrict'
    if not eq:return 'open'
    return ';'.join(map(str,eq))
def check_constant(t,rs):
    r=matrix_of(t,rs)
    P=fmpz_mat([[int(x(7,11,19,23)) for x in u] for u in r])
    ker,n=P.nullspace()
    if not n:return 'no'
    if n>1:return 'movable'
    vals=[int(ker[j,0])for j in range(7)]
    if not all(vals):return 'zero'
    return str(prod(vals[:6]))+'/'+str(vals[6]**6)
if __name__=='__main__':
    good=set(map(int,open('local6.dat')))
    for i,t,rs in rows():
        if i not in good:continue
        if t==5:print(i,t,check_constant(t,rs),flush=True);continue
        print(i,t,trial2(t,rs),flush=True)

