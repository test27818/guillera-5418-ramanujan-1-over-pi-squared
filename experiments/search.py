"""Search for rational curves on the sextic mirror in degrees 3 and 4.
Requires python-flint and SymPy. Curves have x_i=c_i B_i / D with B_i supported
on the distinct linear factors of D, and sum x_i = 1.
"""
from itertools import permutations, product
from flint import fmpz_poly as P, fmpz_mat
from collections import Counter

TARGET = -11664*512000
perms = [p+(4,) for p in permutations(range(4))]
def patterns(m):
    cols = [a for a in product(range(min(6,m)+1),repeat=5)
            if sum(a)+a[-1]==6 and a.count(0)>=2]
    normal = {a:tuple(sorted(a[:4]))+(a[4],) for a in cols}
    def enum(prev, left, group):
        if len(prev)==m-1:
            if left not in normal or left<prev[-1]:return
            allcols = prev+(left,)
            if allcols not in seen:
                rows=tuple(zip(*allcols))
                if len(set(rows))!=5 or (1,)*m in rows:return
                yield rows
                for p in perms:
                    seen.add(tuple(sorted(zip(*(rows[i] for i in p)))))
            return
        for a in cols:
            if prev and a<prev[-1]:continue
            if not prev and a!=normal[a]:continue
            if group and any(tuple(a[i] for i in p)<a for p in group):continue
            if any(x>y for x,y in zip(a,left)):continue
            newgroup=[p for p in group if all(a[i]==a[j] for i,j in enumerate(p))]
            yield from enum(prev+(a,),tuple(y-x for x,y in zip(a,left)),newgroup)
    seen=set()
    yield from enum((),(m,)*5,perms)
def powers(rows,t):
    x=P([0,1])
    return [x**r[0]*(x-1)**r[1]*(x-t)**(r[3] if len(r)>3 else 0)
            for r in (*rows,(1,)*len(rows[0]))]
def minors(rows,t):
    forms = powers(rows,t)
    vs=[ [f[i] for i in range(5)] for f in forms ]
    return [(-1)**i*fmpz_mat(vs[:i]+vs[i+1:]).det() for i in range(6)]
def interpolate(points):
    x=P([0,1])
    w=1
    ret=P([0])
    for i,a in enumerate(points):
        ret += w*((a-ret(i))//w(i) if i else a)
        w*=x-i
    return ret
def coeffs4(rows):
    deg = sum(r[3] for r in rows)+1
    coeffs = [interpolate(col) for col in zip(*(minors(rows,t) for t in range(deg+1)))]
    return coeffs[:5]+[-coeffs[-1]]
def coeffs3(rows):
    import sympy as s
    a=s.Matrix([[int(f[i]) for f in powers(rows,0)] for i in range(4)])
    b=a.nullspace()
    if len(b)!=2: return [P([0])]*6
    scale = int(s.ilcm(*(v.q for vs in b for v in vs)))
    r=[P([int(x*scale),int(y*scale)]) for x,y in zip(*b)]
    return r[:5]+[-r[-1]]
def check(coef,stats):
    if not all(coef):
        stats['singular' if not any(coef) else 'zero']+=1
        return []
    a,b,c,d,e,h=coef
    f=a*b*c*d*e**2
    g=h**6
    v=f.gcd(g)
    f,g=f//v,g//v
    if f.degree()<=0 and g.degree()<=0:
        stats['constant']+=1
        return []
    stats['nonconstant']+=1
    if (f.degree()%2) or any(k%2 for p,k in f.factor_squarefree()[1]):return []
    stats['even zeros']+=1
    if (g.degree()%2): return []
    out=[]
    for mult in (TARGET,-11664*4096//729,11664*15625//729):
        if all(k%2==0 for p,k in (mult*f-g).factor_squarefree()[1]):
            out.append((mult,f,g))
    return out
if __name__=='__main__':
    import sys
    if '--generate' in sys.argv:
        with open('patterns6.dat','w') as fp:
            for rs in patterns(6):
                print(''.join(str(i) for r in rs for i in r),file=fp)
    for m in (3,4):
        stats=Counter()
        for rows in patterns(m):
            stats['all']+=1
            for hit in check((coeffs3 if m==3 else coeffs4)(rows),stats):
                print('hit',rows,hit)
        print(m,stats)
