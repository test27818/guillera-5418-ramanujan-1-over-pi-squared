"""Algebraic checks for the two-elliptic-curve chart."""
from sympy import symbols, simplify, factor, Rational as Q
from math import gcd
s,z,w,u,b,r,v,x=symbols('s z w u b r v x')
def j(c2,c4,c6):
    b2,b4,b6=4*c2,2*c4,4*c6
    b8=4*c2*c6-c4**2
    Delta=-b2**2*b8-8*b4**3-27*b6**2+9*b2*b4*b6
    return factor((b2*b2-24*b4)**3/Delta)
js=j(Q(1,4),s/54,s**2/(54**2))
jv=j(r,b,0)
assert simplify(js-27*(9-8*s)**3/(s**3*(1-s)))==0
assert simplify(jv-256*(v-3)**3/(v-4)).subs(v,r*r/b).cancel()==0
assert factor((256*(v-3)**3/(v-4))-1728)==64*v*(2*v-9)**2/(v-4)
assert factor((1-4*u)**2/(16*z/(1728*s*u))-27*s*(1-r)*r**2/z).subs(r,1-4*u).expand()==0
print(js,jv)
def witness(n,d,sinf,vpoleinf):
    L=6*n
    width=L//gcd(L,d*d)
    s0=(sinf==(d%3==0))
    es=width//(1 if d%3==0 else 3) if s0 else 0
    k=3*n
    inf=(d//gcd(d,k))%2==0
    v_infty=(vpoleinf==inf)
    ev=width*gcd(d,k)**2//k//(1 if inf else 2) if v_infty else 0
    return es+ev
for n in range(1,1001):
    for i in [True,False]:
        for j_ in [True,False]:
            L=6*n
            assert any(witness(n,d,i,j_)%3 for d in range(1,L+1) if L%d==0)
print('Cusp check passed for all orientations for 1 <= n <= 1000.')

