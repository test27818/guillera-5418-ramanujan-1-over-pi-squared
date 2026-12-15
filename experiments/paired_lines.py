"""An exact obstruction on two branches of the double-transposition line ansatz."""
import sympy as S
from math import prod
b,d= S.symbols("b d")
# columns denote respectively the first pair, second pair, cube and mixed product
M=S.Matrix([[1,15,15,1],[1,15*b,15*b**2,b**3],[1,3*d,3*d**2,d**3],
            [1,d-1-b,b-d-b*d,b*d]]).T
p=3*b*b*d-5*b*b-5*b*d*d+38*b*d-5*b-5*d*d+3*d
assert S.expand(M.det()-6*(b-1)*(b-d*d)*p)==0
cs=[S.factor((-1)**i*M[:3,[j for j in range(4) if j!=i]].det()) for i in range(4)]
f=4*cs[3]**3
g=prod(cs[:3])
a=5971968000
def simple(expr,var,avoid):
    h=S.Poly(expr,var,domain='QQ')
    assert h.degree()>0 and h.gcd(h.diff()).degree()==0
    assert h.gcd(S.Poly(avoid,var,domain='QQ')).degree()==0
    return h.degree()
u1=108*(d**2-6*d+1)**3
v1=(d+1)**2*(d**4-2*d**3+18*d**2-2*d+1)
assert S.expand((f*v1-g*u1).subs(b,d*d))==0
print("First component, unramified simple zeros:",simple(u1**2+a*v1**2,d,
      (b*(b-1)*g*f*p).subs(b,d*d)*v1))
u2=3375*(b-1)**2
v2=11*b*b+26*b+11
assert S.rem(f*v2-g*u2,p,d)==0
disc=S.discriminant(p,d)
assert S.degree(disc,b)==4
assert S.gcd(disc,S.diff(disc,b))==1
avoid=b*(b+1)*(b-1)*v2*disc*S.resultant(p,f*g*(b-d*d),d)
print("Second component, unramified simple zeros:",2*simple(u2**2+a*v2**2,b,avoid))
# Check whether all cofactors vanish, off the described divisor, using rank instead of a chosen row.
for col in (b-d**2,p):
    dots=[]
    for J in __import__('itertools').combinations(range(4),3):
        for I in __import__('itertools').combinations(range(4),3):
            u=S.expand(M.extract(I,J).det())
            dots.append(S.resultant(u,col,d))
    print("Possible exceptional first coordinate:",S.factor(S.gcd_list(dots)))
