"""Exact checks for the three bielliptic involution patterns and selected cusps."""
from sympy import symbols, factor, cancel, Poly, I, S, diff
t=symbols('t')
def rat(x):return factor(cancel(x))
def order(f,t0):
    u,v=rat(f).as_numer_denom()
    def vo(a):
        j=0
        while a.subs(t,t0)==0:
            a=diff(a,t)
            j+=1
        return j
    return vo(u)-vo(v)
def check(lam,K,R,E,t0,vals):
    a=[order(f,t0) for f in (lam,lam-1,K,R,1-R,E)]
    print(rat(lam),rat(lam-1),'orders:',a)
    assert a==vals
    for f in [lam,lam-1]:
        u,v=rat(f).as_numer_denom()
        print([e for _,e in Poly(u,t,extension=I).factor_list()[1]])
R=t**2*(2-t**2)/(1-t**2)
E=t**4
X=t+1/t
Y=1/(t*(1-t**2))
check((X-2)/(Y-2),t*(Y-2),R,E,-1,[1,0,-1,-1,-1,0])
R=t-S.Half
E=(t-1)/4
for q in [I/2,-I/2]:
    Y=(t-1)/q
    check(-2/(Y-2),q*(Y-2),R,E,1,[0,1,0,0,0,1])
a=-(2*t+3)/(t*t-3)
q=1+a*t
b=(1-a)*(2*a-1)/a
c=a*(1-b)/(1-a)
assert rat(q*q-a*(a-b))==0
assert rat(1-a-b-c+a*b+a*c+b*c)==0
K=rat(1+c-2*a-2*q)
L=rat((b-2*a-2*q)/K)
R=rat(a+b+c-1)
E=rat(a*b*c)
check(L,K,R,E,-1,[-2,-2,2,0,0,1])
print('All orders checked.')
