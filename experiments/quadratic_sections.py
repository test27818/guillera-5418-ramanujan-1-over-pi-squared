"""Quadratic bisection contact calculation. Work over Q[p,q]."""
from flint import fmpz_mpoly_ctx
from bisection import norm_test
R=fmpz_mpoly_ctx.get(('p','q'))
p,q=R.gens()
n=p**3*q
hden=1+q-2*p*q
hnum=-1-q
jnum=p*q*(q-1)
def mul(x,y):
    v=[0]*(len(x)+len(y)-1)
    for i,a in enumerate(x):
        for j,b in enumerate(y): v[i+j]+=a*b
    return v
# H and D have common denominator hden
H=[p*(hden+hnum),-hden-hnum,hnum]
D=[p*q*(1-p)*hden+jnum*p,(-2-p*q)*hden-jnum,jnum]
sn=jnum*hden
sd=4*D[0]*D[2]-D[1]**2
W=mul(H,D)
W[0]+=n*hden**2
C=mul(W,W)
for i,a in enumerate(mul(H,mul(H,H))):C[i]+=4*hden*a
P=mul([p,-1,1],[p,-1,1])
# divide by square of contact polynomial
coeff=[]
for i in range(4,-1,-1):
    a=C[4+i];coeff.append(a)
    for j,b in enumerate(P):C[i+j]-=a*b
assert not any(C)
common=coeff[0]
for a in coeff[1:]:common=common.gcd(a)
A,B,C,D1,E=[v//common for v in coeff]
I=12*A*E-3*B*D1+C*C
J=72*A*C*E+9*B*C*D1-27*A*D1*D1-27*B*B*E-2*C**3
disc=4*I**3-J**2
def calc(z1,z2,dual=0):
    den=z2*1728*n*sn**3
    num=z1*sd**3
    g=den.gcd(num);num=num//g;den=den//g
    if dual:num=den-num
    c4=den*(9*den-8*num)
    c6=den*(-27*den**2+36*num*den-8*num**2)
    a=6912*I**3*num**3*(den-num)
    b=27*den*(9*den-8*num)**3*disc
    F=(a-b)//a.gcd(b)
    return F,I*J*c4*c6*common
if __name__=='__main__':
    print('common',common.factor(), 'D',sd.factor(),flush=True)
    print('disc',[(j.degrees(),e) for j,e in disc.factor()[1]],flush=True)
    for t in [0,1]:
        F,g=calc(-1,512000,t)
        print(t,len(F),F.degrees(),flush=True)
        for f,e in F.factor()[1]:
            print('factor',f.degrees(),e,len(f),flush=True)
            if min(f.degrees())>0:
                print('tests',[bool(norm_test(f,h)) for h in (g,g*sd)],flush=True)

