"""Matching loci of bisections with linear first Weierstrass coordinate."""
from flint import fmpz_mpoly_ctx,nmod_poly
R=fmpz_mpoly_ctx.get(('k','d'))
k,d=R.gens()
m=k**2*(d+2*k)
u=d+3*k
l=1-4*d
# quartic coefficients, from (4*k^2*(T-1)^3*l^2 + g(T)^2)/T^2.
a0=2*k*l
a1=-3*k*l
a2=u*(l+u)
a3=-u**2
A=a3*a3;B=2*a2*a3
C=a2*a2+2*a1*a3
D=2*a0*a3+2*a1*a2+4*k**2*l**2
E=2*a0*a2+a1**2-12*k**2*l**2
I=12*A*E-3*B*D+C*C
J=72*A*C*E+9*B*C*D-27*A*D*D-27*B*B*E-2*C**3
disc=4*I**3-J**2

def match(z1,z2,dual=False):
    return target(I,J,m,z1,z2,dual)

def target(I,J,m,z1,z2,dual=False):
    disc=4*I**3-J**2
    num=R.constant(z1)
    den=1728*m*z2
    if dual:num=den-num
    c4=den*(9*den-8*num)
    c6=den*(-27*den**2+36*num*den-8*num**2)
    rel=6912*I**3*num**3*(den-num)-27*den*(9*den-8*num)**3*disc
    f=rel//rel.gcd(disc*num*den*(den-num)*I)
    return f,J*c4*I*c6

def norm_test(F,h,q=1009):
    # If the function-field norm is constant times a square over C(k),
    # ratios of nonzero rational specializations are rational squares.
    def ev(f,x):
        co=[0]*(int(f.degrees()[1])+1)
        for (i,j),c in f.terms():
            co[j]=(co[j]+int(c)*pow(x,i,q))%q
        return nmod_poly(co,q)
    seen={}
    for x in range(2,80):
        f=ev(F,x);g=ev(h,x)
        if f.degree()!=F.degrees()[1] or not g:continue
        val=int(f.resultant(g))*pow(int(f[f.degree()]),-g.degree(),q)%q
        if not val:continue
        seen.setdefault(pow(val,(q-1)//2,q),(x,val))
        if len(seen)==2:
            assert set(seen)=={1,q-1}
            return (seen[1],seen[q-1])
    return None
if __name__=='__main__':
    for a,b in [(-1,512000),(-729,4096),(729,15625)]:
        for j in [0,1]:
            F,g=match(a,b,j)
            fs=F.factor()[1]
            print(a,b,j,[(f.degrees(),e)for f,e in fs],flush=True)
            if a==-1:
                for f,e in fs:
                    for h in (g,l*g):
                        certificate=norm_test(f,h)
                        assert certificate
                        print('  ',f.degrees(),certificate)

