"""The exceptional contact branches of X(w) quadratic."""
from bisection import *
def ij(A,B,C,D,E):
    return (12*A*E-3*B*D+C*C,72*A*C*E+9*B*C*D-27*A*D*D-27*B*B*E-2*C**3)
def sym():
    # Multiply the branch quartic by 16*(d+3k)^2.
    L=1-4*d
    h=d+3*k
    a=h**2
    b=(-2*L*h+4*(6*d*k+14*k**2))*h
    c=(L**2+16*(4*d*k+9*k*k))*h**2-4*h*(6*d*k+14*k*k)*L
    i,j=ij(a,0,b,0,c)
    for dual in [0,1]:
        f,g=target(i,j,m,-1,512000,dual)
        print('symmetric',dual)
        for u,e in f.factor()[1]:
            print(u.degrees(),e,norm_test(u,g))
            if min(u.degrees())==0:print(u)
def quadruple():
    cond=16*d**3-8*d*d*k-8*d*d-240*d*k*k-31*d*k-324*k**3-30*k*k
    # H=-1+T+c*T**2, D=d+(d+3*k)*T-(d+3*k)**2/(1-4*d)*T**2
    # [T^2] = -3*k^2+4*k*(d+3*k+(d+3*k)^2/l)+4*k*(d+3*k)*c
    den=4*(d+3*k)*l
    num=3*k*l-4*(d+3*k)*l-4*(d+3*k)**2
    def mul(x,y):
        v=[0]*(len(x)+len(y)-1)
        for i,a in enumerate(x):
            for j,b in enumerate(y):v[i+j]+=a*b
        return v
    H=[-den,den,num]
    D=[l*d,(d+3*k)*l,-(d+3*k)**2]
    Q=mul(H,D);Q[0]+=(d+2*k)*den*l
    C=mul(Q,Q)
    C=[v*den for v in C]
    for i,a in enumerate(mul(H,mul(H,H))):C[i]+=4*k*k*l*l*a
    assert not any(C[:3]) and C[3]%cond==0
    i,j=ij(*C[4:][::-1])
    print('quadruple',cond.factor())
    for dual in [0,1]:
        f,g=target(i,j,m,-1,512000,dual)
        print('common factor',cond.gcd(f))
if __name__=='__main__':
    sym()
    quadruple()
