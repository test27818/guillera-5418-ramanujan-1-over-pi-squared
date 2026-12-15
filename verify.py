"""Rigorous finite enclosures for the Guillera-5418 reduction. Python 3.9+, stdlib.
Run python verify.py. Nothing is inferred from a floating-point zero.
"""
from math import isqrt, factorial
from fractions import Fraction as Q

DIGITS = 600
PREC = DIGITS + 75
SCALE = 10**PREC
N = (DIGITS + 30)//5 + 1
R = 512000
Z = Q(-1, R)
A, B, C = 5418, 693, 29


def ceildiv(a, b):
    return -((-a)//b)


class I:
    """Closed real interval with integer endpoints scaled by SCALE."""
    __slots__ = ("l", "u")
    def __init__(self, l, u):
        assert l <= u
        self.l, self.u = l, u

    def __neg__(self):
        return I(-self.u, -self.l)

    def __add__(self, b):
        b = box(b)
        return I(self.l+b.l, self.u+b.u)
    __radd__ = __add__

    def __sub__(self, b):
        return self + (-box(b))

    def __rsub__(self, b):
        return box(b) + (-self)

    def __mul__(self, b):
        if isinstance(b, int):
            return I(min(b*self.l,b*self.u), max(b*self.l,b*self.u))
        b = box(b)
        p = (self.l*b.l,self.l*b.u,self.u*b.l,self.u*b.u)
        return I(min(p)//SCALE,ceildiv(max(p),SCALE))
    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int) and b>0:
            return I(self.l//b,ceildiv(self.u,b))
        b = box(b)
        assert b.l*b.u>0
        return self*I(SCALE**2//b.u,ceildiv(SCALE**2,b.l))

    def __rtruediv__(self, b):
        return box(b)/self

    def __pow__(self, n):
        assert n>=0
        a=box(1)
        for _ in range(n):
            a=a*self
        return a

    def tiny(self):
        return max(abs(self.l),abs(self.u))*10**DIGITS < SCALE

    def head(self, n=45):
        m=self.l*10**n//SCALE
        assert m==self.u*10**n//SCALE
        return f"{m//10**n}.{m%10**n:0{n}d}"


def box(n):
    if isinstance(n,I): return n
    if isinstance(n,int): return I(n*SCALE,n*SCALE)
    return I(n.numerator*SCALE//n.denominator,ceildiv(n.numerator*SCALE,n.denominator))


def symerr(n):
    return I(-n,n)


def odd_series(d, sign):
    # Sum sign^j/(d^(2j+1)*(2j+1)). Remaining absolute tail <= 2/d^(2j+1).
    s,k,p,sgn=box(0),1,d,1
    while p < 2*SCALE:
        s += box(sgn)/(k*p)
        p *= d*d
        k += 2
        sgn *= sign
    return s + symerr(1)


def zeta3():
    # Euler's transform of eta(3). Its kth summand is
    # (H_k^2+H_k^(2))/(2*k*2^k) <= k/2^k, k>=1.
    h,j,s=box(0),box(0),box(0)
    k=0
    while (k+2)*SCALE > 2**k:
        k += 1
        h += box(1)/k
        j += box(1)/(k*k)
        s += (h*h+j)/(k*2**(k+1))
    return (s+I(0,1))*4/3


def mul(a,b):
    return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(5)]


def add(a,b):
    return [x+y for x,y in zip(a,b)]


def scale(a,b):
    return [v*b for v in a]


def exponent(log):
    a=[box(1)]
    for k in range(1,5):
        a.append(sum(j*log[j]*a[k-j] for j in range(1,k+1))/k)
    return a


def sums():
    # u_l = sum (-1/R)^n (n+x)^l prod_j (x+j/6)_n/(x+1)_n^5.
    # Each entry of the list stores five Taylor coefficients, through x^4.
    zero=box(0)
    term=[box(1),zero,zero,zero,zero]
    u=[[zero]*5 for _ in range(5)]
    for n in range(N):
        piece=term
        for k in range(5):
            u[k]=add(u[k],piece)
            piece=add(scale(piece,n),[zero]+piece[:4])
        for j in range(1,6):
            # Divide (n+j/6+x)*term by (n+1+x) recursively.
            q=[]
            for k in range(5):
                v=term[k]*(6*n+j)/6
                if k: v+=term[k-1]-q[k-1]
                q.append(v/(n+1))
            term=q
        term=[-v/R for v in term]
    # Cauchy on |x|=1/12; each Pochhammer ratio is at most 1 there.
    # Successive majorants have ratio <= 16/R.
    err=symerr(ceildiv(2*(N+1)**4*12**4*SCALE,R**N))
    return [[v+err for v in row] for row in u]


def bil(a,b):
    return sum((-1)**j*a[j]*b[4-j] for j in range(5))


def dot(a,b):
    return sum(i*j for i,j in zip(a,b))


def det(mat):
    if len(mat)==1: return mat[0][0]
    return sum((-1)**k*v*det([row[:k]+row[k+1:] for row in mat[1:]])
               for k,v in enumerate(mat[0]))


def main():
    pi=16*odd_series(5,-1)-4*odd_series(239,-1)
    logden=2*(30*odd_series(3,1)+6*odd_series(5,1)+3*odd_series(9,1))
    root=isqrt(5*SCALE**2)
    sqrt5=I(root,root+1)
    t=pi*pi
    log=[box(0),-logden,t*5/2,-70*zeta3(),(t*t)*43/12]
    prefactor=exponent(log)
    u=sums()
    p=add(add(scale(u[2],A),scale(u[1],B)),scale(u[0],C))
    s=p[0]
    assert s.l>0
    assert (s-128*sqrt5/t).tiny()
    assert (bil(p,p)-Q(A*A,1)/(1-Z)).tiny()
    print("S =",s.head()+"...")
    print("Absolute difference from 128 sqrt(5)/pi^2 < 10^(-%d)"%DIGITS)
    print("No exact equality is assumed in these interval computations.")
    expected=[box(1),box(0),-t*15/2,box(0),t*t*887/8]
    assert all((v/s-ref).tiny() for v,ref in zip(mul(p,prefactor),expected))

    # The real shifted solution uses log(-z). On the upper path add i*pi*x.
    def periods(a):
        y=mul(a,prefactor)
        L=[box(2),0,-15/(8*t),0,3/(8*t*t)]
        def cycle(w):
            real=mul(y,[1,0,-(w*w)*t/2,0,(w**4)*t*t/24])
            imag=mul(y,[0,w*pi,0,-(w**3)*pi*t/6,0])
            return dot(L,real),dot(L,imag)
        return [(y[0],box(0))]+[cycle(w) for w in (-3,-1,1,3)]

    v=[1,80,60,60,80]
    b=[315,7,-3,-3,7]
    for j,((re,im),q) in enumerate(zip(periods(p),v)):
        dx,dy=re/s-q,im/s
        assert dx.tiny() and dy.tiny()
        assert (dx*dx+dy*dy).u * 10**DIGITS < SCALE
        assert 2*max(abs(dx.l),abs(dx.u),abs(dy.l),abs(dy.u))*10**DIGITS<SCALE
    print("Both complex period ratios within 10^(-%d) of 60, 80"%DIGITS)
    h=[dot(b,[re for re,im in periods(a)]) for a in u]
    r3=Z/(2*(1-Z))-Q(B,A)
    r4=Q(C,A)+Z/(1-Z)*(Q(3,2)*r3+Q(31,36))
    assert h[0].tiny() and h[1].tiny() and h[2].l>0
    assert h[2].u < 6*SCALE
    assert (h[3]/h[2]-r3).tiny() and (h[4]/h[2]-r4).tiny()
    print("Predicted jets checked to absolute error < 10^(-%d)"%DIGITS)
    # Exact rational checks for the Gram matrix and the normalization.
    ell=lambda k: (k**4+15*k**2+8)//4
    G=[[0,1,1,1,1]]+[[1]+[ell(i-j) for j in range(4)] for i in range(4)]
    assert det(G)==216
    assert [dot(row,b) for row in G]==[8*m for m in v]
    assert dot(b,v)==1075
    assert Q(3*A*A,8)/(1-Z)/Q(1075,8)==128**2*5
    assert (r3,r4)==(Q(-1523,11907),Q(1011571,189035532))
    # Real linear system on candidate cycle coefficients.
    mat=[G[0]]
    for a in u[:2]:
        mat.extend([list(w) for w in zip(*periods(a))])
    detbox=det(mat)
    assert detbox.l>SCALE//1000 or detbox.u<-(SCALE//1000)
    assert max(max(abs(box(x).l),abs(box(x).u)) for row in mat for x in row)<1000*SCALE
    for row in mat[1:]:
        assert dot(row,b).tiny()
    print("Real period matrix: |det| > 1/1000 and all entries have modulus < 1000.")
    # Integer bounds used for the geometric implication, not for existence.
    L=6**4*factorial(11)*(6*(1+R))**9
    assert L<10**70
    assert 216*16*36**2 < 10**7
    assert 5*24*10**15*10**7 < 10**600
    assert (L*5*6*16*36**2)**2 < 10**152
    assert 189035532*10**160 < 10**600
    print("Degree and denominator estimates verified.")
    print("Exact constants verified. Truncation index",N)


if __name__=="__main__":
    main()
