"""Exact positive test of the sextic residue criterion at the sibling z=(3/5)^6."""
from flint import fmpz_mat
from math import prod
from itertools import permutations
from matrices6 import a,b,c

def mon(d):
    return [(i,j,d-i-j,0) for i in range(d+1) for j in range(d-i+1)]
def sign(s):
    return (-1)**sum(i>j for h,i in enumerate(s)for j in s[h+1:])
def det3(M):
    return sum(sign(s)*prod(M[i][x]for i,x in enumerate(s)) for s in permutations(range(3)))
def residue(m,g):
    basis=mon(12)
    def row(A):
        dic=A.to_dict()
        return [dic.get(i,0) for i in basis]
    pols=[a**i*b**j*c**k for i,j,k,_ in mon(7)]
    mat=[row(q*f)for f in g for q in pols]
    ker,n=fmpz_mat(mat).nullspace()
    if n!=1:return 'singular',n
    w=[int(ker[i,0])for i in range(len(basis))]
    def value(H):return int(sum(x*y for x,y in zip(w,row(H))))
    det=det3([[p.derivative(i)for i in range(3)]for p in g])
    from fractions import Fraction
    return fmpz_mat(mat).rank(),fmpz_mat(mat+[row(m**2)]).rank(),Fraction(125*value(m**2), value(det))
if __name__=='__main__':
    u=[c,a+b,b,a+c,a,b-c]
    M=prod(u)
    assert sum((u[i]**5*u[i+1]+u[i]*u[i+1]**5)*(1 if i!=2 else -1)for i in [0,2,4])==10*M
    g=[(5*u[i+1]**4*u[i]+u[i]**5)*(1 if i!=2 else -1)-10*(M//u[i+1]) for i in [0,2,4]]
    print(residue(M,g))
