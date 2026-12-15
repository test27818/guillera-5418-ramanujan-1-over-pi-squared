"""Generate coefficient ideals for elliptic flex-unit correspondences, special fiber test."""
from units_E import *
from flint import nmod_mat
import sys
def points(P,q):
    roots={i*i%P:i for i in range(0,P//2+1)}
    for a in range(1,P):
        d=((1-a)**2-4*q*pow(a,-1,P))%P
        if d not in roots:continue
        for s in (1,-1)if d else (1,):
            yield a,(1-a+s*roots[d])*pow(2,-1,P)%P
def choose(uv,p,q):
    m=0;ret=[]
    for a in uv:
        r=nmod_mat([*ret,a],p).rank()
        if r>m:ret.append(a);m=r
        if m==q:break
    return ret
def write_one(mat,D,pp,q,pts,idx):
    d=sum(D)
    assert len(pts)>sum(-min(c)for c in zip(*mat))
    def mono(t):
        i,j=t
        return [pow(u,i,pp)*pow(v,j,pp)%pp for u,v in pts]
    H=choose([mono(t) for t in H0(D)],pp,d)
    assert len(H)==d
    prods=list(combinations_with_replacement(range(d),2))
    xy=[[a*b*(2 if i!=j else 1)%pp for a,b in zip(H[i],H[j])] for i,j in prods]
    U=[mono(powers(v))for v in mat]
    # h^2=1+A*m1+B*m2+C*m3
    tab=[*U,[1]*len(pts),*[[-k%pp for k in c]for c in xy]]
    A,rank=nmod_mat(tab,pp).transpose().rref()
    keys=['aa','bb','cc','1']+['x(%d)*x(%d)'%(i+1,j+1)for i,j in prods]
    eq=['+'.join(str(int(c))+'*'+k for k,c in zip(keys,w)if c) for w in A.tolist()[:rank]]
    eq.append('aa*bb*cc-'+str(pow(373248000*q,-1,pp)))
    label=f'{d}_{idx}'
    print(f'ring r{label}={pp},(x(1..{d}),aa,bb,cc),dp;')
    print('ideal I='+',\n'.join(eq)+';')
    print('ideal J=std(I); if (dim(J)>=0) {"HIT '+label+'"; dim(J);};')
    print(f'kill r{label};')
def main(M,Dmax,P,q):
    pts=list(points(P,q))[:max(2*Dmax+5,45)]
    assert q* (1-27*q)%P
    print('option(redSB);')
    for i,(mat,D) in enumerate(cases(M)):
        if not (0<sum(D)<=Dmax):continue
        print('"case '+str(i)+'";')
        write_one(mat,D,P,q,pts,i)
    print("quit;")
if __name__=='__main__':main(*map(int,sys.argv[1:]))

