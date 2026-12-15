"""Mirrors of regular solids and monomial candidates permuted by A5."""
import numpy as np
from itertools import product
from math import sqrt
phi=(1+sqrt(5))/2
def axes(vs):
    out=[]
    for x in vs:
        if next((r for r in x if abs(r)>0.01),1)<0: x=-x
        if not any(np.linalg.norm(x-y)<1e-7 for y in out):out.append(x)
    return np.array(out)
def polyhedron():
    A=np.array([np.roll([0,i,j*phi],h) for h,i,j in product(range(3),[1,-1],[1,-1])])
    edges=[(i,j)for i in range(12) for j in range(i+1,12)if abs(np.linalg.norm(A[i]-A[j])-2)<0.01]
    faces=[(i,j,k)for i,j in edges for k in range(j+1,12) if (i,k)in edges and (j,k)in edges]
    B=np.array([sum(A[i]for i in e)for e in faces])
    C=np.array([A[i]+A[j] for i,j in edges])
    return axes(A),axes(B),axes(C)
A,B,C=polyhedron()
def generators():
    for family in (A,B,C):
        m=np.round(abs(A@family.T),4)
        vals=sorted(set(m.flat))
        for v in vals[1:]:
            mask=(m==v).astype(int)
            k,l=mask.sum(axis=0)[0],mask.sum(axis=1)[0]
            assert k*len(family)==6*l
            z=6*mask-k
            yield family,z//np.gcd.reduce(z,axis=None)
def tofield(F,p):
    val=next(j for j in range(2,p) if (j*j-j-1)%p==0)
    def val_p(r):
        return next((i+j*val)%p for i,j in product(range(-5,6),repeat=2)if abs(r-i-j*phi)<1e-7)
    return np.array([[val_p(r) for r in row]for row in F])
def samples(p,n):
    gs=[(tofield(F,p),L)for F,L in generators()]
    rng=np.random.default_rng(412)
    ret=[]
    while len(ret)<n:
        x=rng.integers(1,p,size=3)
        if any(0 in F@x%p for F,L in gs):continue
        y=[]
        for F,L in gs:
            w=F@x%p
            y.append([int(np.prod([pow(int(b),int(k),p)for b,k in zip(w,row)],dtype=object))%p for row in L])
        ret.append(y)
    return np.array(ret)
def scan(bound,p=1009):
    n=7
    data=samples(p,n)
    keylist=list(product(range(-bound,bound+1),repeat=data.shape[1]))
    print('generators',data.shape[1],'exponents',len(keylist),flush=True)
    # A transitive equivariant choice can differ by signs when representatives of axes are changed.
    signs=np.array([(1,)+sg for sg in product([-1,1],repeat=5)])
    cache=np.empty((data.shape[1],2*bound+1,n,6),dtype=np.int64)
    for j in range(data.shape[1]):
        for k in range(-bound,bound+1):
            cache[j,k+bound]=np.array([[pow(int(w),k,p)for w in row]for row in data[:,j]])
    hits=[]
    for pos in range(0,len(keylist),10000):
        K=np.array(keylist[pos:pos+10000])
        values=np.ones((len(K),n,6),dtype=np.int64)
        for j in range(data.shape[1]):values=values*cache[j,K[:,j]+bound]%p
        u=(values[:,0]@signs.T)%p
        v=u*u%p*u%p;v=v*v%p
        ii,jj=np.nonzero((v+23887872000*np.prod(signs,axis=1))%p==0)
        for i,j in zip(ii,jj):
            if all((values[i]@signs[j])%p==u[i,j]):hits.append((K[i],signs[j]))
    print("hits",hits[:15])
if __name__=='__main__':
    for family in [A,B,C]:
        print(len(family),np.unique(np.round(abs(A[0]@family.T),4),return_counts=True))
    print([q[0] for f,q in generators()])
    scan(12)
