"""Finite field test for a Pfaffian of quadrics equivariant under 2.A5.
python pfaff.py 101 > pf101.sing
Singular -q pf101.sing
"""
from itertools import combinations,combinations_with_replacement,product,permutations
from math import comb
from flint import nmod_mat
import numpy as np
import sys
p=101
def eye(n):return np.eye(n,dtype=np.int64)
def diag(*args):
    k=sum(map(len,args))
    out=eye(k);j=0
    for A in args:
        out[j:j+len(A),j:j+len(A)]=A
        j+=len(A)
    return out
def perm(s):
    return (np.sign(s)*eye(len(s))[np.abs(s)-1].T)%p
def sym(M,n):
    D=np.zeros((n+1,n+1),dtype=np.int64)
    a,b,c,d=map(int,M.flat)
    for i in range(n+1):
        for j,k in product(range(n-i+1),range(i+1)):
            D[j+k,i]=(int(D[j+k,i])+comb(n-i,j)*comb(i,k)*a**(n-i-j)*b**(i-k)*c**j*d**k)%p
    return D
def ext(M):
    ii,jj=np.array(list(combinations(range(6),2))).T
    return (M[ii[:,None],ii]*M[jj[:,None],jj]-M[ii[:,None],jj]*M[jj[:,None],ii])%p
def sym2(M):
    ii,jj=np.array(list(combinations_with_replacement(range(6),2))).T
    D=(M[ii[:,None],ii]*M[jj[:,None],jj]+M[ii[:,None],jj]*M[jj[:,None],ii])%p
    # column vector of monomials m(gX)=D m(X)
    D[:,ii==jj]=(D[:,ii==jj]*((p+1)//2))%p
    return D
def generate():
    z=next(a for a in range(2,p) if pow(a,5,p)==1)
    tg=perm([1,3,4,5,6,2]);sg=perm([2,1,6,-4,-5,3])
    def gens(z):
        a=-pow(z-pow(z,4,p),-1,p)%p
        S=np.array([[a,1],[-1-a*a,-a]],dtype=np.int64)%p
        T=np.array([[z,0],[0,pow(z,4,p)]],dtype=np.int64)
        return S,T
    reps={}
    reps['1']=(eye(1),eye(1))
    reps['2']=gens(z)
    reps['b']=gens(z*z%p)
    reps['3']=tuple(sym(m,2) for m in reps['2'])
    reps['c']=tuple(sym(m,2) for m in reps['b'])
    reps['4']=tuple(sym(m,3) for m in reps['2'])
    reps['d']=tuple(np.kron(m,n)%p for m,n in zip(reps['2'],reps['b']))
    reps['5']=tuple(sym(m,4) for m in reps['2'])
    reps['6']=tuple(sym(m,5) for m in reps['2'])
    Ws= ['6','42','4b','222','22b','2bb','bbb','51','33','3c','cc','d11','3111','c111']
    for t,X in (('axes',(sg,tg)),('perm',(np.abs(np.where(sg>p//2,sg-p,sg)),tg))):
        for name in Ws:
            W=tuple(diag(*(reps[c][i] for c in name)) for i in [0,1])
            yield t+name,X,W
def basis(X,W):
    rows=np.vstack([(np.kron(eye(15),sym2(x).T)-np.kron(ext(w),eye(21)))%p for x,w in zip(X,W)])
    K,n=nmod_mat(rows.tolist(),p).nullspace()
    B=np.array(K.tolist(),dtype=np.int64)[:,:n].reshape(15,21,n)
    for x,w in zip(X,W):
        assert ((np.einsum('ijk,jl->ilk',B,sym2(x))-np.einsum('ij,jlk->ilk',ext(w),B))%p==0).all()
    return B
def pf(ind):
    if not ind:
        yield 1,()
        return
    for j in range(1,len(ind)):
        for sg,tu in pf(ind[1:j]+ind[j+1:]):
            yield sg*(-1)**(j+1),((ind[0],ind[j]),)+tu
def sample(B):
    n=B.shape[2]
    np.random.seed(52741)
    X=np.vstack([eye(6),np.ones((1,6),dtype='int64'),np.random.randint(0,p,(64,6))])
    L=np.array([X[:,j]*X[:,k]%p for j,k in combinations_with_replacement(range(6),2)]).T
    Y=np.einsum('ij,kjl->kil',L,B)%p
    ids=list(combinations(range(6),2))
    T=np.zeros((len(X),n,n,n),dtype=np.int64)
    for sg,tr in pf(list(range(6))):
        a,b,c=[Y[ids.index(j)] for j in tr]
        T+=sg*np.einsum('ij,ik,il->ijkl',a,b,c)
    keys=list(combinations_with_replacement(range(n),3))
    D=np.column_stack([sum(T[:,j,k,l] for j,k,l in set(permutations(mon))) for mon in keys])%p
    rhs=np.column_stack([np.sum(X**6,axis=1)%p,np.prod(X,axis=1)%p])
    return D,rhs,keys
def emit(name,B,lam):
    n=B.shape[2]
    D,rhs,keys=sample(B)
    vec=(rhs[:,0]-lam*rhs[:,1])%p
    rnk=nmod_mat(D.tolist(),p).rank()
    M,b=nmod_mat(np.column_stack([D,vec]).tolist(),p).rref()
    print('"'+name+' n='+str(n)+' rank='+str(rnk)+' plus='+str(b)+'";')
    if rnk<b:return
    print('ring r'+name+'='+str(p)+',(x(1..'+str(n)+')),dp;')
    def mon(k):
        return '*'.join('x('+str(j+1)+')' for j in k)
    def poly(row):
        return '+'.join(str(int(c))+'*'+mon(k) for c,k in zip(row,keys) if c)+'-'+str(int(row[-1]))
    print('ideal I='+',\n'.join(poly(row) for row in M.tolist()[:b])+';')
    print('ideal J=std(I); size(J);dim(J);')
    print('if (dim(J)>=0) { "HAS SOLUTION"; }')
if __name__=='__main__':
    p=int(sys.argv[1])
    assert (p-1)%20==0 and p<1000
    lam=24*next(x for x in range(p) if (x*x+5)%p==0)%p
    for name,X,W in generate():
        emit(name,basis(X,W),lam)
    print('quit;')
