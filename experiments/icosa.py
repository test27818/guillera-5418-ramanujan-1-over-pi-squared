"""Test icosahedral triplets of cubic forms in six signed permutation variables."""
import sympy as s
from itertools import combinations_with_replacement,permutations,product
from collections import Counter
from math import prod
inds=range(6)
keys=list(combinations_with_replacement(inds,3))
def cyc(g,h):
    return tuple((1 if x>0 else -1)*g[abs(x)-1] for x in h)
def close(*gs):
    one=tuple(i+1 for i in inds)
    G={one}
    q=[one]
    for h in q:
        for a in gs:
            u=cyc(a,h)
            if u not in G: G.add(u);q.append(u)
    return sorted(G)
def action(g,I):
    return tuple(sorted(abs(g[i])-1 for i in I)),prod(1 if g[i]>0 else -1 for i in I)
def conf():
    chi=lambda a:[0,1,-1,-1,1][a%5]
    K=s.Matrix(6,6,lambda i,j:int(i!=j) if min(i,j)==0 else chi(i-j))
    T=(1,3,4,5,6,2)
    S=(2,1,6,-4,-5,3)
    # inversion -1/x on F5 sends 1 <->4; 2->2,3->3
    G=close(T,S)
    assert len(G)==60 and K*K==5*s.eye(6)
    for g in G:
        for i,j in product(inds,inds):
            assert K[i,j]==K[abs(g[i])-1,abs(g[j])-1]*s.sign(g[i]*g[j])
    return G,K
def basis(G):
 H=[g for g in G if abs(g[0])==1]
 cosets=[next(g for g in G if abs(g[0])==j+1) for j in inds]
 out=[]
 done=set()
 for k in keys:
    if k in done:continue
    w=Counter()
    for g in H:
        I,sign=action(g,k)
        w[I]+=sign*g[0]
        done.add(I)
    if not w[k]:continue
    f=[{action(g,I)[0]:int(action(g,I)[1]*(a//w[k])*s.sign(g[0])) for I,a in w.items()} for g in cosets]
    out.append(f)
 return out
def project(fs,K):
 # Encode a + sqrt(5)*b as pairs of rationals
 def gram(f,g):
    a=Counter();b=Counter()
    for i,j in product(inds,inds):
        q=5*int(i==j);r=int(K[i,j])
        for u,m in f[i].items():
            for v,n in g[j].items():
                w=tuple(sorted(u+v))
                a[w]+=q*m*n;b[w]+=r*m*n
    return a,b
 polys=list(combinations_with_replacement(inds,6))
 gm={(i,j):gram(fs[i],fs[j]) for i in range(len(fs)) for j in range(i,len(fs))}
 mat=s.Matrix([[(a[w]+45*b[w])%101 for w in polys]for a,b in gm.values()])
 from flint import nmod_mat
 n=nmod_mat(mat.rows,mat.cols,list(map(int,mat)),101)
 print('base',len(fs),'gm',n.rank())
 assert (45*45-5)%101==0
 a=list(gm.keys())
 use=set()
 for i in range(len(fs)):
    jj=sorted(use|{i})
    wmat=mat[[j for j,k in enumerate(a) if set(k)<=set(jj)],:]
    rank=nmod_mat(wmat.rows,wmat.cols,list(map(int,wmat)),101).rank()
    if rank>len(use)*(len(use)+1)//2:
        use.add(i)
    if len(use)==5:break
 print('use',use)
 pairs=list(combinations_with_replacement(sorted(use),2))
 target=[tuple([i]*6)for i in inds]
 for i in (1,2):
    wmat=mat[[a.index(k)for k in pairs],:].tolist()+[[int(w in target) for w in polys],[int(w==tuple(inds)) for w in polys]][:i]
    mm=nmod_mat(len(wmat),len(polys),[int(q) for row in wmat for q in row],101)
    print("rank plus",i,mm.rank())
 # Rank over Q(sqrt(5)) by restriction of scalars to Q.
 from flint import fmpz_mat
 def row(a,b):
    u=[a[w] for w in polys]
    v=[b[w] for w in polys]
    return [u+v,[5*j for j in v]+u]
 def exact(gs):
    return fmpz_mat([v for a,b in gs for v in row(a,b)]).rank()//2
 gg=list(gm.values())
 rg=exact(gg)
 gg.extend([(Counter(target),Counter()),(Counter({tuple(inds):1}),Counter())])
 rt=exact(gg)
 print('exact ranks over Q(sqrt(5)):',rg,rt)
 assert rt==rg+2
 return gm,pairs
if __name__=='__main__':
 G,K=conf()
 print(K)
 fs=basis(G)
 project(fs,K)
