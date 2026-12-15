"""The H3 arrangement and nonzero residue test on the blown-up plane.
Requires python-flint (tested with 0.9). Run without -O.
No numerical root approximation. All matrices are over a prime field.
"""
from math import prod,comb
from itertools import combinations
from collections import Counter
from functools import lru_cache
from flint import fmpz_mpoly_ctx, nmod_mpoly_ctx,nmod_mat

edges=[(5,6),(4,6),(3,5),(2,4),(2,3),(3,6),(4,5),(1,3),(1,4),(1,2),
       (2,6),(1,5),(2,5),(1,6),(3,4)]
def forms(v):
    u=v-1
    return [(0,0,2),(1,u,v),(1,-u,-v),(u,v,1),(u,-v,-1),
            (1,u,-v),(1,-u,v),(u,v,-1),(u,-v,1),(2,0,0),
            (v,1,u),(v,-1,u),(v,-1,-u),(v,1,-u),(0,2,0)]
def polys(x,y,z,v):
    L=[a*x+b*y+c*z for a,b,c in forms(v)]
    D=prod(L)
    P=[prod(l for l,e in zip(L,edges)if i in e)for i in range(1,7)]
    return L,D,P
def cross(a,b):
    return tuple(a[(j+1)%3]*b[(j+2)%3]-a[(j+2)%3]*b[(j+1)%3] for j in range(3))
def dot(a,b):
    return sum(i*j for i,j in zip(a,b))
def arrangement():
    R=fmpz_mpoly_ctx.get(('x','y','z','v'))
    x,y,z,v=R.gens()
    mod=v*v-v-1
    L,D,P=polys(x,y,z,v)
    assert prod(P)==D*D
    assert (sum((-1)**j*f**3 for j,f in enumerate(P))-24*(2*v-1)*D)%mod==0
    lines=forms(v)
    def reduce(a):return (a+0*v)%mod
    pts=set()
    for i,j in combinations(range(15),2):
        vec=cross(lines[i],lines[j])
        assert any(reduce(a) for a in vec)
        ids=tuple(k for k,l in enumerate(lines) if not reduce(dot(l,vec)))
        pts.add(ids)
    print('Exact quintic identity verified. Incidences',Counter(map(len,pts)),flush=True)
    base=[]
    for ids in sorted(pts):
        cnt=Counter(i for j in ids for i in edges[j])
        if len(cnt)<6:continue
        assert (len(ids),sorted(cnt.values())) in (
            (3,[1,1,1,1,1,1]),(5,[1,1,1,1,1,5]))
        base.append(ids)
        simple={j for j in ids for i in edges[j] if cnt[i]==1}
        assert len(simple)>=2
    assert len(base)==16
    return base

# Parameters are integers, independent of the reduction prime.
A=[[1,2,3,4,5,7],[0,1,-1,3,-2,4],[2,-3,1,0,4,5]]
@lru_cache(None)
def indices(d):
    return [(i,j,d-i-j)for i in range(d+1) for j in range(d-i+1)]
def constraints(d,m,p,pts):
    rows=[]
    for P in pts:
        i=next(i for i,x in enumerate(P)if x%p)
        j,k=[l for l in range(3) if l!=i]
        a,b=[P[l]*pow(P[i],-1,p)%p for l in (j,k)]
        tab=[[comb(h,r)*pow(a,h-r,p)%p if h>=r else 0 for h in range(d+1)]for r in range(m)]
        tab2=[[comb(h,r)*pow(b,h-r,p)%p if h>=r else 0 for h in range(d+1)]for r in range(m)]
        for r in range(m):
            for s in range(m-r):
                u,w=tab[r],tab2[s]
                rows.append([u[e[j]]*w[e[k]]%p for e in indices(d)])
    return nmod_mat(rows,p)
def space(d,m,p,pts,R):
    co=constraints(d,m,p,pts)
    V,n=co.nullspace()
    assert n==len(indices(d))-16*m*(m+1)//2
    rows=V.transpose().tolist()[:n]
    return [R.from_dict({e:int(u)for e,u in zip(indices(d),row)if u}) for row in rows]
def vector(f,d):
    terms=f.to_dict()
    return [int(terms.get(key,0))for key in indices(d)]
def certificate(base,p=101,v=23):
    assert (v*v-v-1)%p==0
    R=nmod_mpoly_ctx.get(('x','y','z'),p)
    x,y,z=R.gens()
    lines=forms(v)
    pts=[tuple(w%p for w in cross(lines[S[0]],lines[S[1]]))for S in base]
    assert all(any(P)for P in pts)
    assert all(any(v%p for v in cross(P,Q))for P,Q in combinations(pts,2))
    assert all([j for j,h in enumerate(lines) if dot(h,P)%p==0]==list(S)
               for S,P in zip(base,pts))
    l,D,P=polys(x,y,z,v)
    F=[4*(2*v-1)*D-(-1)**i*B**3 for i,B in enumerate(P)]
    assert not sum(F)
    G=[dot(a,F)for a in A]
    for degree,multiplicity in [(12,2),(27,5),(30,6),(42,8),(45,9)]:
        J=constraints(degree,multiplicity,p,pts)
        assert J.rank()==J.nrows()
        print('jets',degree,multiplicity,J.nrows(),J.ncols(),flush=True)
    # Degree 45. Surjectivity at 9L implies no base points.
    # Degree 42. The Cech numerator must give one extra dimension.
    for d,m in [(30,6),(27,5)]:
        W=space(d,m,p,pts,R)
        w=[vector(g*f,d+15) for f in W for g in G]
        rank=nmod_mat(w,p).rank()
        bound=len(indices(d+15))-16*(m+3)*(m+4)//2
        print('degree',d,'dim',len(W),'rank',rank,'target',bound,flush=True)
        if d==30:
            assert rank==bound
        else:
            assert rank==bound-1
    cols=[[int(i in e) for i in range(1,7)]for e in edges]
    H=0
    D3=D**3
    for i,j in combinations(range(15),2):
        coeff=int(nmod_mat([[1]*6]+A+[cols[i],cols[j]],p).det())
        H+=coeff*cross(lines[i],lines[j])[2]*(D3//(l[i]*l[j]))
    assert not H%z
    H=H//z
    assert all(sum(e)==42 for e in H.to_dict())
    h=vector(H,42)
    assert not any((constraints(42,8,p,pts)*nmod_mat(1,len(h),h,p).transpose()).entries())
    augmented=nmod_mat(w+[h],p).rank()
    print('rank with residue numerator',augmented,flush=True)
    assert augmented==bound
if __name__=='__main__':
    certificate(arrangement())
