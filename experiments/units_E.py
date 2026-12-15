"""Look for surfaces over E_s by prescribing three units at the flexes."""
from itertools import product,permutations,combinations,combinations_with_replacement
from collections import Counter
from functools import lru_cache
def cases(M):
    vectors=sorted((a,b,-a-b) for a in range(-M,2*M+1)for b in range(-M,2*M+1)
             if -a-b>=-M and (a-b)%3==0 and (a or b))
    S=set(vectors)
    for x,y in combinations(vectors,2):
        z=tuple(-a-b for a,b in zip(x,y))
        if z not in S or z<=y:continue
        if x[0]*y[1]==x[1]*y[0]:continue
        mat=(x,y,z)
        if min(tuple(sorted(perm)) for perm in (list(zip(*cols)) for cols in permutations(zip(*mat))))<mat:continue
        ok=True
        po=[]
        for col in zip(*mat):
            m=-min(col)
            if m%2 and col.count(-m)==1:ok=False;break
            po.append(m//2)
        if ok:yield mat,tuple(po)
def powers(v):
    return (2*v[0]+v[1])//3,(v[0]+2*v[1])//3
def H0(D):
    d=sum(D)
    return [powers((a,b,-a-b))for a in range(-D[0],d+1)for b in range(-D[1],d+1)
              if a+b<=D[2] and (a-b)%3==0]
if __name__=='__main__':
    for m in [6,9,12,15,18]:
        ll=list(cases(m))
        print(m,len(ll),sorted(Counter(sum(D) for mat,D in ll).items())[:15])
