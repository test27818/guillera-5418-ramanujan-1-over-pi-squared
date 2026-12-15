"""Filter arbitrary configurations of 5 distinct pole lines."""
from itertools import combinations
from collections import Counter
from math import prod
from pathlib import Path
def mats():
 for line in Path('planes5.dat').read_text().split():
    yield tuple(tuple(map(int,line[j:j+5])) for j in range(0,30,5))
singles=list(combinations(range(5),3))
dual=[(k,*a,*[i for i in range(5) if i!=k and i not in a]) for k in range(5) for a in combinations([i for i in range(5) if i!=k],2) if min(i for i in range(5) if i!=k) in a]
def allowed(rs,groups):
 # On each pole line, in the residue relation, the minimal order
 # at each intersection on that line must occur at least twice.
 for i in range(5):
    v=[a for a in rs if a[i]==0]
    pairs=[set(g)-{i} for g in groups if i in g]
    pairs.extend([{k} for k in range(5) if k!=i and not any(k in b for b in pairs)])
    for js in pairs:
        a=[sum(row[j] for j in js) for row in v]
        if a.count(min(a))==1:return False
 return True

def supported():
 for rs in mats():
    if allowed(rs,[]):yield 0,rs
    for g in singles:
        if allowed(rs,[g]):
            key=g+tuple(i for i in range(5) if i not in g)
            yield 1,tuple(tuple(r[i]for i in key)for r in rs)
    for k,i,j,u,v in dual:
        if allowed(rs,[(k,i,j),(k,u,v)]):
            yield 2,tuple(tuple(r[a] for a in (k,i,j,u,v)) for r in rs)
if __name__=='__main__':
 out=list(supported())
 print('pass line tests',Counter(t for t,r in out))
 print('general position', [r for t,r in out if t==0][:5])
