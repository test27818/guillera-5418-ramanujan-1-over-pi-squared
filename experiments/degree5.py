"""Exploratory norm filter on reduced degree-five patterns, not a completeness proof."""
from search import patterns,TARGET,Counter,P
from flint import fmpz_mpoly_ctx, fmpz
from functools import lru_cache
R=fmpz_mpoly_ctx.get(('x','y'))
x,y=R.gens()
zero=x*0
one=zero+1
@lru_cache(None)
def form(row):
    m=sum(row)
    a=[one]
    for p,n in zip((zero,one,None,x,y),row):
        if p is None: continue
        for _ in range(n):
            a=[b-p*c for b,c in zip([zero]+a,a+[zero])]
    return a+[zero]*(m+1-len(a))
def minors5(rows):
    mat = [form(r)[:] for r in (*rows,(1,)*5)]
    @lru_cache(None)
    def minor(inds,j):
        if len(inds)==0:return one
        return sum(((-1)**i * mat[k][j] * minor(inds[:i]+inds[i+1:],j+1)
                    for i,k in enumerate(inds) if mat[k][j]),zero)
    for j in reversed(range(6)):
        ind=tuple(range(6))
        if j==5:
            det=minor(ind,0)
            yield det
            if not det:return
        cc=[(-1)**i*minor(ind[:i]+ind[i+1:],1) for i in ind]
        yield cc[:5]+[-cc[5]]
        for a in mat:
            a.insert(0,a.pop())
        minor.cache_clear()
def spec(a,d,u):
    ret=[0]*(int(a.degrees()[d])+1)
    for pair,v in a.terms():
        ret[pair[d]]+=v*u**pair[1-d]
    return P(ret)
def test(c,h,mults):
    d=int(h.degrees()[1]>0)
    prev=[None]*len(mults)
    counts=[0]*len(mults)
    for u in (2,-1,3,-2,4,5,-5,7,8,9,11,13,17,19,23,29,31,37):
        hh=spec(h,d,u)
        if hh.degree()!=h.degrees()[d]:continue
        a,b,cc,dd,e,r=[spec(v,d,u) for v in c]
        f=a*b*cc*dd*e**2
        g=r**6
        def norm(v): return hh.resultant(v)*hh[hh.degree()]**(36-v.degree()) if v else fmpz(0)
        nf=norm(f)
        if not nf:continue
        for i,n in enumerate(mults):
            if prev[i]==0:continue
            val=nf*norm(f*n-g)
            if val:
                counts[i]+=1
                if prev[i] is None:prev[i]=val
                elif not (val*prev[i]).is_square():prev[i]=0
        if not any(a!=0 for a in prev):break
    return [(n,k) for n,k,p in zip(mults,counts,prev) if p!=0]
def main():
    stats=Counter()
    for rows in patterns(5):
        stats["pattern"]+=1
        gen=minors5(rows)
        det=next(gen)
        if not det:
            stats['singular']+=1
            continue
        comps=[h for h,k in det.factor()[1] if all(h!=t and h!=-t for t in [x,y,x-y,x-1,y-1])]
        if not comps: continue
        for c in gen:
            for h in comps[:]:
                if not any(q%h for q in c): continue
                comps.remove(h)
                if not all(q%h for q in c):stats["vanish"]+=1;continue
                stats['components']+=1
                rem=test(c,h,[TARGET])
                if rem:
                    stats['first pass']+=1
                    h2=h.compose(x+3*y,y)
                    if test([v.compose(x+3*y,y) for v in c],h2,[TARGET]):
                        a,b,d,e,f,r=c
                        num=a*b*d*e*f**2
                        den=r**6
                        def diff(v):
                            return h.derivative('x')*v.derivative('y')-h.derivative('y')*v.derivative('x')
                        if (diff(num)*den-num*diff(den))%h:
                            stats['candidates']+=1
                            print('candidate',rows,h,flush=True)
                        else:
                            stats['constant']+=1
                            print('constant parameter',h,flush=True)
            if not comps:break
        stats["rankdrop"]+=len(comps)
    print(stats)
if __name__=='__main__':main()
