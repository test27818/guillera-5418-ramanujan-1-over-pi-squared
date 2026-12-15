"""Additional consistency check of the residue against the Jacobian of G.
Not used by the proof. Run from the parent directory with python -B.
"""
from pathlib import Path
src=Path('certificate.py').read_text(encoding='utf8').split('if __name__')[0]
extra="""
    from itertools import permutations
    jac=0
    for rho in permutations(range(3)):
        sign=(-1)**sum(rho[i]>rho[j] for i in range(3)for j in range(i+1,3))
        jac+=sign*prod(G[i].derivative(rho[i])for i in range(3))
    jac=jac*pow(15,-1,p)
    # Use a relation of the two columns h and J modulo span(w)
    cw=w+[vector(jac,42),h]
    ker,count=nmod_mat(cw,p).transpose().nullspace()
    col=next(j for j in range(count)if ker[len(w)+1,j])
    ratio=-int(ker[len(w),col])*pow(int(ker[len(w)+1,col]),-1,p)%p
    d=ratio*2880*63*1296*pow(800,-1,p)%p
    print('Jacobian comparison',p,v,ratio,d,flush=True)
"""
exec(src+extra)
bb=arrangement()
for p in (101,109,191):
    v=next(a for a in range(2,p)if (a*a-a-1)%p==0)
    certificate(bb,p,v)
