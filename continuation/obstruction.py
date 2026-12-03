"""Min--max lower certificates for the true weighted operator on mean-zero tests."""
import os,sys,subprocess,tempfile
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,null_space
from scipy.special import erf
from mpmath import mp,iv
from spectral import c,read_blocks,transform
mp.dps=65;iv.dps=50
def integrated_mass(x):
    # Integral of 2 exp(-s^2) from 0 to x, for x <= 6. Integrate the Taylor
    # series to degree 500. Beyond term 500 its absolute terms decrease.
    v=iv.mpf(int(x))/16
    term=2*v; total=term
    for k in range(1,501):
        term=term*(-v*v)*(2*k-1)/(k*(2*k+1));total+=term
    rem=abs(term)*v*v/501
    return c.Box(c.down(float((total-rem).a)),c.up(float((total+rem).b)))
def exact_centered(mat,v,m):
    n=len(m.lo)
    M=transform(mat,np.column_stack([v,np.ones(n)]))
    def at(ij):return M.sliced(ij)
    # m*v is signed, with exact denominator sum m.
    prod=c.Box(v)*m.sliced((slice(None),None))
    err=1e-11*np.maximum(abs(prod.lo),abs(prod.hi)).sum(axis=0)+1e-290
    center=c.Box(c.down(prod.lo.sum(axis=0)-err),c.up(prod.hi.sum(axis=0)+err))
    ml=c.down(m.lo.sum()*(1-1e-11));mh=c.up(m.hi.sum()*(1+1e-11))
    center=center*c.Box(c.down(1/mh),c.up(1/ml))
    return at((slice(None,-1),slice(None,-1)))-center.sliced((slice(None),None))*at((-1,slice(None,-1)))-at((slice(None,-1),-1)).sliced((slice(None),None))*center+center.sliced((slice(None),None))*center*at((-1,-1))
def eig_lower(path):
    _,K,g=read_blocks(path);n=len(g.lo)
    masses=[integrated_mass(i) for i in range(n+1)]
    w=c.Box(np.array([x.lo for x in masses]),np.array([x.hi for x in masses]))
    mass=w.sliced(slice(1,None))-w.sliced(slice(None,-1))
    diag=(g.lo+g.hi)/2
    Z=null_space((((mass.lo+mass.hi)/2)/np.sqrt(diag))[None,:])/np.sqrt(diag)[:,None]
    A=Z.T@((K.lo+K.hi)/2)@Z
    def signed(sign):
        _,V=eigh(sign*(A+A.T)/2,subset_by_index=[n-1-8,n-2])
        v=Z@V[:,::-1]
        R=exact_centered(K*sign,v,mass)
        G=exact_centered(c.Box(np.diag(g.lo),np.diag(g.hi)),v,mass)
        out=[]
        for j in range(1,9):
            L=0.;H=3.
            for _ in range(40):
                mid=(L+H)/2
                T=R-G*mid
                off=np.maximum(abs(T.lo[:j,:j]),abs(T.hi[:j,:j])).copy()
                np.fill_diagonal(off,0)
                if np.all(T.lo.diagonal()[:j]>c.up(off.sum(axis=1)*(1+1e-11)+1e-290)): L=mid
                else:H=mid
            out.append(L)
        return out
    return signed(1),signed(-1)
if __name__=='__main__':
    args=sys.argv[1:]
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'block'; subprocess.check_output([os.getenv('RADIAL','/tmp/ssc-radial'),*args,str(p)])
        e,f=eig_lower(p);print(*args,'e1 lower',e[0],'HS2 lower',c.down(sum(x*x for x in e+f)*(1-1e-12)), 'positive',e,'negative',f,flush=True)
