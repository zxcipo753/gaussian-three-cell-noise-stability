"""Exploratory optimization of finite-amplitude exactly balanced shell profiles.
The independent certificate in certify.py covers every measurable profile.
"""
import numpy as np
from scipy.special import ive,i0e,roots_legendre
from scipy.optimize import minimize

def matrices(nshell,nnode=36,M=48):
    # quantile shells, integrate in x=r/sqrt(2)
    edges=np.sqrt(-np.log1p(-np.arange(nshell)/nshell));edges=np.r_[edges,8.]
    z,w=roots_legendre(nnode)
    x=(np.diff(edges)[:,None]*(z+1)/2+edges[:-1,None]).ravel()
    mw=(np.diff(edges)[:,None]*w/2).ravel()*2*x*np.exp(-x*x)
    a=(4/3)*np.outer(x,x); r0=np.outer(mw,mw)*np.exp(a-(x[:,None]**2+x*x)/3)/.75
    return np.array([(r0*ive(m,a)).reshape(nshell,nnode,nshell,nnode).sum(axis=(1,3)) for m in range(M+1)])
def fg(p,H):
    n=len(p); m=np.arange(1,len(H))
    s=np.sin(np.pi*m[:,None,None]*p[None,:,:])/(np.pi*m[:,None,None])
    hs=np.einsum('mij,mjc->mic',H[1:],s)
    val=np.sum(p*(H[0]@p))+2*np.sum(s*hs)
    grad=2*H[0]@p+4*np.sum(np.cos(np.pi*m[:,None,None]*p)*hs,axis=0)
    return val,grad
if __name__=='__main__':
 for ns in [6,12]:
    H=matrices(ns); ref=fg(np.full((ns,3),1/3),H)[0];print('ref',ns,ref,flush=True)
    from scipy.optimize import LinearConstraint, Bounds
    cons=np.vstack([np.repeat(np.eye(ns),3,axis=1),np.tile(np.eye(3)[:2],ns)])
    b=np.r_[np.ones(ns),np.repeat(ns/3,2)]
    R=np.random.default_rng(372)
    for seed in range(12):
        p=np.eye(3)[R.permutation(np.repeat(np.arange(3),ns//3))]
        if seed==0:p=np.eye(3)[np.repeat(np.arange(3),ns//3)]
        def obj(u):
            q,g=fg(u.reshape(ns,3),H)
            return -q,-g.ravel()
        res=minimize(obj,p.ravel(),jac=True,bounds=Bounds(0,1),constraints=[LinearConstraint(cons,b,b)],method='SLSQP',options={'ftol':1e-13,'maxiter':250})
        print(seed,fg(p,H)[0]-ref,-res.fun-ref,np.max(abs(res.x-1/3)),res.success,flush=True)
