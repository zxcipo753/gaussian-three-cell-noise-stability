"""Directed lower bounds on Ritz eigenvalues, to remove secondary modes from an HS bound."""
import numpy as np
from scipy.linalg import eigh
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'half'))
import certify as c

def read_blocks(path):
    n=96;a=np.fromfile(path).reshape(-1,2)
    def box(t):return c.Box(t[...,0],t[...,1])
    return box(a[:n*n].reshape(n,n,2)),box(a[n*n:2*n*n].reshape(n,n,2)),box(a[2*n*n:])

def transform(mat, cols):
    # Enclose V^T A V. Bound the errors of both length-n dot products.
    m=(mat.lo+mat.hi)/2
    err=np.maximum(c.up(m-mat.lo),c.up(mat.hi-m))
    vabs=np.abs(cols); obs=cols.T@m@cols
    eps=1e-11
    spread=(vabs.T@err@vabs+eps*(vabs.T@np.abs(m)@vabs))*(1+eps)+1e-290
    return c.Box(c.down(obs-spread),c.up(obs+spread))

def bounds_eigen(mat,nkeep=8):
    m=(mat.lo+mat.hi)/2
    _,v=eigh((m+m.T)/2,subset_by_index=[len(m)-nkeep,len(m)-1])
    v=v[:,::-1].copy()
    gram=transform(c.Box(np.eye(len(m))),v)
    comp=transform(mat,v)
    res=[]
    for j in range(1,nkeep+1):
        def gersh(a,upper):
            l,h=a.lo[:j,:j],a.hi[:j,:j]
            rad=np.maximum(abs(l),abs(h)).copy();np.fill_diagonal(rad,0)
            rad=c.up(rad.sum(axis=1)*(1+1e-12)+1e-290)
            return max(c.up(h.diagonal()+rad)) if upper else min(c.down(l.diagonal()-rad))
        val=gersh(comp,False)
        res.append(max(0,c.down(val/gersh(gram,True))))
    return np.array(res)

def operator_upper(path,h):
    m,_,_=read_blocks(path)
    lower=bounds_eigen(m)
    # Min-max and the HS identity for compact self-adjoint operators.
    neg=bounds_eigen(c.Box(-m.hi,-m.lo))
    sub=c.down((sum(c.down(lower[1:]**2))+sum(c.down(neg**2)))*(1-1e-12))
    return c.up(np.sqrt(c.up(h-sub)))
