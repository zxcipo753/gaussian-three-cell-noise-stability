"""Finite-amplitude three-point tests. Physical radius, scaled Bessel Fourier kernels."""
import numpy as np
from scipy.special import roots_legendre, erfc, ive
from scipy.optimize import minimize_scalar
from functools import lru_cache

def mean_factor(R):
    return np.exp(-R*R/2)-R*np.sqrt(np.pi/2)*erfc(R/np.sqrt(2))

def profile(r,R):
    c=1/(3*mean_factor(R))
    p=c*np.maximum(1-R/r,0)
    assert 0<c<1
    return np.column_stack([p,(1-p)/2,(1-p)/2])

def rule(edges,n):
    t,w=roots_legendre(n)
    z=(edges[:-1]+edges[1:])[:,None]/2+np.diff(edges)[:,None]*t/2
    return z.ravel(),(np.diff(edges)[:,None]*w/2).ravel()

def basis(r,R,mode):
    p=profile(r,R)
    if mode==0:return p
    return np.sin(np.pi*mode*p)/(np.pi*mode)

def evaluate(rho,R,n=12,M=48):
    r,dr=rule(np.unique(np.r_[0,R,np.minimum(9,R*np.array([2,4,8])),.25,.5,1,2,3,4,5,6,7,8,9]),n)
    d=1-rho**2
    xy=r[:,None]*r
    a=rho*xy/d
    weights=np.outer(dr,dr)*xy/d*np.exp(-(r[:,None]**2+r*r)/(2*(1+rho))-rho*(r[:,None]-r)**2/(2*d))
    p=profile(r,R)
    # Symmetric tiling, with colour 1 centered at zero; the other centres
    # lift to +(1+p1)/4 and -(1+p1)/4, in normalized turns.
    centers=np.column_stack([np.zeros(len(r)),(1+p[:,0])/4,-(1+p[:,0])/4])
    equal=np.full_like(p,1/3)
    centered=0.; tiled=0.; ref=0.
    for m in range(M+1):
        H=weights*ive(m,a)*(1 if m==0 else 2)
        v=basis(r,R,m)
        b=1/3 if m==0 else np.sin(np.pi*m/3)/(np.pi*m)
        delta=sum(np.dot(v[:,i],H@v[:,i]) for i in range(3))-3*b*b*H.sum()
        centered+=delta
        if m:
            phase=np.exp(2j*np.pi*m*centers)
            for i in (1,2):
                u=v[:,i]*phase[:,i]
                delta+=np.dot(u.real,H@u.real)+np.dot(u.imag,H@u.imag)-np.dot(v[:,i],H@v[:,i])
        tiled+=delta;ref+=3*b*b*H.sum()
    exact=1/3+3/(4*np.pi**2)*(np.arccos(-rho)**2-np.arccos(rho/2)**2)
    return centered,tiled,ref-exact
if __name__=='__main__':
    for rho in (.70,.85,.95):
        for R in (.02,.15,.35,.55):
            print(rho,R,*evaluate(rho,R),flush=True)
