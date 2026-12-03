"""Noncertifying Nyström diagnostics for the particular radial majorant."""
import numpy as np
from scipy.special import roots_legendre, i0e
from scipy.linalg import null_space, eigvalsh

def quadrature(edges,n):
    t,w = roots_legendre(n)
    return tuple(np.concatenate(u) for u in zip(*[((t+1)*(b-a)/2+a, w*(b-a)/2) for a,b in zip(edges,edges[1:])]))

def spectrum(r,cut=.75,full=True):
    x,dx=quadrature([0,.5,cut,1.5,3.,5.,9.,16.],24)
    d=1-r*r
    a=(2*r/d)*np.outer(x,x)
    T=np.zeros_like(a);P=np.zeros_like(a);D=np.zeros_like(a)
    v,dv=quadrature([0,2/3],64)
    for v,w in zip(v,dv):
        e=np.exp(-a*(1-np.cos(np.pi*v)))
        T+=w*(1+1.5*v)*e
        P+=w*np.pi/2*v*(1-1.5*v)*np.sin(np.pi*v)*e
    h,dh=quadrature([0,1/3,.5],48)
    for h,w in zip(h,dh):
        D+=w*4*np.pi*h*np.sin(2*np.pi*h)*((1-3*h)/2 if h<1/3 else .5-.25/h)*np.exp(-a*(1-np.cos(2*np.pi*h)))
    outer=(x[:,None]>=cut)&(x>=cut); cross=(np.minimum.outer(x,x)<.5)&(np.maximum.outer(x,x)>=cut)
    th=(9-np.sqrt(3)*np.pi)/(8*np.pi**2)*np.exp(-2*a)*(~cross)*full
    U=np.where(outer,i0e(a),T-4*a*th);V=np.where(outer,D,P+th)
    j=(4*r/d**2)*(np.exp(-(x-r*x[:,None])**2/d)*V)@(x*x*dx)
    f=np.sqrt(dx/j)
    B=(2/d)*f[:,None]*U*f*np.exp(-(1-r)/(2*(1+r))*(x[:,None]**2+x*x)-r/d*(x[:,None]-x)**2)
    n=null_space((f*np.exp(-x*x/2))[None,:])
    e=eigvalsh(n.T@B@n)
    return np.sum(e*e),e[-1]
if __name__=='__main__':
    for r in [.1,.3,.4,.49,.5,.51,.52,.53,.54,.55,.56,.58,.60,.65,.75,.85,.95,.99]:
        print(r,*spectrum(r),flush=True)
