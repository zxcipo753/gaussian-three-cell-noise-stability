"""Design an admissible radial selection of (1) before directed verification."""
import numpy as np
from scipy.linalg import eigh,null_space
from scipy.special import i0e
from diagnose import quadrature

def data(r,ng=25):
    scale=(ng-1)//3
    edges=np.r_[np.arange(ng)/scale,3.5,4,5,6,7,9,12,16]
    if ng==25:edges=np.r_[np.arange(0,3.125,.125),4,6,9,16]
    x,dx=quadrature(edges,4); groups=np.minimum((scale*x).astype(int),ng-1)
    pair=ng*groups[:,None]+groups
    d=1-r*r;a=(2*r/d)*np.outer(x,x)
    T=np.zeros_like(a);P=np.zeros_like(a);D=np.zeros_like(a)
    for v,w in zip(*quadrature([0,2/3],100)):
        e=np.exp(-a*(1-np.cos(np.pi*v)))
        T+=w*(1+1.5*v)*e
        P+=w*np.pi/2*v*(1-1.5*v)*np.sin(np.pi*v)*e
    for h,w in zip(*quadrature([0,1/3,.5],80)):
        D+=w*4*np.pi*h*np.sin(2*np.pi*h)*((1-3*h)/2 if h<1/3 else .5-.25/h)*np.exp(-a*(1-np.cos(2*np.pi*h)))
    th=(9-np.sqrt(3)*np.pi)/(8*np.pi**2)*np.exp(-2*a)
    U=np.array([i0e(a),T,T-4*a*th])
    V=np.array([D,P,P+th])
    B=U*(2/d)*np.exp(-(1-r)/(2*(1+r))*(x[:,None]**2+x*x)-r/d*(x[:,None]-x)**2)
    J=V*(4*r/d**2)*np.exp(-(x-r*x[:,None])**2/d)*(x*x*dx)
    return x,dx,groups,pair,B,J

def analyze(data,W,typ):
    x,dx,group,pair,B,J=data
    w=W.reshape(3,-1)[:,pair];j=np.sum(w*J,axis=(0,2))
    f=np.sqrt(dx/j);n=null_space((f*np.exp(-x*x/2))[None,:])
    M=np.sum(w*B,axis=0)*f[:,None]*f
    lam,v=eigh(n.T@M@n)
    vv=n@v
    g=np.zeros_like(lam);g[-1]=1
    if typ=='hs':g=2*lam
    grad=B*(f[:,None]*f)*((vv*g)@vv.T)-J*((vv**2)@(g*lam)/j)[None,:,None]
    grad=(grad+grad.transpose(0,2,1))/2
    grad=np.array([np.bincount(pair.ravel(),weights=w.ravel(),minlength=W.shape[1]**2).reshape(W.shape[1:]) for w in grad])
    return np.sum(lam*lam),lam[-1],grad

def main():
    for typ,r in [('hs',.55),('op',.58)]:
        dat=data(r)
        W=np.full((3,25,25),1/3.)
        for t in range(160):
            h,v,g=analyze(dat,W,typ)
            vmin=np.argmin(g,axis=0)
            vmin[-1,-1]=0
            W+=2/(t+3)*((np.arange(3)[:,None,None]==vmin)-W)
        # Quantize to 1/64. Store exact weights of branches D,T; the remainder is A.3.
        a=np.rint(W[0]*64).astype(int)
        b=np.minimum(np.rint(W[1]*64).astype(int),64-a)
        np.savetxt(typ+'-mix.txt',np.c_[a,b],fmt='%d')
        for rr in [.5,.53,.545,.55,.56,.57,.58,.6]:
            print(typ,rr,analyze(data(rr),np.array([a,b,64-a-b])/64,typ)[:2])
if __name__=='__main__':main()
