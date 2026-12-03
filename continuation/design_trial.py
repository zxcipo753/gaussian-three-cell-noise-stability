"""Numerical construction of a finer block witness. verify_trial.py checks the final box independently."""
import sys
import numpy as np
from scipy.linalg import eigh,null_space
from scipy.special import i0e
from diagnose import quadrature
r=.571;d=1-r*r;s=int(sys.argv[1]) if len(sys.argv)>1 else 32;g=6*s
n=3 if s<=32 else 2
x,dx=quadrature(np.r_[np.arange(g+1)/s,6.5,7,8,10,13,17],n)
a=(2*r/d)*np.outer(x,x)
T=np.zeros_like(a);P=np.zeros_like(a);V=np.zeros_like(a)
for v,w in zip(*quadrature([0,2/3],44)):
    e=np.exp(-a*(1-np.cos(np.pi*v)))
    T+=w*(1+1.5*v)*e;P+=w*(np.pi/2)*v*(1-1.5*v)*np.sin(np.pi*v)*e
for t,w in zip(*quadrature([0,1/3,.5],38)):
    om=(1-3*t)/2 if t<1/3 else .5-.25/t
    V+=w*4*np.pi*t*np.sin(2*np.pi*t)*om*np.exp(-a*(1-np.cos(2*np.pi*t)))
W=np.loadtxt('op-fine.txt');i=np.minimum((16*x).astype(int),48)
A=W[:,:49][i[:,None],i]/64;F=1-A-W[:,49:][i[:,None],i]/64
c=(9-np.pi*np.sqrt(3))/(4*np.pi**2);theta=c*F*np.exp(-2*a)
U=A*i0e(a)+(1-A)*T-2*a*theta;V=A*V+(1-A)*P+.5*theta
den=(4/d)*np.exp(-(x[:,None]**2+x*x)/(1+r)-(r/d)*(x[:,None]-x)**2)*np.outer(dx,dx)
N=n*g
K=(U*den)[:N,:N].reshape(g,n,g,n).sum(axis=(1,3))
G=((r/d)*(den*V)@(x*x))[:N].reshape(g,n).sum(axis=1)*2
mass=(2*np.exp(-x*x)*dx)[:N].reshape(g,n).sum(axis=1)
sd=np.sqrt(G);Z=null_space((mass/sd)[None,:])/sd[:,None]
M=Z.T@K@Z
_,q=eigh((M+M.T)/2,subset_by_index=[g-2,g-2]);v=(Z@q)[:,0]
v=v/max(abs(v))*40
# Widen both ends so exact sign checks can be verified after binary export.
np.column_stack([v-1e-8,v+1e-8]).tofile('trial-571-dense.bin' if s==32 else f'trial-571-{s}.bin')
