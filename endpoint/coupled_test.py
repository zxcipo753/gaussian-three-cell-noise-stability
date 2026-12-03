"""Finite-amplitude optimization for a balanced, piecewise-linear radial mass profile."""
from functools import cached_property
from pathlib import Path
import json
import numpy as np
from scipy.special import roots_legendre,ive,erfc
from scipy.optimize import minimize
from prototype import rule

def mass_weights(t):
    # Integrate the interpolant by parts against r exp(-r^2/2).
    # The right and left extensions are constant.
    a=np.sqrt(np.pi/2)*(erfc(t[:-1]/np.sqrt(2))-erfc(t[1:]/np.sqrt(2)))/np.diff(t)
    return np.r_[1.,a]-np.r_[a,0.]
class PairRule:
    def __init__(self,rho,t,n,M):
        r,dr=rule(np.unique(np.r_[0,t,6,7,8,9]),n)
        self.phi=np.column_stack([np.interp(r,t,col) for col in np.eye(len(t))])
        d=1-rho*rho;a=rho*np.outer(r,r)/d
        den=np.outer(dr*r,dr*r)/d*np.exp(-(r[:,None]**2+r*r)/(2*(1+rho))-rho*(r[:,None]-r)**2/(2*d))
        self.m=m=np.arange(1,M+1)[:,None]
        self.H0=den*ive(0,a)
        self.H=(2*den)*ive(m[:,:,None],a)
        self.sector=1/3+3/(4*np.pi**2)*(np.arccos(-rho)**2-np.arccos(rho/2)**2)
    def component(self,p,center=None):
        t=np.pi*self.m*p
        u=np.sin(t)/(np.pi*self.m)
        if center is None:
            Hu=(self.H@u[:,:,None])[:,:,0]
            ang=(u*Hu).sum();grad=2*(np.cos(t)*Hu).sum(axis=0)
        else:
            phase=2*np.pi*self.m*center
            z=u*np.exp(1j*phase)
            hz=(self.H@z.real[:,:,None])[:,:,0]+1j*(self.H@z.imag[:,:,None])[:,:,0]
            ang=(hz*z.conjugate()).real.sum();grad=0.
        return p@(self.H0@p)+ang,2*self.H0@p+grad
    def evaluate(self,v):
        f=self.phi@v
        a,g=self.component(f);b,k=self.component((1-f)/2)
        return a+2*b-self.sector,(g-k)@self.phi
    def tiled(self,v):
        f=self.phi@v;a,_=self.component(f)
        b,_=self.component((1-f)/2,(1+f)/4)
        return a+2*b-self.sector

def solve():
    out=[]
    for rho in (.7,.85,.95):
        cases=[]
        for core in (.12,.32):
            t=np.r_[core,.40,.62,.9,1.25,1.7,2.25,3.,4.5]
            K=PairRule(rho,t,7,32);w=mass_weights(t)
            for first in (0.,1.):
                v=np.full(len(t),(1/3-first*w[0])/(1-w[0]));v[0]=first
                def fun(v):
                    a,b=K.evaluate(v);return -a,-b
                result=minimize(fun,v,jac=True,method='SLSQP',bounds=[(first,first)]+[(0,1)]*(len(t)-1),
                    constraints=[dict(type='eq',fun=lambda v:w@v-1/3,jac=lambda v:w)],
                    options={'ftol':1e-13,'maxiter':250})
                v=result.x
                print('fit',rho,core,first,-result.fun,result.success,flush=True)
                cases.append((-result.fun,t,v))
        _,t,v=max(cases,key=lambda s:s[0])
        # Commit exact rational knots / values; the tail knot restores exact mass.
        nums=np.rint(v*10**6).astype(int);w=mass_weights(t)
        j=int(np.argmax(w*(v>.02)*(v<.98)))
        v=nums/1e6;v[j]=(1/3-w@v+w[j]*v[j])/w[j]
        entry=dict(rho=rho,knots=t.tolist(),millionths=nums.tolist(),balanced_index=j)
        for n,M in ((10,48),(15,72)):
            K=PairRule(rho,t,n,M)
            print('refine',rho,n,M,K.evaluate(v)[0],K.tiled(v),w@v,flush=True)
        out.append(entry)
    Path('profiles.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':solve()
