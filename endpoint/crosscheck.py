"""Independent floating check. Integrate circular overlaps directly in angle and both radii."""
import re
from pathlib import Path
import numpy as np
from prototype import rule

def overlap(p,q,shift):
    v=np.zeros_like(shift)
    for j in (-1,0,1):
        v+=np.maximum(0,np.minimum(p/2,shift+j+q/2)-np.maximum(-p/2,shift+j-q/2))
    return v
def centered_score(p,q,t,tiled):
    v=overlap(p,q,t)
    for sign in (1,-1):
        delta=sign*(p-q)/4 if tiled else 0
        v+=overlap((1-p)/2,(1-q)/2,t+delta)
    return v

def integral(rho):
    threshold=np.sqrt(2*np.log(1.5))
    r,dr=rule(np.unique(np.r_[0,.5,threshold,1,2,3,4,5,6,7,8,9]),16)
    t,wt=rule(np.linspace(-.5,.5,49),8)
    d=1-rho*rho; delta=1-np.cos(2*np.pi*t)
    result=np.zeros(2)
    for outer in (False,True):
        for other in (False,True):
            ix=(r>threshold)==outer;iy=(r>threshold)==other
            x=r[ix,None];y=r[iy];a=rho*x*y/d
            W=(dr[ix,None]*x)*(dr[iy]*y)/d*np.exp(-(x*x+y*y)/(2*(1+rho))-rho*(x-y)**2/(2*d))
            weight=np.array([np.sum(W*np.exp(-a*z)) for z in delta])*wt
            for j in (0,1):
                net=centered_score(.5*outer,.5*other,t,j)-3*overlap(1/3,1/3,t)
                result[j]+=weight@net
    return result
if __name__=='__main__':
    for rho,line in zip((.7,.85,.95),Path('point-certificate.txt').read_text().splitlines(),strict=True):
        ans=integral(rho)
        intervals=re.findall(r'\[([^,]+), ([^\]]+)\]',line)
        for x,(a,b) in zip(ans,intervals[:2],strict=True):
            assert float(a)-5e-12<x<float(b)+5e-12
        print(rho,*ans)
