"""Enclose the leading spectral value by a trial vector, residual and HS gap."""
import os,subprocess
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from spectral import c,read_blocks
def sum_box(a):
    scale=1e-11*np.max((abs(a.lo),abs(a.hi)),axis=0).sum()+1e-288
    return c.Box(c.down(a.lo.sum()-scale),c.up(a.hi.sum()+scale))
def quotient(a,d):
    return a*c.Box(c.down(1/d.hi),c.up(1/d.lo))
def temple(args,path,h,**kw):
    blocks,_,_=read_blocks(path)
    model=(blocks.lo+blocks.hi)/2
    t,q=eigh(model,subset_by_index=[95,95])
    # Coefficients below are the actual step values on blocks of width 1/16.
    step=(4*q[:,0]).copy(); fn=Path(str(path)+'.trial');step.tofile(fn)
    cmd=[os.environ.get('RADIAL','/tmp/ssc-radial'),*list(map(str,args)),str(path),str(fn)]
    hs=float(subprocess.check_output(cmd,text=True).split()[-1]); assert hs==h
    a=np.fromfile(path,dtype=np.float64,offset=(2*96**2+96)*16).reshape(-1,5)
    dx,idx,vlo,vhi,jlo=a.T
    f=np.r_[step,0][np.minimum(idx.astype(int),96)]
    v=c.Box(vlo,vhi)
    norm=sum_box(c.Box(dx)*c.Box(f).sq());q=quotient(sum_box(c.Box(dx)*c.Box(f)*v),norm)
    residual=quotient(sum_box(c.Box(dx)*(v-c.Box(float(t[0]))*c.Box(f)).sq()),norm)+1e-16
    # Exterior action norm bound via the same squared-kernel exterior estimate.
    l2=c.up(np.sqrt(c.up(h-c.down(q.lo**2)))) if q.lo>0 else np.inf
    if q.lo<=l2:return np.inf
    return (c.Box(q.hi)+quotient(residual,c.Box(c.down(q.lo-l2)))).hi.item()
