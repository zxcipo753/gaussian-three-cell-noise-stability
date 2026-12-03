"""A posteriori upper enclosure using the true infinite-dimensional residual."""
import os,subprocess
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from spectral import c,read_blocks

def upper(cmd,path,h,improve=False):
    block=read_blocks(path)[0]
    a=(block.lo+block.hi)/2
    t,vec=eigh((a+a.T)/2,subset_by_index=[95,95])
    trial=Path(str(path)+'.trial')
    np.r_[4*vec[:,0],t].tofile(trial)
    h2=float(subprocess.check_output([*cmd,str(trial)],text=True).split()[-1])
    assert h==h2
    offset=16*(96+2*96**2)
    if improve:
        rows=np.fromfile(path,offset=offset+32).reshape(-1,4)
        p=np.zeros(96);s=np.zeros(96)
        for j in range(96):
            _,x,w,act=rows[rows[:,0]==j].T
            p[j]=16*np.dot(w,act)
            s[j]=192*np.dot(w*(16*x-j-.5),act)
        norm=np.sqrt(np.sum(p*p+s*s/12)/16)
        np.r_[p/norm,t,s/norm].tofile(trial)
        h3=float(subprocess.check_output([*cmd,str(trial)],text=True).split()[-1])
        assert h3==h
    qlo,qhi,_,rhi=np.fromfile(path,count=4,offset=offset)
    if qlo<=0:return np.inf
    l2=c.up(np.sqrt(c.up(h-c.down(qlo*qlo))))
    if qlo<=l2:return np.inf
    return c.up(qhi+c.up(rhi/c.down(qlo-l2)))
