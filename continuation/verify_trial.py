"""Verify a zero of the exact mean along the segment joining the two witness vectors."""
from pathlib import Path
import numpy as np
from mpmath import iv
iv.dps=75
def integrated_panel_endpoint(i,scale=16):
    x=iv.mpf(i)/scale;t=2*x;v=t
    for k in range(1,501):
        t=t*(-x*x)*(2*k-1)/(k*(2*k+1));v+=t
    err=abs(t)*x*x/501
    return v+iv.mpf([-1,1])*err
def check(path,scale=16):
    corners=np.fromfile(path).reshape(6*scale,2)
    assert np.isfinite(corners).all() and np.all(corners[:,0]<=corners[:,1])
    ms=[integrated_panel_endpoint(i,scale) for i in range(6*scale+1)]
    mean=[sum((ms[i+1]-ms[i])*float(z) for i,z in enumerate(corners[:,s])) for s in (0,1)]
    assert mean[0]<0 and mean[1]>0
    print('left mean',mean[0],'right mean',mean[1])
if __name__=='__main__':
    import sys
    if len(sys.argv)==3:check(sys.argv[1],int(sys.argv[2]))
    else:check(Path(__file__).with_name('trial-575.bin'))
