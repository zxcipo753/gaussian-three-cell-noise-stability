"""Choose a trial on 96 radial panels and enclose the correction to exact mean zero."""
from pathlib import Path
import os,subprocess,tempfile,sys
import numpy as np
from scipy.linalg import eigh,null_space
from obstruction import integrated_mass
from spectral import c,read_blocks
def prepare(r,filename):
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/'blocks'
        subprocess.check_output([os.environ.get('SMOOTH','/tmp/ssc-smooth'),str(r),str(r),'16','op-mix',str(p)])
        _,K,g=read_blocks(p)
    w=[integrated_mass(i) for i in range(97)]
    mass=c.Box(np.array([i.lo for i in w[1:]]),np.array([i.hi for i in w[1:]]))-c.Box(np.array([i.lo for i in w[:-1]]),np.array([i.hi for i in w[:-1]]))
    sd=np.sqrt((g.lo+g.hi)/2)
    Z=null_space((((mass.lo+mass.hi)/2)/sd)[None,:])/sd[:,None]
    b=Z.T@((K.lo+K.hi)/2)@Z
    _,u=eigh((b+b.T)/2,subset_by_index=[94,94])
    f=(Z@u)[:,0]
    # Sum exact interval products with directed rounding and divide by positive mass.
    sm=c.Box(0.);den=c.Box(0.)
    for i,v in enumerate(f):
        sm=sm+mass.sliced(i)*v;den=den+mass.sliced(i)
    w=sm*c.Box(c.down(1/den.hi),c.up(1/den.lo))
    fbox=c.Box(f)-w
    np.column_stack([fbox.lo,fbox.hi]).tofile(filename)
    print('trial',r,'largest absolute coefficient',max(abs(f)))
if __name__=='__main__':prepare(int(sys.argv[1]),sys.argv[2])
