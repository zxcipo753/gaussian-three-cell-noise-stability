"""HS lower bound for all additive centers by orthogonal compression on mean-zero tests."""
import sys,os,tempfile,subprocess
from pathlib import Path
import numpy as np
from spectral import c,read_blocks
from obstruction import integrated_mass
def dot_sum(z,axis):
    err=c.up(1e-11*np.maximum(abs(z.lo),abs(z.hi)).sum(axis=axis)+1e-280)
    return c.Box(c.down(z.lo.sum(axis=axis)-err),c.up(z.hi.sum(axis=axis)+err))
def outer(a,b):return a.sliced((slice(None),None))*b.sliced((None,slice(None)))
def inverse_root(x):
    assert (x.lo>0).all()
    return c.Box(c.down(1/c.up(np.sqrt(x.hi))),c.up(1/c.down(np.sqrt(x.lo))))
def lower(path):
    _,K,g=read_blocks(path)
    n=64
    K=K.sliced((slice(0,n),slice(0,n)));g=g.sliced(slice(0,n))
    w=[integrated_mass(i) for i in range(n+1)]
    m=c.Box([v.lo for v in w],[v.hi for v in w])
    f=inverse_root(g)
    a=(m.sliced(slice(1,None))-m.sliced(slice(None,-1)))*f
    a=a*inverse_root(dot_sum(a.sq(),0))
    S=K*outer(f,f)
    b=dot_sum(S*a,1);t=dot_sum(a*b,0)
    P=S-outer(a,b)-outer(b,a)+outer(a,a)*t
    return dot_sum(P.sq(),None).lo.item()
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as d:
        path=Path(d)/'blocks'
        args=sys.argv[1:]
        subprocess.check_output([os.getenv('SMOOTH','/tmp/ssc-smooth'),*args,str(path)])
        print(*args,'projected HS2 lower',lower(path))
