"""Certified high-order angular tables, retaining the geometry of tables.py."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'half'))
import certify as c
iv=c.iv
c.COARSE,c.FINE=c.exp_tables()
def point_exp(z,upper):
    z=np.maximum(0,z);a=np.minimum(700,z)
    i=(a*32768).astype(np.int64);f=a-i/32768 # exact by Sterbenz
    base=c.Box(c.COARSE.lo[i>>15],c.COARSE.hi[i>>15])*c.Box(c.FINE.lo[i%32768],c.FINE.hi[i%32768])
    v=base*(c.Box(1)-c.Box(f)+c.Box(np.zeros_like(f),c.up(f*f*.5)))
    return np.where(z>700,1e-300 if upper else 0,v.hi if upper else v.lo)
def expneg(z):return c.Box(point_exp(z.hi,False),point_exp(z.lo,True))
c.expneg=expneg
ag=np.unique(np.concatenate([np.arange(0,4,1/1024),np.arange(4,16,1/256),np.arange(16,64,1/64),np.arange(64,256,1/16),np.arange(256,1024,.25),np.arange(1024,1600,1.)]))
nodes=np.fromfile('gauss.bin').reshape(-1,4)[-8:]
assert iv.exp(1600*(iv.cos(0)+(iv.exp(2*iv.pi/64)+iv.exp(-2*iv.pi/64))/2-2))<3000
one=iv.mpf(1);parts=[(0,one,'I'),(0,2*one/3,'T'),(0,2*one/3,'P'),(0,one/6,'D'),(one/6,one/3,'D'),(one/3,one/2,'N')]
vals=[]
for l,r,k in parts:
    M=int(np.ceil(float((r-l).b)*512))+1;h=(r-l)/M
    rates=[];weights=[]
    for i in range(M):
        for xl,xh,wl,wh in nodes:
            t=l+h*(i+(1+iv.mpf([xl,xh]))/2);w=h*iv.mpf([wl,wh])/2
            rates.append(1-iv.cos((2 if k in 'DN' else 1)*iv.pi*t))
            fac={'I':lambda:1,'T':lambda:1+3*t/2,'P':lambda:iv.pi*t*(1-3*t/2)*iv.sin(iv.pi*t)/2,
                 'D':lambda:2*iv.pi*t*(1-3*t)*iv.sin(2*iv.pi*t),'N':lambda:4*iv.pi*(one/4-t/2)*iv.sin(2*iv.pi*t)}[k]()
            weights.append(w*fac)
    v=c.laplace(c.as_table(rates),c.as_table(weights),ag)+c.Box(-1e-12,1e-12);vals.append(v)
assert vals[3].lo[0]>.03 and (vals[4]-vals[5]).lo[0]>0
with open('tables-tight.bin','wb') as f:
    for t in (c.COARSE,c.FINE): t.lo.tofile(f);t.hi.tofile(f)
    np.array([len(ag)],dtype=np.int32).tofile(f);ag.tofile(f)
    for t in vals:t.lo.tofile(f);t.hi.tofile(f)
    np.array(c.bounds((9-iv.sqrt(3)*iv.pi)/(4*iv.pi**2))).tofile(f)
with open('cheb.bin','wb') as f:
    for i in range(12):np.array(c.bounds(iv.cos((2*i+1)*iv.pi/24))).tofile(f)
