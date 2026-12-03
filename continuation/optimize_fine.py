"""Construct fixed 1/16-panel mixture candidates. Only the verifier supplies bounds."""
from optimize_switches import data,analyze,np
r=.571;ng=49;D=data(r,ng)
coarse=np.loadtxt('op-mix.txt')
ii=np.minimum(np.arange(ng)//2,24)
W=np.array([coarse[:,:25],coarse[:,25:],64-coarse[:,:25]-coarse[:,25:]])[:,ii[:,None],ii]/64
for t in range(360):
    h,e,g=analyze(D,W,'op')
    choose=np.argmin(g,axis=0)
    W+=2/(t+5)*((np.arange(3)[:,None,None]==choose)-W)
a=np.rint(W[0]*64).astype(int);b=np.minimum(np.rint(W[1]*64),64-a).astype(int)
np.savetxt('op-fine.txt',np.c_[a,b],fmt='%d')
for rr in [.5695,.57,.5705,.571,.5715]:
    print(rr,analyze(data(rr,ng),np.array([a,b,64-a-b])/64,'op')[:2])
