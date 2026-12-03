"""Price a fixed, continuous feasible interpolation of an archived HJB policy."""
import argparse
import numpy as np
from scipy.special import ndtri
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from solve import Grid, RHO, read_fans, strip_controls, weights_from_variances

def symmetric_root(v):
    q=np.zeros((len(v),3,3))
    for i in range(3):
        q[:,i,i]=v[:,i]
        j,k=(i+1)%3,(i+2)%3
        q[:,j,k]=q[:,k,j]=(v[:,i]-v[:,j]-v[:,k])/2
    e,u=np.linalg.eigh(q)
    # The exact 3-by-3 embedding has a zero eigenvalue in the constant direction.
    e[:,0]=0
    return (u*np.sqrt(np.maximum(e,0))[:,None,:])@u.transpose(0,2,1)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('npz');parser.add_argument('table')
    parser.add_argument('n',type=int);parser.add_argument('steps',type=int)
    opt=parser.parse_args()
    src=np.load(opt.npz)
    n0=round(1/src['mass'].min())
    g0=Grid(n0); grid=Grid(opt.n)
    P=grid.interior
    fans,_,_=read_fans(g0,int(src['K']),opt.table)
    cap=np.exp(-.5*ndtri(g0.p)**2)/np.sqrt(2*np.pi)
    strips=strip_controls(cap[:g0.interior])
    # Convex interpolation of feasible matrices at vertices, with mass
    # interpolated by the same barycentric weights.
    u=np.round(grid.p[:P,:2]*opt.n).astype(int)*n0
    ij=u//opt.n; remainder=u%opt.n
    top=(remainder.sum(axis=1)>opt.n)
    third=ij+top[:,None]
    vertices=[third,ij+[1,0],ij+[0,1]]
    weights=[np.abs(1-remainder.sum(axis=1)/opt.n),
             np.where(top,1-remainder[:,1]/opt.n,remainder[:,0]/opt.n),
             np.where(top,1-remainder[:,0]/opt.n,remainder[:,1]/opt.n)]
    maps=[]
    for v,w in zip(vertices,weights):
        xyz=np.column_stack((v,n0-v.sum(axis=1)))
        xyz[w==0]=[n0,0,0]
        order=np.argsort(-xyz,axis=1)
        pos=np.array([g0.index[tuple(row)] for row in np.take_along_axis(xyz,order,axis=1)])
        maps.append((pos,np.argsort(order,axis=1),w))
    times=src['time'][::-1]
    fields=[]
    for indices in src['action'][::-1]:
        v=np.zeros_like(g0.p)
        interior=np.arange(g0.interior)
        v[:g0.interior]=fans[interior,np.minimum(indices,fans.shape[1]-1)]
        idx=interior[indices>=fans.shape[1]]
        v[idx]=strips[idx,indices[idx]-fans.shape[1]]
        v[g0.interior:]=cap[g0.interior:]**2
        root=symmetric_root(v)
        # Average over the stabilizer at tied masses before unfolding the wedge.
        for i,j in [(0,1),(1,2)]:
            mask=(g0.p[:,i]==g0.p[:,j])&(g0.p[:,0]!=g0.p[:,2])
            perm=np.arange(3);perm[i],perm[j]=j,i
            root[mask]=(root[mask]+root[mask][:,perm,:][:,:,perm])/2
        H=root[g0.center]
        root[g0.center]=np.trace(H)/2*(np.eye(3)-np.ones((3,3))/3)
        field=np.zeros((P,3,3))
        for pos,inv,w in maps:
            field+=root[pos[:,None,None],inv[:,:,None],inv[:,None,:]]*w[:,None,None]
        fields.append(field)
    ds=-np.log1p(-RHO)/opt.steps
    w=np.sum(grid.p**2,axis=1);older=None
    N=len(w); row=np.concatenate((np.arange(N),grid.rows))
    col=np.concatenate((np.arange(N),grid.neighbors.ravel()))
    for k in range(1,opt.steps+1):
        s=k*ds;t=1-(1-RHO)*np.exp(s)
        j=np.clip(np.searchsorted(times,t)-1,0,len(times)-2)
        a=np.clip((t-times[j])/(times[j+1]-times[j]),0,1)
        root=(1-a)*fields[j]+a*fields[j+1]
        v=np.einsum('ijk,ijk->ij',root,root)
        factor=ds/2 if older is None else ds/3
        rhs=w.copy() if older is None else (4*w-older)/3
        # On the edges the true interpolated 1D volatility is piecewise linear
        # in the mass, so solve that edge equation with its actual coefficient.
        edgeq=grid.p[P:,1]
        knots=np.arange(n0//2+1)/n0
        edgeI=np.interp(edgeq,knots,cap[g0.interior:,1])
        e=np.arange(P+1,N); side=factor*edgeI[1:]**2*opt.n**2
        wt=weights_from_variances(v)*factor*opt.n**2
        diag=np.ones(N);diag[:P]+=2*wt.sum(axis=1);diag[e]+=2*side
        vals=np.concatenate((diag,-np.repeat(wt,2,axis=1).ravel(),-side,-side))
        right=e+1;right[-1]=N-2  # all evaluation N are even
        A=coo_matrix((vals,(np.concatenate((row,e,e)),np.concatenate((col,e-1,right)))),shape=(N,N))
        trial=spsolve(A.tocsc(),rhs)
        older,w=w,trial
    print(n0,int(src['K']),opt.n,opt.steps,format(w[grid.center],'.12f'))

if __name__=='__main__':main()
