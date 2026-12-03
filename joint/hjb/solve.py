"""Triangular-grid HJB solver. Time is log((1-t)/(1-rho)).
Run fans.cpp first for the requested grid and fan angle denominator.
All PDE numbers are numerical approximations, not interval bounds.
"""
import argparse
import itertools
import math
from pathlib import Path
import numpy as np
from scipy.special import ndtri, owens_t
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from numba import njit

SQRT2 = math.sqrt(2)
RHO = .7
EDGES = [(0, 1), (0, 2), (1, 2)]


class Grid:
    def __init__(self, n):
        self.n = n
        triples = [(n-i-j,j,i) for i in range(1,n//3+1) for j in range(i,(n-i)//2+1)]
        self.interior = len(triples)
        triples += [(n-j,j,0) for j in range(n//2+1)]
        self.p = np.array(triples,dtype=float)/n
        index = {tuple(p):i for i,p in enumerate(triples)}
        self.center = index[(n//3,)*3]
        neighbors = []
        for p in triples[:self.interior]:
            row = []
            for i,j in EDGES:
                for sign in (1,-1):
                    q = list(p)
                    q[i] += sign
                    q[j] -= sign
                    row.append(index[tuple(sorted(q,reverse=True))])
            neighbors.append(row)
        self.neighbors = np.array(neighbors)
        self.rows = np.repeat(np.arange(self.interior),6)
        self.index = index

    def second(self,w):
        d = w[self.neighbors].reshape(-1,3,2).sum(axis=2)-2*w[:self.interior,None]
        return d*self.n**2

    def boundary(self, s):
        r = -math.expm1(-s)
        p = self.p[self.interior:,1]
        return 1-4*owens_t(ndtri(p), math.sqrt((1-r)/(1+r)))


@njit
def maximize(actions,prices):
    count = len(prices)
    selected = np.empty((count,3))
    values = np.empty(count)
    indices = np.empty(count, np.int32)
    for i in range(count):
        u,v,w = prices[i]
        best = -1e300
        which = 0
        for k in range(actions.shape[1]):
            a,b,c = actions[i,k]
            reward = u*a+v*b+w*c
            if reward>best:
                best = reward
                which = k
        selected[i] = actions[i,which]
        values[i] = best
        indices[i] = which
    return selected,values,indices


def prices_from_second(d):
    # Controls store v_i=|m_i|^2. Mixed row products follow from sum m_i=0.
    return .5*np.column_stack((d[:,0]+d[:,1]-d[:,2], d[:,0]+d[:,2]-d[:,1], d[:,1]+d[:,2]-d[:,0]))


def weights_from_variances(v):
    a,b,c = v.T
    return .5*np.column_stack((a+b-c,a+c-b,b+c-a))


def read_fans(grid,k,file):
    angles=[(i,j) for i in range(k) for j in range(k-i+1) if j<k and i+j>0]
    data=np.fromfile(file)
    count=grid.interior
    fans=data[:count*len(angles)*3].reshape(count,len(angles),3)
    facets=data[count*len(angles)*3:].reshape(count,3)
    return fans, facets, angles.index((k//3,k//3))


def strip_controls(I):
    ctl=[]
    for j in range(3):
        i,k=[a for a in range(3) if a!=j]
        m=np.zeros_like(I)
        m[:,i],m[:,k]=-I[:,i],I[:,k]
        m[:,j]=-m[:,i]-m[:,k]
        ctl.append(m*m)
    return np.stack(ctl,axis=1)


def relaxed_controls(I,facets,num_angles):
    """Positive-definite polytope vertices and the rank-one boundary of the SDP."""
    a,b,c=facets.T
    det=(a*b+a*c+b*c)/2
    R11=(a+c)/(SQRT2*det)
    R22=(a+b)/(SQRT2*det)
    R12=a/(SQRT2*det)
    alpha=np.column_stack((R11-R12,R22-R12,R12))
    F=SQRT2*facets.sum(axis=1)
    cap=I**2
    candidates=[]
    def add(v):
        gram=2*(v[:,0]*v[:,1]+v[:,0]*v[:,2]+v[:,1]*v[:,2])-(v*v).sum(axis=1)
        valid=(v.min(axis=1)>=-1e-14)&(v<=cap+1e-14).all(axis=1)&((alpha*v).sum(axis=1)<=F+1e-12)&(gram>=-1e-14)
        candidates.append(np.where(valid[:,None],v,0.))
    add(cap.copy())
    for i in range(3):
        v=cap.copy()
        v[:,i]=(F-(alpha*np.where(np.arange(3)==i,0,cap)).sum(axis=1))/alpha[:,i]
        add(v)
    positive_count=len(candidates)
    def ray(theta):
        # An orthonormal basis of 1-perp in label space.
        u=np.sqrt(2/3)*np.cos(theta[...,None]+np.array([0.,-2*math.pi/3,2*math.pi/3]))
        squares=u*u
        ampl=np.minimum((cap/np.maximum(squares,1e-300)).min(axis=1),F/(alpha*squares).sum(axis=1))
        candidates.append(ampl[:,None]*squares)
    for j in range(num_angles):
        ray(np.full(len(I),j*math.pi/num_angles))
    # Include the kink rays from each pair of active caps.
    for i,j in EDGES:
        k=3-i-j
        for sign in (1,-1):
            m=np.empty_like(I)
            m[:,i]=I[:,i];m[:,j]=sign*I[:,j];m[:,k]=-m[:,i]-m[:,j]
            ray(np.arctan2((m[:,1]-m[:,2])/SQRT2,m[:,0]*np.sqrt(1.5)))
    # Include every intersection of one strip and the trace ellipse on rank one.
    for i in range(3):
        j=(i+1)%3; k=(i+2)%3
        ai,aj,ak=alpha[:,i],alpha[:,j],alpha[:,k]
        disc=(ak*I[:,i])**2-(aj+ak)*((ai+ak)*cap[:,i]-F)
        for sign in (1,-1):
            m=np.empty_like(I)
            m[:,i]=I[:,i];m[:,j]=(-ak*m[:,i]+sign*np.sqrt(np.maximum(disc,0)))/(aj+ak)
            m[:,k]=-m[:,i]-m[:,j]
            ray(np.arctan2((m[:,1]-m[:,2])/SQRT2,m[:,0]*np.sqrt(1.5)))
    return np.ascontiguousarray(np.stack(candidates,axis=1)), positive_count


def evolve(grid,actions,steps,policy_path=None,denominator=None):
    n,P,N=grid.n,grid.interior,len(grid.p)
    ds=-math.log1p(-RHO)/steps
    w=(grid.p**2).sum(axis=1)
    older=None; max_res=0.; max_it=0; min_curv=1e10
    sample_steps=set(np.rint(np.linspace(1,steps,33)).astype(int))
    policies=[]; times=[]
    for k in range(1,steps+1):
        # BDF2 with an implicit Euler start (one step of O(ds^2) local error).
        factor=ds/2 if older is None else ds/3
        rhs=w.copy() if older is None else (4*w-older)/3
        rhs[P:]=grid.boundary(k*ds)
        trial=w.copy();trial[P:]=rhs[P:]
        for it in range(16):
            d=grid.second(trial)
            act,hval,which=maximize(actions, prices_from_second(d))
            error=np.max(np.abs(trial[:P]-factor*hval-rhs[:P]))
            if error<3e-12:break
            wt=weights_from_variances(act)*factor*n*n
            diag=np.ones(N);diag[:P]+=2*wt.sum(axis=1)
            row=np.concatenate((np.arange(N),grid.rows))
            col=np.concatenate((np.arange(N),grid.neighbors.ravel()))
            val=np.concatenate((diag,-np.repeat(wt,2,axis=1).ravel()))
            trial=spsolve(coo_matrix((val,(row,col)),shape=(N,N)).tocsc(),rhs)
        else:
            raise ArithmeticError(('Howard residual',k,error))
        max_res=max(max_res,error);max_it=max(max_it,it)
        # D13,D23 are pure second derivatives in the (p1,p2) chart.
        mixed=(d[:,1]+d[:,2]-d[:,0])/2
        minimum=(d[:,1]+d[:,2]-np.hypot(d[:,1]-d[:,2],2*mixed))/2
        min_curv=min(min_curv,np.min(minimum))
        if policy_path is not None and k in sample_steps:
            times.append(1-(1-RHO)*math.exp(k*ds)); policies.append(which)
        older,w=w,trial
    if policy_path is not None:
        angles=[(i,j,denominator-i-j) for i in range(denominator) for j in range(denominator-i+1) if j<denominator and i+j>0]
        np.savez_compressed(policy_path, mass=grid.p[:P], time=times, action=policies,
                            score_angles_in_units_pi_over_K=angles, K=denominator,
                            stripe_middle_color=np.arange(3),rho=RHO)
    return w[grid.center],max_res,max_it,min_curv,w


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int);parser.add_argument('k',type=int)
    parser.add_argument('steps',type=int);parser.add_argument('table')
    parser.add_argument('--relax-angles',type=int,default=180)
    parser.add_argument('--modes',default='model,exact,relax')
    parser.add_argument('--save')
    parser.add_argument('--policy',help='write sampled discrete maximizing exact-family feedback to an NPZ file')
    opt=parser.parse_args()
    grid=Grid(opt.n)
    fans,facets,regular=read_fans(grid,opt.k,opt.table)
    I=np.exp(-ndtri(grid.p[:grid.interior])**2/2)/math.sqrt(2*math.pi)
    for mode in opt.modes.split(','):
        if mode=='model':
            actions=np.ascontiguousarray(fans[:,regular:regular+1,:])
        elif mode=='exact':
            actions=np.ascontiguousarray(np.concatenate([fans,strip_controls(I)],axis=1))
        else:
            actions,_=relaxed_controls(I,facets,opt.relax_angles)
        value,res,it,curv,field=evolve(grid,actions,opt.steps,opt.policy if mode=='exact' else None,opt.k)
        print(f'{opt.n} {opt.k} {opt.steps} {opt.relax_angles} {mode} {value:.12f} {res:.3g} {it} {curv:.6g}',flush=True)
        if opt.save:np.save(opt.save+'-'+mode+'.npy',field)
        del actions

if __name__=='__main__':
    main()
