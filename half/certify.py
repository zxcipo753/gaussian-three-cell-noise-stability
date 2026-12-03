"""Directed enclosure of the global, finite-amplitude radial majorant at rho=1/2.
Run with IEEE binary64 NumPy, round to nearest, and mpmath interval constants.
"""
import argparse
import numpy as np
from mpmath import iv

iv.dps = 44


class ArbScalars:
    """Same scalar enclosures, using Arb balls from an optional python-flint install."""
    def __init__(self):
        from flint import arb, ctx
        ctx.prec = 192
        self.arb = arb
        self.pi = arb.pi()

    def mpf(self, value):
        if isinstance(value,list):
            return self.arb(value[0]).union(self.arb(value[1]))
        return self.arb(value)

    @staticmethod
    def exp(x): return x.exp()

    @staticmethod
    def sin(x): return x.sin()

    @staticmethod
    def cos(x): return x.cos()

    def sqrt(self,x): return self.arb(x).sqrt()

down = lambda a: np.nextafter(a, -np.inf)
up = lambda a: np.nextafter(a, np.inf)


class Box:
    def __init__(self, lo, hi=None):
        self.lo = np.asarray(lo, dtype='float64')
        self.hi = self.lo if hi is None else np.asarray(hi, dtype='float64')

    def __add__(self, b):
        b = box(b)
        return Box(down(self.lo+b.lo),up(self.hi+b.hi))

    __radd__ = __add__

    def __sub__(self, b):
        b = box(b)
        return Box(down(self.lo-b.hi),up(self.hi-b.lo))

    def __mul__(self,b):
        b = box(b)
        a,c,e,f=self.lo*b.lo,self.lo*b.hi,self.hi*b.lo,self.hi*b.hi
        return Box(down(np.minimum(np.minimum(a,c),np.minimum(e,f))),
                   up(np.maximum(np.maximum(a,c),np.maximum(e,f))))

    __rmul__=__mul__

    def sq(self):
        nearest=np.maximum(0,np.maximum(self.lo,-self.hi))
        farthest=np.maximum(abs(self.lo),abs(self.hi))
        return Box(down(nearest*nearest),up(farthest*farthest))

    def sliced(self, ix):
        return Box(self.lo[ix],self.hi[ix])

    def positive_sum(self,axis):
        # For nonnegative summands and fewer than 10000 terms, even sequential
        # binary64 addition has relative error below 2e-12. Include subnormals.
        assert self.lo.shape[axis] < 10000
        return Box(down(np.sum(np.maximum(self.lo,0),axis=axis)*(1-1e-11)-1e-299),
                   up(np.sum(self.hi,axis=axis)*(1+1e-11)+1e-299))


def box(x):
    return x if isinstance(x,Box) else Box(x)


def bounds(a):
    if isinstance(iv,ArbScalars):
        return down(float(a.lower())),up(float(a.upper()))
    return down(float(a.a)),up(float(a.b))


def constant(a):
    return Box(*bounds(a))


def as_table(values):
    return Box(*np.array([bounds(v) for v in values]).T)


def choose(flag,a,b):
    return Box(np.where(flag,a.lo,b.lo),np.where(flag,a.hi,b.hi))


# For 0<=z<=700, split a dyadic bound for z into integer and fraction.
# The endpoint 700 itself is included in the coarse table.
def exp_tables():
    coarse=as_table(iv.exp(-iv.mpf(i)) for i in range(701))
    fine=as_table(iv.exp(-iv.mpf(i)/32768) for i in range(32769))
    return coarse,fine


def expneg(z):
    def limit(arg,upper):
        a=np.clip(arg,0,700)
        u=(np.floor(a*32768) if upper else np.ceil(a*32768)).astype(np.int64)
        icoarse=u//32768
        if upper:
            v=up(COARSE.hi[icoarse]*FINE.hi[u%32768])
            return np.where(arg>700,1e-300,v)
        v=down(COARSE.lo[icoarse]*FINE.lo[u%32768])
        return np.where(arg>700,0.,v)
    # Inputs are nonnegative mathematically, including rounded enclosures of squares.
    return Box(limit(z.hi,False),limit(z.lo,True))


def panel_data(l,r,N,kind):
    length=(r-l)/N
    rate,weight=[],[]
    for i in range(N):
        t=l+length*(iv.mpf(i)+iv.mpf([0,1]))
        if kind in ('diag_positive','diag_negative'):
            rate.append(1-iv.cos(2*iv.pi*t))
            if kind=='diag_negative': c=4*iv.pi*(iv.mpf(1)/4-t/2)*iv.sin(2*iv.pi*t)
            else: c=2*iv.pi*t*(1-3*t)*iv.sin(2*iv.pi*t)
        else:
            rate.append(1-iv.cos(iv.pi*t))
            if kind=='I0': c=iv.mpf(1)
            if kind=='tau': c=1+3*t/2
            if kind=='wp': c=iv.pi/2*t*(1-3*t/2)*iv.sin(iv.pi*t)
        weight.append(length*c)
    return as_table(rate), as_table(weight)


def laplace(rate,weight,ag):
    # All angular weights and rates in these tables are nonnegative.
    vals=[]
    for start in range(0,len(ag),128):
        e=expneg(Box(ag[start:start+128,None])*rate)
        vals.append((e*weight).positive_sum(axis=1))
    return Box(np.concatenate([v.lo for v in vals]),np.concatenate([v.hi for v in vals]))


def make_tables():
    ag=np.unique(np.concatenate([np.arange(0,4,1/1024),np.arange(4,16,1/256),
                                 np.arange(16,64,1/64),np.arange(64,256,1/16),
                                 np.arange(256,1024,.25),np.arange(1024,1600,1.)]))
    z,o=iv.mpf(0),iv.mpf(1)
    parts=[(z,o,'I0'),(z,2*o/3,'tau'),(z,2*o/3,'wp'),
           (z,o/6,'diag_positive'),(o/6,o/3,'diag_positive'),(o/3,o/2,'diag_negative')]
    values=[]
    for l,r,kind in parts:
        N=256 if kind.startswith('diag') else 512
        if BASIC:
            N *= 4
        values.append(laplace(*panel_data(l,r,N,kind),ag))
    positive,rest,negative=[v.sliced(0) for v in values[3:]]
    assert positive.lo>.03 and (rest-negative).lo>0
    print('angular mass bounds',positive.lo,(rest-negative).lo,flush=True)
    return ag,values


def factors(x,y,large,cross):
    a=FOUR_THIRDS*x*y
    i=np.maximum(0,np.searchsorted(AG,a.lo,side='right')-1)
    j=np.searchsorted(AG,a.hi,side='left')
    vals=[Box(v.lo[j],v.hi[i]) for v in TABLES]
    i0,tau,wp,p1,p2,neg=vals
    e=expneg(a*2)
    base=choose(cross,tau,tau-JONE*2*a*e)
    vb=choose(cross,wp,wp+JONE*.5*e)
    return choose(large,i0,base),choose(large,p1+p2-neg,vb)


def edges():
    scale=2 if BASIC else 1
    return np.r_[np.arange(0,4,1/(512*scale)),np.arange(4,8,1/(128*scale)),np.arange(8,32,1/32),32.]


def main():
    global COARSE,FINE,AG,TABLES,FOUR_THIRDS,JONE
    COARSE,FINE=exp_tables()
    AG,TABLES=make_tables()
    FOUR_THIRDS=constant(iv.mpf(4)/3)
    JONE=constant((9-iv.sqrt(3)*iv.pi)/(4*iv.pi**2))
    third=constant(iv.mpf(1)/3)
    grid=edges()
    widths=np.diff(grid)
    y=Box(grid[:-1],grid[1:])
    mid=(y.lo+y.hi)/2
    jlower=np.empty_like(mid)
    block=32
    def blocks():
        for i in range(0,len(mid),block):
            sl=slice(i,min(i+block,len(mid)))
            x=Box(y.lo[sl,None],y.hi[sl,None])
            cut=.625 if BASIC else .75
            large=(x.lo>=cut)&(y.lo>=cut)
            cross=((x.hi<=.5)&(y.lo>=.75))|((y.hi<=.5)&(x.lo>=.75))
            if BASIC:
                cross=np.ones_like(large)
            yield sl,x,*factors(x,y,large,cross)

    for sl,x,_,v in blocks():
        # Integral with the exp(a) absorbed into the square exponent.
        weight=constant(iv.mpf(32)/9)*y.sq()*widths
        term=weight*expneg((x-2*y).sq()*third)*v
        # Each actual integrand is nonnegative by the analytic angular bound.
        jlower[sl]=term.positive_sum(axis=1).lo
    # Replace weak lower bounds by the independent global tail estimate.
    jlower=np.maximum(jlower,(Box(1/131072)*expneg(y.sq()*.25)).lo)
    assert jlower.min()>0
    # Any bounded additive center is permissible. These floating calculations
    # only choose a step function. The next loop encloses its actual bit values.
    row=np.empty_like(mid)
    den=(2*widths*np.exp(-mid**2)/jlower).sum()
    for sl,x,u,_ in blocks():
        u0=(u.lo+u.hi)/2
        row[sl]=(8/3/den)*np.sum(widths/jlower*u0*np.exp(-(mid[sl,None]-2*mid)**2/3),axis=1)
    center=np.clip(row-.5*np.sum(row*2*widths*np.exp(-mid**2)/jlower)/den,-4,4)
    upper_parts=[]
    for sl,x,u,_ in blocks():
        xy2=x.sq()+y.sq()
        joint=FOUR_THIRDS*u*expneg(xy2*(third*.5)+(x-y).sq()*(2*third))
        correction=expneg(xy2*.5)*(Box(center[sl,None])+Box(center))
        inv=Box(down(1/jlower),up(1/jlower))
        bound=(joint-correction).sq()*inv*inv.sliced((sl,None))
        cells=4*Box(widths[sl,None])*Box(widths)*bound
        upper_parts.append(cells.positive_sum(axis=1).hi)
    finite=Box(np.concatenate(upper_parts)).positive_sum(0).hi
    assert np.all(np.isfinite(center)) and max(abs(center))<=4
    L=iv.mpf(32)
    tail=400*iv.mpf(131072)**2*12/L*iv.sqrt(3*iv.pi)*iv.exp(-L**2/12)
    tail_upper=bounds(tail)[1]
    total=up(finite+tail_upper)
    print('finite upper',float(finite),'tail upper',tail_upper,'total upper',total,flush=True)
    assert total<(3.915 if BASIC else 3.74)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--basic',action='store_true',help='use only Lemma A.2 on the inner region')
    parser.add_argument('--arb',action='store_true',help='use python-flint for angular and exponential tables')
    options=parser.parse_args()
    BASIC=options.basic
    if options.arb:
        iv=ArbScalars()
    main()
