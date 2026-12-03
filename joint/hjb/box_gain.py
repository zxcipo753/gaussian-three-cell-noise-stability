"""Rigorous integral lower bound by a single observation and two exact continuations."""
from bisect import bisect_left
from pathlib import Path
import sys
from mpmath import iv

sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from heat_check import R, one, pi, rho, density, normal_cdf, diagonal_joint

def hull(a,b):
    return R([min(a.a,b.a),max(a.b,b.b)])

def cdf_point(q):
    return normal_cdf(q) if q>=0 else 1-normal_cdf(-q)

def cdf(q):
    return R([cdf_point(q.a).a,cdf_point(q.b).b])

def facets(x,y):
    return (density(root3*x/2-y/2)*cdf((x+root3*y)/2),
            density(root3*x/2+y/2)*cdf((x-root3*y)/2),
            density(y)*cdf(-x))

root3=iv.sqrt(3)
dx=dy=one/400
lam=one/250
t0=(rho-lam)/(1-lam)
var=t0/(1-t0)
z0=17*one/10
u=root3*z0/2
initial=diagonal_joint(normal_cdf(u),u,one/2)
# Construct certified quantile upper brackets, using floats only to pick a
# starting index. The interval test below is repeated at every actual lookup.
grid_q=[j*one/500 for j in range(1201)]
grid_phi=[normal_cdf(q) for q in grid_q]
grid_keys=[float(c.a) for c in grid_phi]
grid_dens=[density(q) for q in grid_q]
def profile_lo(p):
    targ=max(p.b,1-p.a)
    i=bisect_left(grid_keys,float(targ))
    while not grid_phi[i]>targ: i+=1
    return grid_dens[i].a

total=R(0); positive=0; tested=0
for step, count in [(1,120),(-1,100)]:
    on_axis=initial
    for i in range(count):
        xa=z0+step*i*dx
        xb=z0+step*(i+1)*dx
        x=hull(xa,xb)
        a=density(root3*x/2)*cdf(x/2)
        next_axis=on_axis+step*dx*root3*a
        row_m=hull(on_axis,next_axis)
        on_axis=next_axis
        row_diff=R(0)
        for j in range(40):
            y=hull(j*dy,(j+1)*dy)
            a,b,c=facets(x,y)
            # Along y, d p1/dy=(a13-a12)/2 and d(p2-p3)/dy=(a12+a13)/2+2a23.
            next_m=row_m+dy*(b-a)/2
            next_diff=row_diff+dy*((a+b)/2+2*c)
            m=hull(row_m,next_m); diff=hull(row_diff,next_diff)
            row_m,row_diff=next_m,next_diff
            r=one/2+diff/(2*(1-m))
            mt2=3*profile_lo(m)**2/2+2*(1-m.b)**2*profile_lo(r)**2
            h2=2*(a*a+b*b+c*c)+a*b+a*c+b*c
            tail=1-m**2-(1-m)**2/2
            gain=lam*(mt2-h2)-lam**2*tail
            tested+=1
            if gain.a>0:
                area_prob=dx*dy*iv.exp(-(x.b**2+y.b**2)/(2*var))/(2*pi*var)
                total+=6*area_prob*gain.a
                positive+=1
print('boxes before the three rotations and the reflection',tested)
print('boxes with certified positive payoff',positive)
print('lower bound on the gain from choosing the better continuation',total)
eta=R("1e-12")
print('pure Markov feedback payoff gain lower bound after tie penalty',total-eta)
assert total-eta>R("2.74e-8")
