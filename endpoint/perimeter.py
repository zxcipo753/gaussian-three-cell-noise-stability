"""Directed bounds for the Gaussian perimeter of the explicit R=1/50 profile."""
from mpmath import iv
iv.dps=50
one=iv.mpf(1);R=one/50;pi=iv.pi;N=1024
def box(a,b):
    return a+(b-a)*iv.mpf([0,1])
V=[box(one*i/N,one*(i+1)/N) for i in range(N)]
I=R*sum(iv.exp(-R**2*v**2/2) for v in V)/N
mean=iv.exp(-R**2/2)-R*(iv.sqrt(pi/2)-I)
C=1/(3*mean);beta=pi*C
def excess(lam):
    def term(i,v):
        if i==0: expfactor=box(one*0,iv.exp(-R**2*N**2/2))
        else: expfactor=iv.exp(-R**2/(2*v**2))
        return expfactor*lam**2/(1+iv.sqrt(1+lam**2*v**2))
    return R*sum(term(i,v) for i,v in enumerate(V))/N
large=excess(beta);small=excess(beta/2)
center=(I-large-2*small)/pi
tiled=(I-2*large)/pi
elementary=R/pi*(iv.exp(-R**2/2)-3*pi**2/(4*(3*(1-R**2/2-R*iv.sqrt(pi/2)))**2))
assert elementary>iv.mpf('.0008') and center>0 and tiled<0
print('exact-balance coefficient',C)
print('elementary lower bound for perimeter gain',elementary)
print('sector sum perimeter minus centered sum perimeter',center)
print('sector sum perimeter minus tiled sum perimeter',tiled)
print('centered stability excess divided by sqrt(1-rho^2), limit',center/iv.sqrt(2*pi))
print('tiled stability excess divided by sqrt(1-rho^2), limit',tiled/iv.sqrt(2*pi))
integral_cap=one/5+(3*one/10)/(1+(9*one/10)*(2*one/5))**2
assert integral_cap<3*one/8
assert iv.cos(one/125)<iv.mpf('.99997')
uniform_slope=center/iv.sqrt(2*pi)-one/(16*125)
assert uniform_slope>iv.mpf('.00002014')
print('uniform lower coefficient of arccos(rho) on [0.99997,1)',uniform_slope)
