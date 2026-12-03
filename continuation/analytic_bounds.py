"""Outward checks of the scalar constants in the analytic tail and quadrature estimates."""
from mpmath import iv
iv.dps=55
v=iv.mpf;one=v(1);r=v(13)/20;d=1-r*r;delta=(1-r)/(2*(1+r))
eps=one/2**70;h=one/16
def below(name,a,b):
    assert a<b,(name,a,b)
    print(name,'upper',a.b,'<',b)
below('complex radial exponential',iv.exp(1/d),6)
below('marginal integrand',8*25**2*2*iv.exp(1/d),200000)
below('angular exponential',iv.exp(1600*((iv.exp(2*iv.pi/64)+iv.exp(-2*iv.pi/64))/2-1)),3000)
below('angular table quadrature',3*v(100000)*(one/16)**16,v('1e-12'))
below('marginal quadrature',3*24*200000*eps,v('1e-12'))
below('Chebyshev remainder',(1+v(5e6)*120**2)*2*(h/4)**12/(1-h/2)**13,v('1e-7'))
peak=1/iv.sqrt(2*delta*iv.exp(1))
below('damped radial coordinate',peak,v('1.4'))
below('scaled complex joint',iv.exp((1+r*r)/(2*d))/d*(1+v('.2')*2*r/d*(peak+1)*peak),16)
below('centered complex joint',16+8*iv.exp(one/2),30)
M=2*30*170*32
below('squared kernel quadrature',5*576*eps*M*M,v('2e-6'))
below('block compression',5*one/256*16*eps*M,v('1e-13'))
below('raw compression',5*one/256*eps*4*iv.exp(one/2)*16,v('1e-13'))
below('cost',5*24*one/16*eps*2*iv.exp(1)*200000+v('1e-99'),v('1e-12'))
below('inner action',3*6*eps*M*40,v('1e-12'))
below('trial quotient numerator',3*6*eps*40*M*v('2.5'),v('1e-12'))
below('trial residual numerator',3*24*eps*(M*v('2.5')+120)**2,v('1e-5'))
below('universal min quadrature',5*576*eps*v('1e10')+v('1e-70'),v('1e-6'))
below('marginal upper tail',16*(v(6)/5)**2*(10+one/80)*iv.exp(-400),v('1e-100'))
assert 2*delta-v(3)/64>v(4)/25 and iv.exp(-iv.pi**2/8)>one/4
assert iv.exp(-one/16)-iv.exp(-one/4)>v('.15')
assert v('.15')*(one/2)*(v(9)/16)*(v(3)/32)>one/300
