"""Uniform trace test at 0<rho<=1/16 and common exterior estimate."""
from mpmath import iv
iv.dps=55
s=iv.mpf(1)/16;d=1-s*s;kap=s*s/d
n=16384
mean=sum(1/iv.sqrt(1-2*s*iv.cos(iv.pi*(iv.mpf(i)+iv.mpf([0,1]))/n)) for i in range(n))/n
tr=(mean/iv.sqrt(d)-1/iv.sqrt(1-kap))/(iv.mpf(3)/100*s)
tail=4*144*iv.mpf(2)**44*5**6 * (iv.sqrt(iv.pi/(iv.mpf(4)/25)) * iv.exp(-iv.mpf(4)/25*24**2)/(2*(iv.mpf(4)/25)*24))
assert tr<2 and tail<iv.mpf('1e-16')
print('small-correlation trace bound',tr)
print('uniform exterior HS-square bound',tail)
