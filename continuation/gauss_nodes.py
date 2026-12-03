"""Certify Gauss nodes by disjoint sign-changing rational brackets, and weights by recurrence."""
from mpmath import iv
import numpy as np
from scipy.special import roots_legendre
iv.dps=60
def leg(n,x):
    p,q=iv.mpf(1),x
    for k in range(1,n):
        p,q=q,((2*k+1)*x*q-k*p)/(k+1)
    return p,q
with open('gauss.bin','wb') as f:
    for n in (5,6,7,8):
        previous=-1.0
        for guess in roots_legendre(n)[0]:
            lo=float(guess)-1e-14;hi=float(guess)+1e-14
            assert previous<lo<hi<1
            previous=hi
            assert leg(n,iv.mpf(lo))[1]*leg(n,iv.mpf(hi))[1]<0
            x=iv.mpf([lo,hi]);p,q=leg(n,x)
            w=2*(1-x*x)/(n*(p-x*q))**2
            np.array([lo,hi,np.nextafter(float(w.a),-np.inf),np.nextafter(float(w.b),np.inf)]).tofile(f)
