"""Outward interval Fourier--Bessel proof for one balanced two-annulus profile.
Only three correlations are used. The scalar tail is uniform over all arc phases.
"""
from mpmath import iv
iv.dps=55
R=iv.mpf
one=R(1)
def sinpi(x): return iv.sin(iv.pi*x)
def cospi(x): return iv.cos(iv.pi*x)
def coef(p,m):
    return p if m==0 else sinpi(m*p)/(iv.pi*m)

def angular(m,tiled):
    inside=[R(0),one/2,one/2];outside=[one/2,one/4,one/4]
    centers0=[R(0),one/4,-one/4];centers1=[R(0),3*one/8,-3*one/8]
    c0,c1,c2=R(0),R(0),R(0)
    for i in range(3):
        u=coef(inside[i],m);v=coef(outside[i],m)
        cross=u*v*(cospi(2*m*(centers0[i]-centers1[i])) if tiled else 1)
        c0+=v*v
        c1+=2*(cross-v*v)
        c2+=u*u+v*v-2*cross
    return c0-3*coef(one/3,m)**2,c1,c2

def enclose(rho,L=384):
    d=1-rho**2;A=iv.ln(one*3/2)/d
    angular_data=[[angular(m,tiled) for m in range(L+1)] for tiled in [False,True]]
    # P(alpha,A) = e^-A A^alpha/Gamma(alpha+1) times a positive series.
    P=[];next_mass=[]
    for alpha in [one,3*one/2]:
        start=iv.exp(-A)*A**alpha/iv.gamma(alpha+1)
        term=total=one
        for j in range(1,121):
            term=term*A/(alpha+j);total+=term
        ratio=A/(alpha+121); assert ratio<1
        err=term*ratio/(1-ratio)
        P.append(start*(total+R([0,1])*err));next_mass.append(start)
    diff=[R(0),R(0)];odd_weight=iv.pi/4
    for l in range(L+1):
        parity=l%2;p=P[parity];p2=p*p
        factor=d*rho**l
        weight=one if parity==0 else odd_weight
        for m in range(parity,l+1,2):
            v=factor*weight*(1 if m==0 else 2)
            for j in range(2):
                f,g,h=angular_data[j][m]
                diff[j]+=v*(f+g*p+h*p2)
            weight=weight*(l-m)/(l+m+2)
        alpha=one+R(l)/2
        P[parity]=p-next_mass[parity]
        next_mass[parity]*=A/(alpha+1)
        if parity:
            k=(l-1)//2
            odd_weight*=alpha**2/((k+1)*(k+2))
    tail=d*rho**(L+1)*((L+2)/(1-rho)+rho/(1-rho)**2)
    return [v+R([-1,1])*tail for v in diff],tail

if __name__=='__main__':
    for rho in ['.70','.85','.95']:
        bounds,tail=enclose(R(rho))
        assert bounds[0]<0 and bounds[1]<bounds[0]
        print('rho',rho,'centered',bounds[0],'coupled',bounds[1],'tail upper',tail.b,flush=True)
