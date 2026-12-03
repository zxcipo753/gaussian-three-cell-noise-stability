"""Directed interval checks for the two continuous-control gap arguments."""
import sys
from pathlib import Path
from mpmath import iv

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from heat_check import (R, one, pi, density, normal_cdf, enclose_quantile,
                        diagonal_joint, sector_score, rho)


def result(name, x):
    print(name, x)


beta = R(17)/10
b = beta*iv.sqrt(3)/2
m = diagonal_joint(normal_cdf(b), b, one/2)
z = enclose_quantile(m, "1.16900", "1.16905")
h1 = 3*iv.exp(-3*beta**2/8)*normal_cdf(beta/2)/(2*iv.sqrt(pi))
h2 = h1/3 + (1-normal_cdf(beta))/iv.sqrt(pi)
c1, c2 = iv.sqrt(R(3)/2)*density(z), (1-m)/iv.sqrt(pi)
linear = h1*(c1-h1)+h2*(c2-h2)
trace = c1*c1+c2*c2-h1*h1-h2*h2
assert linear>R(".00050") and trace>R(".00241") and h2>R(".10")
for name, x in [('sector',sector_score()),('p1',m),('normal quantile',z),
                ('dot(H,T-H)',linear),('squared-norm gain',trace)]:
    result(name,x)

# A box of positive Gaussian probability at a deterministic switch time.
# Bounds on p and p2-p3 use |grad pi_i| <= 1/sqrt(2*pi).
d = one/500
mass_error = iv.sqrt(2)*d/iv.sqrt(2*pi)
mm = m + R([-1,1])*mass_error
rr = one/2 + R([-1,1])*d/((1-mm)*iv.sqrt(2*pi))
assert normal_cdf(R("1.177")) > mm and mm>one/2
assert normal_cdf(R(".018")) > rr and 1-normal_cdf(R(".018")) < rr
T2_lo = 3*density(R("1.177"))**2/2 + 2*(1-mm)**2*density(R(".018"))**2
x=beta+R([-1,1])*d
# Each sloping facet has a normal and tangent making angles 30 and 60
# degrees with the x axis. Inputs below are positive on the whole box.
fac = density(iv.sqrt(3)*x/2+R([-1,1])*d/2)*normal_cdf((x.b+iv.sqrt(3)*d)/2)
horizontal = density(R(0))*(1-normal_cdf(x.a))
H2_hi = 5*fac**2+2*horizontal**2+2*fac*horizontal
dtrace = T2_lo-H2_hi
assert dtrace > R(".00058")

lam=one/500
t0=(rho-lam)/(1-lam)
sigma2=t0/(1-t0)
boxprob=4*d*d*iv.exp(-((beta+d)**2+d*d)/(2*sigma2))/(2*pi*sigma2)
# Hermite mass in degrees >=2 is at most 1-||p||^2 for an indicator partition.
tail_cap=1-mm**2-(1-mm)**2/2
payoff=lam*dtrace-lam**2*tail_cap
assert payoff > 0
two_stage=boxprob*payoff
assert two_stage > R("1.6e-13")
for name,x in [('box p1',mm),('box r',rr),('box trace lower expression',dtrace),
               ('box probability lower expression',boxprob),
               ('conditional payoff lower expression',payoff),
               ('HJB gap lower expression, one box',two_stage)]:
    result(name,x)

# Pure smooth-in-state Markov witness in a terminal time window.
rad=R("1e-6"); span=R("1e-18")
linear_lower=linear-66*rad
min_eigen=h2-2*rad
assert min_eigen>1/R(13)
curvature_error=R(82000)*4*span
directional_lower=2*linear_lower-2*curvature_error
assert directional_lower > R(".0008")
time=rho-span
var=time/(1-time)
enter=pi*(rad/8)**2*iv.exp(-(beta+rad/8)**2/(2*var))/(2*pi*var)
exit_upper=14*span/(rad/52)**2
gain=enter*(1-exit_upper)*span*directional_lower
assert enter > R("1e-15") and exit_upper < R(".04") and gain>R("1e-36")
for name,x in [('pure Markov entry probability lower expression',enter),
               ('conditional exit probability upper expression',exit_upper),
               ('pure Markov payoff gain lower expression',gain)]:
    result(name,x)

q=enclose_quantile(2*one/3,".4307272",".4307274")
scalar_upper=3*diagonal_joint(one/3,q,rho)
result('three scalar half-space upper bound',scalar_upper)
