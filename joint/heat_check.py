"""Outward enclosures for one balanced Gaussian T partition at rho = 7/10."""
from mpmath import iv

iv.dps = 45
R = iv.mpf
one = R(1)
pi = iv.pi
rho = R(7) / 10
panels = 2048


def density(x):
    return iv.exp(-x*x/2)/iv.sqrt(2*pi)


def normal_cdf(x):
    """Taylor remainder for exp(-u) integrated on [0,x], 0 <= x <= 3."""
    assert x >= 0 and x <= 3
    term = total = one
    for k in range(1, 61):
        term *= -x*x/(2*k)
        total += term/(2*k+1)
    remainder = abs(term)*x*x/(2*61*123)
    return one/2 + x*(total + R([-1,1])*remainder)/iv.sqrt(2*pi)


def enclose_quantile(p, lo, hi):
    a,b = R(lo),R(hi)
    assert normal_cdf(a) < p and p < normal_cdf(b)
    return R([a.a,b.b])


def diagonal_joint(marginal, threshold, correlation):
    """Plackett integral for equal Gaussian thresholds, integrated in arcsin(r)."""
    angle = iv.atan2(correlation,iv.sqrt(1-correlation**2))
    step = angle/panels
    def integrand(theta):
        return iv.exp(-threshold**2/(1+iv.sin(theta)))
    mid = sum(integrand(step*i) for i in range(1,panels))
    # Monotone in theta. All operations enclose intervals, including endpoints.
    lower = step*(mid+integrand(R(0)))
    upper = step*(mid+integrand(angle))
    return marginal**2 + R([lower.a,upper.b])/(2*pi)


def sector_score():
    def asin(x):
        return iv.atan2(x,iv.sqrt(1-x*x))
    return one/3 + 3*((pi/2+asin(rho))**2-(pi/2-asin(rho/2))**2)/(4*pi**2)


if __name__ == "__main__":
    # Translate the reference tripod by 3 along its first vertex axis.
    k = 3*iv.sqrt(3)/2
    p = diagonal_joint(normal_cdf(k),k,one/2)
    z = enclose_quantile(p,"2.3688","2.3690")
    h1 = 3*iv.exp(-R(27)/8)*normal_cdf(R(3)/2)/(2*iv.sqrt(pi))
    h2 = h1/3 + (1-normal_cdf(R(3)))/iv.sqrt(pi)
    m1 = iv.sqrt(R(3)/2)*density(z)
    m2 = (1-p)/iv.sqrt(pi)
    axial, transverse = m1**2-h1**2, m2**2-h2**2
    trace_gap = axial + transverse
    perimeter_slack = h1+h2-m1**2/h1-m2**2/h2
    assert axial > 0 and transverse < 0
    assert trace_gap > R("0.000070") and trace_gap < R("0.000074")
    assert perimeter_slack > 0
    c = enclose_quantile(2*one/3,"0.4307272","0.4307274")
    upper_joint = diagonal_joint(one/3,c,rho)
    same_sign = one/2+iv.atan2(rho,iv.sqrt(1-rho**2))/pi
    score = upper_joint + (upper_joint+one/3)*same_sign
    ref = sector_score()
    assert R("0.63070") < score and score < R("0.63073")
    assert R("0.63978") < ref and ref < R("0.63979")
    # A balanced law of probability vectors testing the scalar bound alone.
    # It is a moment example. Only the T partition above is a Gaussian competitor.
    m = R(79)/100
    assert normal_cdf(R("0.82")) > m
    lower_profile = iv.sqrt(R(3)/2)*density(R("0.82"))+(1-m)/iv.sqrt(pi)
    benchmark = 3*iv.sqrt(1-rho)/(2*iv.sqrt(pi))
    collision = m**2+(1-m)**2/2
    assert lower_profile > benchmark and collision > ref
    for name, value in [
        ("rho",rho), ("conditional mass",p), ("quantile",z),
        ("parallel excess",axial), ("perpendicular excess",transverse),
        ("isotropic trace excess",trace_gap), ("perimeter metric slack",perimeter_slack),
        ("T partition agreement",score), ("three-sector agreement",ref),
        ("scalar-law profile lower bound",lower_profile),
        ("scalar-law benchmark",benchmark), ("scalar-law agreement",collision),
    ]:
        print(name, value)
