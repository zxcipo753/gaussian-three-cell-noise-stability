"""Directed check at rho=7/10, epsilon=2^-18; see the paper for the series."""
from mpmath import iv

iv.dps = 55
R = iv.mpf
Z, O = R(0), R(1)
rho = R(7) / 10
d = 1 - rho**2
eps = O / 2**18
L = 160


def kernel(a, theta):
    return iv.exp(-a * (1 - iv.cos(2 * iv.pi * theta)))


def check_panel_bounds():
    radius = lambda u: iv.sqrt(-2 * iv.ln(1 - u))
    box = lambda lo, hi: R([lo.a, hi.b])
    q = box(radius(O/4), radius(3*O/8))
    f = box(radius(O/2), radius(9*O/16))
    a = rho * q * f / d
    assert a > 1 and a < 2
    pref = iv.exp((rho*q*f - rho**2*(q**2 + f**2)/2)/d)/d
    assert pref > O/4
    upper = iv.exp(rho*f.b**2/(1+rho))/d
    assert upper < 5
    assert kernel(R(2), O/8) - kernel(O, 5*O/16) > O/4
    assert iv.exp(-4)/iv.pi**2 > O/640


def gamma_cdfs(threshold):
    """P(1+l/2,threshold) by positive initialization, then recurrence."""
    starts, values = [], []
    for alpha in [O, 3*O/2]:
        scale = iv.exp(-threshold) * threshold**alpha / iv.gamma(alpha+1)
        term = series = O
        for j in range(1, 121):
            term *= threshold / (alpha+j)
            series += term
        ratio = threshold/(alpha+121)
        assert ratio < 1
        values.append(scale*(series + R([0,1])*term*ratio/(1-ratio)))
        starts.append(scale)
    result = []
    for ell in range(L+1):
        i = ell % 2
        result.append(values[i])
        values[i] -= starts[i]
        starts[i] *= threshold / (2 + R(ell)/2)
    return result


def arc(length, center, m):
    if m == 0:
        return length, Z
    if length == 1 or length == 0:
        return Z, Z
    mag = iv.sin(iv.pi*m*length)/(iv.pi*m)
    phase = 2*iv.pi*m*center
    return mag*iv.cos(phase), mag*iv.sin(phase)


def profiles(m, layout):
    """Each row gives the three complex Fourier coefficients at one shell type."""
    lengths = [(Z,O/2,O/2), (O/2,O/4,O/4), (O,Z,Z)]
    if layout == "sectors":
        lengths = [(O/3,)*3]*3
    centers = [(Z,)*3]*3
    if layout == "connected":
        centers = [(Z,Z,O/2), (-O/4,O/8,3*O/8), (Z,)*3]
    if layout == "fragmented":
        centers = [(Z,Z,O/2), (Z,Z,O/2), (Z,)*3]
    rows = [[arc(p,c,m) for p,c in zip(lens,axes)] for lens,axes in zip(lengths,centers)]
    if m and layout == "fragmented":
        rows[1][0] = tuple(-sum(x) for x in zip(*rows[1][1:]))
    return rows


def dot(row, col):
    return sum(x*u+y*v for (x,y),(u,v) in zip(row,col))


def enclose():
    cuts = [O/2, O/2+eps, 2*O/3+eps/2]
    cdfs = [gamma_cdfs(-iv.ln(1-u)/d) for u in cuts]
    pairs = [(i,j) for i in range(3) for j in range(i+1)]
    radial = [[Z for _ in pairs] for m in range(L+1)]
    odd_weight = iv.pi/4
    for ell in range(L+1):
        c0,c1,c2 = (c[ell] for c in cdfs)
        masses = (c0+c2-c1, c1-c0, 1-c2)
        factor = d*rho**ell
        gram = [(1 if i==j else 2)*masses[i]*masses[j]*factor for i,j in pairs]
        parity = ell%2
        w = O if parity==0 else odd_weight
        for m in range(parity,ell+1,2):
            mult = w*(1 if m==0 else 2)
            radial[m] = [h+g*mult for h,g in zip(radial[m],gram)]
            w *= R(ell-m)/(ell+m+2)
        if parity:
            k = (ell-1)//2
            odd_weight *= (1+R(ell)/2)**2/((k+1)*(k+2))
    vals = {}
    for name in ["aligned", "fragmented", "connected", "sectors"]:
        value = Z
        for m, weights in enumerate(radial):
            coeff = profiles(m, name)
            value += sum(w*dot(coeff[i],coeff[j]) for (i,j),w in zip(pairs,weights))
        vals[name] = value
    tail = d*rho**(L+1)*((L+2)/(1-rho)+rho/(1-rho)**2)
    # Each layout has a nonnegative true tail, at most this common allowance.
    out = lambda a,b: vals[a]-vals[b]+R([-1,1])*tail
    return tail, {key:out(*key.split('-')) for key in [
        'aligned-fragmented','aligned-connected','aligned-sectors','fragmented-sectors','connected-sectors']}


if __name__ == "__main__":
    check_panel_bounds()
    tail, result = enclose()
    assert result["aligned-fragmented"] > 0
    assert result["aligned-fragmented"] < 5*eps**2/4
    assert result["aligned-connected"] > eps/8192
    assert result["aligned-sectors"] < 0
    assert result["aligned-fragmented"] < result["aligned-connected"]/1000
    print("rho=7/10, epsilon=2^-18, L=160, working precision=55 decimal digits")
    print("All inequalities for the compact angular and radial panels passed.")
    print("Absolute error allowance for a stability difference:", tail)
    for key,value in result.items():
        print(key, value)
