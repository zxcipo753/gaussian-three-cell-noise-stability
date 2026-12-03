# A global centered-arc comparison at correlation one half

**Result.** Let \(p=(p_1,p_2,p_3)\) be any measurable radial profile with values in the probability simplex. Suppose that each color has total planar Gaussian mass \(1/3\). At \(\rho=1/2\), the sum of the three separately centered arc interactions is at most its value on the constant profile \(p_*=(1/3,1/3,1/3)\). Equality requires \(p=p_*\) almost everywhere. The latter profile is attained by the three regular sectors. The proof combines a finite-amplitude angular inequality, Gaussian integration and a directed interval calculation. All numeric estimates used in the proof can be replayed with certify.py.

The natural variable is \(x=r/\sqrt2\). Its marginal law is \(d\nu(x)=2x e^{-x^2}\,dx\), and the assumptions become \(\int p\,d\nu=p_*\). Write \(z(x)=p(x)-p_*\) and \(b=1/3\).

## The two-radius functional

Give the circle \(\mathbb R/\mathbb Z\) normalized uniform measure. Write \(I_p=[-p/2,p/2]\) modulo one. At two radii set
\[
 a=4xy/3,\quad k_a(t)=\exp\{a(\cos(2\pi t)-1)\},\qquad
 E(x,y)=\tfrac43\exp\{-(x^2+y^2)/3+a\}.
\]
Let \(L_a(p,q)\) be the integral of \(k_a(t-s)\) on \(I_p\times I_q\), and \(u_0(a)=\int k_a\). In this convention the angular kernel includes \(e^{-a}\), and its total mass is \(e^{-a}I_0(a)\). Substituting polar coordinates into the joint Gaussian density gives the centered-arc functional
\[
 {\cal U}(p)=\iint E(x,y)\sum_i L_a(p_i(x),p_i(y))\,d\nu(x)d\nu(y).
\]
This functional permits each color to align its arcs separately. Circular rearrangement bounds the original planar agreement by this functional. At the sector partition each color has the same orientation at every radius and equality holds. [Heilman, applied circular rearrangement and Appendix A](https://arxiv.org/html/2608.00333v1)

## A finite-amplitude angular comparison

We seek pairs of functions \(U(a),V(a)\) for which, for every pair \(p,q\) of probability vectors, \(z=p-p_*,w=q-p_*\),
\[
 \sum_i L_a(p_i,q_i)-3L_a(b,b)
 \le U(a)\langle z,w\rangle-aV(a)(|z|^2+|w|^2). \tag{1}
\]

**Outer radial region.** Take \(U=u_0\). The centered convolution with kernel \(k_a-u_0\) is positive semidefinite. Indeed its nonzero Fourier coefficients are nonnegative, as follows by expanding \(e^{a e^{2\pi it}/2}e^{a e^{-2\pi it}/2}\). Its bilinear value on any two arc indicators is therefore bounded by the average of its two diagonal values. It suffices to control the loss on a single sphere, for all values of \(p\).

First consider a uniform angular displacement on \([-h,h]\), \(0<h\le1/2\). The overlap of an arc of length \(p\) with its translate by \(s\) has length \(p-\min(|s|,p,1-p)\). Its average minus \(p^2\) is
\[
 C_h(p)=p(1-p)-h/2+\frac{(h-p)_+^2+(h-(1-p))_+^2}{2h}.
\]
The following inequality includes zero and unit arc lengths:
\[
 3 C_h(b)-\sum_i C_h(p_i)\ \ge\ 2\omega(h)|p-p_*|^2,\qquad
 \omega(h)=
 \begin{cases}(1-3h)/2 & 0<h\le1/3,\\
 1/2-1/(4h) & 1/3<h\le1/2.
 \end{cases} \tag{2}
\]

For \(h\le b\), \((h-p)_+\le3h(b-p)_+\) and the same holds with \(p\) replaced by \(1-p\). With \(s_i=p_i-b\), it remains to bound
\(\sum_i[(-s_i)_+^2+(s_i-b)_+^2]\le(2/3)\sum_i s_i^2\).
If two \(s_i\) are nonnegative, no \(s_i>b\), and the square of their sum is at most twice the sum of their squares. If two are nonpositive, write them as \(-u,-v\) and the third as \(w=u+v\le2b\). The additional term is \((w-b)_+^2\le w^2/4\), and \(2w^2-u^2-v^2\ge w^2\). These inequalities yield the claim after multiplication by 3. Thus the sum of the truncated squares at \(h\) is at most \(6h^2|p-p_*|^2\). Substitution into \(C_h\) proves the first case. For \(h\ge b\), the two truncated squares together are bounded by \((h-p)^2\), with equality at \(p=b\). Hence \(C_h(p)\le(1/(2h)-1)p^2\), with equality at \(b\). Using \(\sum p_i^2=1/3+|p-p_*|^2\) proves the other case.

To integrate (2), view the even decreasing kernel \(k_a\) as a mixture of uniform displacement bands. The mixing density is \(-2h k_a'(h)\,dh\), with an additional uniform-circle term of mass \(k_a(1/2)\). This follows by integrating the band densities \(1/(2h)\) from \(|s|\) to \(1/2\). The uniform-circle term has zero centered interaction. Combining this mixture with the positive semidefinite bound for the *full exponential kernel* gives (1) with
\[
 V_D(a)=\int_0^{1/2} c(h)e^{-a(1-\cos(2\pi h))}\,dh,\qquad
 c(h)=4\pi h\sin(2\pi h)\,\omega(h). \tag{3}
\]
In using (2) inside the mixture we only used diagonal values of the bands.

**Other radii.** A second legitimate choice in (1) is \(U=T,\ V=P\), where, with \(g(v)=e^{-a(1-\cos(\pi v))}\),
\[
 T=\int_0^{2/3}(1+3v/2)g(v)\,dv,\qquad
 P=\tfrac{\pi}{2}\int_0^{2/3}v(1-3v/2)\sin(\pi v)g(v)\,dv.
\]
This is the homogeneous version of Heilman's scalar arc bound summed over colors. Multiplication by \(e^{-a}I_0(a)\) gives our kernel normalization, and integration by parts gives \(P\). For a stronger certificate we can also take
\[
 U=T-2j_1 a e^{-2a},\quad V=P+\tfrac12j_1 e^{-2a},\qquad
 j_1=(9-\sqrt3\pi)/(4\pi^2).
\]
Both are pointwise angular inequalities for every \(a\ge0\). Their application here does not use the radial operator estimate that the source certifies only up to \(\rho=2/5\). [Heilman, Lemma A.2 and Corollary A.3](https://arxiv.org/html/2608.00333v1)

**Verification of the weaker choice.** This suffices for the two-choice certificate on its own. Extend \(g(v)=k_a(v/2)\) evenly with period 2 and write \(W=aP=\tfrac12\int_0^{2/3}(1-3v)g(v)\,dv\), by parts. We have \(T\ge u_0\): under the substitution \(v=2/3+3t^2/4\), the integral of \(g\) on \([2/3,1]\) is bounded by \(\int_0^{2/3}(3t/2)g(t)\,dt\). Also \(T-2W=(9/2)\int_0^{2/3}t g(t)\,dt\ge g(2/3)\).

Set \(F(p,q)=L_a(p,q)-Tpq-W[p(1-p)+q(1-q)]\). On the boundary of the unit square \(F\le0\). In sum and difference coordinates \(s=p+q,d=p-q\), we have \(L_a=G(s)-G(d)\), where \(G(0)=G'(0)=0\) and \(2G''=g\). This follows by integrating the two arc endpoints, or by matching mixed derivatives and the zero boundary values on the axes. At fixed \(s\), for \(0<d\le\min(s,2-s)\),
\[
 \frac{2}{d}\partial_d F=T+2W-\frac1d\int_0^d g(v)\,dv .
\]
This is increasing, so the maximum along the line segment occurs on the diagonal or on the boundary. For \(f(p)=F(p,p)\), direct substitution of the integrals gives \(f(b)=f'(b)=0\), and \(f''(p)=2[g(2p)-T+2W]\). The concavity interval is symmetric about \(1/2\) and contains \(b\). Hence \(f\le0\) there. Convexity on its complementary intervals and the endpoint bounds give the same conclusion throughout. The constant kernel case follows directly. Summing \(F\le0\) over the three colors and subtracting equality at \(p=q=p_*\) proves (1) for \((T,P)\).

## The integral bound for every radial profile

Use the outer choice \((u_0,V_D)\) when \(x,y\ge3/4\). Elsewhere use \((T,P)\) when the smaller coordinate is below \(1/2\) and the larger exceeds \(3/4\), and the strengthened pair otherwise. Boundary conventions on finitely many radii do not affect integration. The second, simpler certificate uses the outer choice when \(x,y\ge5/8\) and \((T,P)\) everywhere else.

In either case let \(K(x,y)=E(x,y)U\) and \(J(x)=\int E(x,y)aV\,d\nu(y)\). Integrate (1) to obtain
\[
 {\cal U}(p)-{\cal U}(p_*)\le
 \sum_i\left(\langle z_i,K z_i\rangle_{L^2(\nu)}
                   -2\int J z_i^2\,d\nu\right). \tag{4}
\]
The mass constraint implies \(\int z_i\,d\nu=0\). Therefore subtracting \(\ell(x)+\ell(y)\) from \(K\), for any bounded \(\ell\), leaves each quadratic form unchanged. Put \(j(x)=J(x)/x\) for \(x>0\). Cauchy–Schwarz on the two-radius product measure gives
\[
 \big|\langle z_i,K z_i\rangle\big|\le H \int J z_i^2\,d\nu,\qquad
 H^2=4\iint_{[0,\infty)^2} \frac{e^{-x^2-y^2}|K(x,y)-\ell(x)-\ell(y)|^2}
                                      {j(x)j(y)}\,dx\,dy . \tag{5}
\]
This step takes place on the entire weighted function space. No interpolation or discretization of \(p\) is involved.

## Certified quadrature and the exterior of the square

The program encloses integrands throughout each panel. It chooses a bounded piecewise constant \(\ell\) to reduce cancellation error in (5). The proof accepts any resulting binary64 values in \([-4,4]\); the numerical algorithm used to choose them requires no accuracy assumption. Set \(\ell=0\) beyond the computed square.

To see that dropping the unintegrated portion in a lower bound for \(j\) is valid, the signed integral (3) needs care. The code certifies \(\int_0^{1/6}c>0.03\) and \(\int_{1/6}^{1/3}c+\int_{1/3}^{1/2}c>0\). The former interval has \(\cos(2\pi h)\ge1/2\). On the remaining intervals the positive part lies at larger cosine than the negative part. Thus \(e^a V_D(a)\ge0.03 e^{a/2}\) for every \(a\ge0\). The other two choices of \(V\) are nonnegative by their integral definitions.

Completing the square gives
\[
 j(x)=\tfrac{32}{9}\int_0^\infty y^2 e^{-(x-2y)^2/3}V\,dy .
\]
For a uniform global floor, \(j(x)\ge2^{-17}e^{-x^2/4}\). For \(x\le4\), restrict \(y\) to \([1/4,1/2]\), so \(V\ge P\). On \(1/6\le v\le1/3\) the defining integral gives \(e^aP\ge\pi/288\). Use \(y^2\ge1/16,\ e^{-4y^2/3}>1/2,\ e^{-x^2/12}>1/5\). For \(x\ge4\), restrict to \(x/4\le y\le x/4+1/2\), so the outer choice applies and \(y^2\ge1\). After inserting \(e^a V_D\ge0.03 e^{a/2}\), the exponent becomes \(-x^2/4-4(y-x/4)^2/3\). These estimates also establish strict positivity for all \(x>0\).

On the square \([0,32]^2\), the scaled kernel has the useful expression
\[
 e^{-(x^2+y^2)/2}K(x,y)
  =\tfrac43 U\exp\{-(x^2+y^2)/6-2(x-y)^2/3\}.
\]
The angular tables enclose positive Laplace integrals separately, using monotonicity in \(a\) to address each whole radial panel. For (3) the negative contribution is subtracted only after enclosure. The radial switch points are panel boundaries. The verifier uses outward binary64 arithmetic for interval operations. Positive sums are padded by a relative \(10^{-11}\) and an absolute \(10^{-299}\), exceeding the sequential error bound with fewer than 10,000 nonnegative terms. The exponential lookup tables and angular trigonometric enclosures can be generated with mpmath.iv or Arb. Only the step-center selection calls ordinary transcendental functions without enclosure.

For the exterior, \(|(4/3)U|\le2\) from the three angular formulas (\(a e^{-2a}\le1\)). The subtracted scaled kernel is bounded by \(10 e^{-(x^2+y^2)/6}\). With the floor for \(j\), the exterior contribution to \(H^2\) is at most
\[
 400\,2^{34}\frac{12}{32}\sqrt{3\pi}\,e^{-32^2/12}
 <7\cdot10^{-25}.
\]
Here the union of the two exterior strips is bounded by their sum, using \(\int_L^\infty e^{-x^2/12}dx\le(6/L)e^{-L^2/12}\).

| Angular choices | Scalar interval backend | Upper bound for \(H^2\), rounded up |
|---|---|---:|
| Three choices, cutoff \(3/4\) | mpmath.iv | 3.738494 |
| Same radial and angular choices | Arb | 3.738817 |
| Two choices, cutoff \(5/8\), finer mesh | mpmath.iv | 3.913882 |

Either construction gives \(H<2\). For the first construction \(H^2<3.739\), so (4) gives in particular
\[
 {\cal U}(p_*)-{\cal U}(p)\ \ge\
 0.066\int J(x)\,|p(x)-p_*|^2\,d\nu(x).
\]
A profile differing from \(p_*\) on positive radial measure has strictly smaller centered-arc upper bound. The sharp endpoint is exactly the agreement probability of the regular sectors, approximately \(0.53463782024013\). The decimal value is for orientation; it plays no role in certification.

## What this establishes

This is a computer-assisted proof of the all-profile comparison at the single correlation \(1/2\). Circular rearrangement transfers it to all measurable balanced partitions of the plane. Together with the known dimension-reduction theorem for three maximizing cells, it also yields the value comparison in every ambient dimension \(n\ge2\) at this correlation. This argument proves uniqueness of the *radial mass profile* in the centered-arc problem. It does not analyze all equality cases of the underlying rearrangement step. [Heilman–Tarter, Theorem 1.9](https://doi.org/10.1017/fms.2021.56)

The preliminary SLSQP searches use genuine finite amplitudes on 6 and 12 equal-Rayleigh-mass annuli, starting with monochromatic shells. Their values are independent diagnostics. They are not used to bound the supremum.

## Replay

From this directory, with Python 3.13.5, NumPy 2.4.6, mpmath 1.3.0 and IEEE binary64 arithmetic:

~~~sh
python3 -B certify.py
python3 -B certify.py --basic
# Optional second transcendental backend, python-flint 0.9.0
python3 -B certify.py --arb
~~~

The three output records are sharp-check.txt, basic-check.txt and arb-check.txt. The latter backend shares the radial enclosure code. The bound is a directed numerical certificate with an analytic tail estimate. The entire Gaussian calculation has not been formalized in Lean.

SmallBandwidth.lean proves (2) for all admissible bandwidths and all sorted probability triples, including the boundary cases. Both sides are symmetric in the three colors. The Lean 4.33.1 / Mathlib v4.33.1 kernel returned exit status 0; both printed axiom lists are exactly propext, Classical.choice and Quot.sound. Replay with lake env lean followed by the absolute file path in a matching Mathlib environment. The output is in lean-check.txt.
