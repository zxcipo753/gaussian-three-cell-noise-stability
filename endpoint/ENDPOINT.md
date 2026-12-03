# Angular compatibility and the small-noise endpoint for three balanced cells

The previously certified unrestricted range is \(0<\rho\le0.57020\) in every \(n\ge2\). At \(\rho=0\) agreement is identically \(1/3\). Its source, input tables, receipts, and accompanying research files are in a read-only 124-file snapshot. Its two manifests cover the archive and the individual members. No older parameter box was refined in this investigation. [Frozen archive](../frozen/k3-through-0.57020.tar.gz) · [Archive hash](../frozen/SHA256SUMS) · [Member hashes](../frozen/SNAPSHOT.sha256)

**Endpoint obstruction.** There exists an explicit, exactly balanced radial mass profile for which the *exact individually aligned arc functional* exceeds the sector stability at every \(0.99997\le\rho<1\). This inequality compares the sum of three individual set stabilities; the three aligned sets overlap. A genuine partition with the same profile has the opposite sign sufficiently close to one. The issue is already present in the leading Gaussian perimeter coefficient.

**Angular bound.** When the larger distinguished color occupies one arc and the other two arcs have equal lengths, there is a sharp two-radius upper bound with an explicit positive integral subtracted from the separate-arc sum. The target slice can be an arbitrary measurable partition of the prescribed lengths. The bound is exact simultaneously at all radius pairs in the class where the slices have this three-arc geometry. A fragmented source example shows where this hypothesis enters.

## Why the quadratic estimate loses a full noise scale

Normalize the angle to the unit circle, put \(b=1/3\), and let \(k_a(t)=\exp[-a(1-\cos(2\pi t))]\), \(u_0(a)=\int_{\mathbb T}k_a\). For physical radii \(r,s\), \(a=\rho rs/(1-\rho^2)\). Write \(L_a(p,q)\) for the interaction of aligned arcs of lengths \(p,q\).

For the diagonal pair \(p=q=(0,1/2,1/2)\), the excess of the three self-overlaps over the regular sectors at a displacement of circular distance \(t\) is \(3\min(t,b)-2t\). On \(0\le t\le b\) this is \(t\), and it is nonnegative everywhere. Since \(\|p-b\mathbf1\|^2=1/6\), a uniform scalar upper bound of the form \(U z\cdot w-aV(\|z\|^2+\|w\|^2)\) necessarily satisfies
\[
 \frac{U-2aV}{u_0}\ge 6\,\mathbb E_{k_a/u_0}[3\min(|t|,b)-2|t|]
 =\frac{6}{\pi\sqrt{2\pi a}}+O(a^{-3/2}).
\]
The last step rescales the angular displacement by \(2\pi\sqrt a\); the part outside a fixed neighborhood of zero is exponentially small. Thus inserting the worst diagonal coefficient into an upper bound for *every* angular profile transports a real gain of a missing-color profile to profiles which need not have a missing color. If \(p_i\in[\epsilon,1-\epsilon]\), Taylor's formula for \(F(v)=L_a(v,v)\), \(F''(v)=2k_a(v)\), instead gives a diagonal excess at most \(e^{-a(1-\cos(2\pi\epsilon))}\|p-b\mathbf1\|^2\).

In the frozen calculation, polarizing the scalar majorant splits its integrated value on a test \(h\) into a diagonal term with coefficient \(U-2aV\) and a radial Dirichlet term. On a compact annulus the diagonal loss is of order \(\sqrt{1-\rho^2}\). The first nonconstant radial Laguerre mode \(h=r^2/2-1\) has eigenvalue \(\rho^2\). For the three pairs, \(U\le2u_0\), and its Dirichlet contribution is at most \(2(1-\rho^2)\) in the variance-one normalization. The frozen report gives a uniform lower bound using this test. Replacing the Hilbert–Schmidt estimate by the exact spectrum therefore cannot repair these three majorants. The frozen bracket for their continuous reach is \([0.57020,0.57111)\); the upper test point certifies failure, without identifying the exact first failure.

## An exactly balanced profile below the sector perimeter after individual alignment

Use physical Gaussian radius \(r\), whose law is \(r e^{-r^2/2}dr\). Fix \(R=1/50\), define
\[
 M=e^{-R^2/2}-R\int_R^\infty e^{-r^2/2}\,dr,\qquad C=\frac{1}{3M},
 \quad p(r)=C(1-R/r)_+ .
\]
Take the three slice fractions \(p_1=p,\ p_2=p_3=(1-p)/2\). Set \(p(0)=0\). Integrating \(p\) against the radial law gives \(1/3\) exactly and the other two averages follow. The formula gives \(0<C<1\). For each label define \(B_i\) by taking its centered arc at every radius. Then the exact aligned functional is \(\mathcal U_\rho=\sum_i\langle1_{B_i},P_\rho1_{B_i}\rangle\). This is an identity obtained by conditioning on the two radii. Independently rotating each entire set changes none of these three terms.

Let \(P_\Sigma\) denote the **sum** of individual Gaussian perimeters using ambient density \((2\pi)^{-1}e^{-r^2/2}\). Write \(I_R=\int_0^R e^{-r^2/2}dr,\ \beta=\pi C\), and
\[
 J(\lambda)=\int_R^\infty e^{-r^2/2}\left(\sqrt{1+(\lambda R/r)^2}-1\right)\,dr .
\]
Inside \(R\), the first set is empty and the other two have two boundary rays apiece. Outside \(R\), a centered arc with fraction \(v(r)\) has two interfaces with line element \(\sqrt{1+(\pi r v')^2}\,dr\). At \(R\) the arcs are continuous in length and the interfaces meet at points; there is no circular boundary segment. The oriented half-plane rays through the origin also give no point mass of perimeter. Thus
\[
 G=P_\Sigma(\Theta)-P_\Sigma(B)=\pi^{-1}[I_R-J(\beta)-2J(\beta/2)] .
\]
The term \(I_R/\pi\) is the perimeter saved by losing one color on the inner disk. From \(\sqrt{1+s}-1\le s/2\), \(J(\lambda)\le R\lambda^2/2\). Also \(M\ge1-R^2/2-R\sqrt{\pi/2}\). These give the elementary bound
\[
 G\ge\frac R\pi\left[e^{-R^2/2}-
 \frac{3\pi^2}{4(3(1-R^2/2-R\sqrt{\pi/2}))^2}\right]>0.0008539 .
\]
A tighter directed calculation substitutes \(v=R/r\) into \(J\) and encloses
\[
 R\int_0^1 e^{-R^2/(2v^2)}\frac{\lambda^2}{1+\sqrt{1+\lambda^2v^2}}\,dv
\]
on 1,024 intervals, including the endpoint \(v=0\) by its limit. It gives \(0.00130380<G<0.00130998\).

There is a canonical genuine tiling with these fractions. Its three interfaces outside \(R\) have angles \(\pi,\ \pi p(r),\ -\pi p(r)\). Inside \(R\) there are two interfaces. The corresponding gain is \(G_{\rm tile}=\pi^{-1}[I_R-2J(\beta)]\), which lies between \(-0.00025796\) and \(-0.00024943\). Consequently the fixed-profile limits of stability excess divided by \(\sqrt{1-\rho^2}\) have opposite signs. By the single-set finite-perimeter limit their values are respectively \(G/\sqrt{2\pi}\in(0.00052014,0.00052261)\) and \(G_{\rm tile}/\sqrt{2\pi}\in(-0.00010291,-0.00009950)\). [Directed perimeter bounds](perimeter-check.txt) · [Single-set OU perimeter limit](https://www.sciencedirect.com/science/article/abs/pii/S0007449721001469)

### An explicit interval of failure

Here is a finite-correlation estimate that avoids an unknown small-noise remainder. Let \(\alpha=\arccos\rho\), \(d=1-\rho^2\). For a finite-perimeter Gaussian set of the type above,
\[
 \gamma(B)-\langle1_B,P_\rho1_B\rangle\le\alpha P_\gamma(B)/\sqrt{2\pi}.
\]
Indeed, run \(Z_t=X\cos t+G_0\sin t\), \(0\le t\le\alpha\), with \(X,G_0\) independent standard Gaussians. The position and derivative are independent standard Gaussians for each \(t\). Integrate \(|\nabla f(Z_t)\cdot Z'_t|\) and use smooth approximation of the indicator in Gaussian BV. The one-sided probability is half the expected absolute indicator difference.

For the sectors, put \(Y=Z_\alpha\) and regard \(X,Y\) as complex coordinates. The signed angular motion has constant sign almost surely, because \(\det(Z_t,Z'_t)=\det(X,G_0)\). The sweep is the shorter angular separation \(\Delta=|\arg(Y/X)|<\pi\); indeed \(Z_t=[\sin(\alpha-t)X+\sin(t)Y]/\sin\alpha\) stays in the cone between the two rays. The expected absolute angular speed is \(\mathbb E|N(0,1)|\,\mathbb E(1/|X|)=1\). The starting orientation is uniform independently of \(Y/X\). The number of boundary crossings has conditional mean \(3\Delta/(2\pi)\), is at most two, and the endpoints disagree exactly when there is at least one crossing. Hence
\[
 1-S_\rho(\Theta)=\frac{3\alpha}{2\pi}-
                   \mathbb E(3\Delta/(2\pi)-1)_+ .
\]
The correction is at most \(d/16\) for \(\rho\ge0.9\). In fact \(G_0/X\) has plane density \(1/[\pi(1+|z|^2)^2]\) by the substitution \(G_0=zX\), of Jacobian \(|X|^2\). It follows that \(Y/X\) has density \(d/[\pi(d+|z-\rho|^2)^2]\). On \(2\pi/3\le|\arg z|\le\pi\), its radial integral after removing the factor \(d/\pi\) is at most
\[
 \int_0^\infty\frac{u\,du}{(1+u^2+\rho u)^2}
 \le \frac15 +\frac{3/10}{(1+0.9\cdot2/5)^2}<\frac38 .
\]
For the inequality, the integral of \(u/(1+u^2)^2\) on \([1/2,2]\) is \(3/10\), and \(u/(1+u^2)\ge2/5\) there. The angular integral of \((3t/(2\pi)-1)_+\) on \([0,\pi]\) is \(\pi/12\). Including both signs yields \(d/16\).

Since \(P_\Sigma(\Theta)=3/\sqrt{2\pi}\), we obtain
\[
 \mathcal U_\rho-S_\rho(\Theta)\ \ge\
    \alpha G/\sqrt{2\pi}-d/16 .
\]
For \(\rho\ge0.99997\), one has \(\alpha<1/125\) and \(d=\sin^2\alpha\le\alpha^2\). The directed bound gives
\[
 \boxed{\mathcal U_\rho-S_\rho(\Theta)>0.00002014\,\arccos\rho,\quad
          0.99997\le\rho<1 .}
\]
Any proof that first replaces the partition by its exact individual aligned-arc functional and then compares that functional to the sectors for all balanced profiles would contradict this estimate. The joint angular geometry discarded by this operation matters even in the leading small-noise coefficient.

## A sharp angular comparison retaining the common tiling

Write \(p\) and \(q\) for the distinguished fractions at the two radii. The other two fractions are equal at each radius. Put \(A_a(p,q)=L_a(p,q)+2L_a((1-p)/2,(1-q)/2)\), the separately aligned sum. Suppose \(p\ge q\) and the source circle is a tiling by three connected arcs of fractions \(p,(1-p)/2,(1-p)/2\). The target can be any measurable partition with the three corresponding \(q\)-fractions. With \(w=(p-q)/2,\ m=(1-p)/2\), its joint three-color agreement against \(k_a\) is at most
\[
 \boxed{A_a(p,q)-
 2\int_0^w\min(t,w-t)\,[k_a(t)-k_a(m+t)]\,dt .}                 \tag{1}
\]
The same-axis canonical tiling attains (1). When both slices are of this type, interchange them if necessary and take \(w=|p-q|/2,\ m=(1-\max(p,q))/2\).

**A sharp formula for any fixed source.** If the angular source sets are arbitrary measurable \(E_i\), let \(s_i=k_a*1_{E_i}\). The best response with prescribed target masses \(q_i\) has the exact value
\[
 \sup_{\text{target partition }(F_i),\,|F_i|=q_i}\ \sum_i\int_{F_i}s_i
   =\min_{\lambda\in\mathbb R^3}
          \left\{q\cdot\lambda+\int_{\mathbb T}\max_i(s_i-\lambda_i)\right\}.  \tag{2}
\]
For the upper bound use the one-label rule pointwise. For the reverse direction permit fractional selectors \(b_i\ge0,\ \sum b_i=1\) at first. Their constrained maximum is attained by weak-star compactness and is concave in the mass vector. At an interior mass vector its graph has a supporting affine upper bound of slope \(\lambda\); taking the unconstrained supremum after subtracting the mass price yields the right side of (2). A maximizing selector can assign positive weight only to labels attaining the pointwise maximum. On each of the finitely many measurable regions with a fixed set of tied maximizing labels, split that region into subsets with measures equal to the integrals of the corresponding selectors there. Nonatomicity permits the split, which preserves both mass and priced objective. Zero-mass target colors may be removed and given an arbitrarily large finite price. This proves (2). The scores contain the shapes and relative positions of the actual source cells. Even (2) is only a pairwise bound when target choices for different pairs of radii must come from one partition.

**Optimal target assignment.** Orient the distinguished source arc about zero and let color 2 occupy \([p/2,1/2]\), color 3 its reflection. Let \(s_i\) be the convolution of its indicator with \(k_a\). For any source and real multipliers \(\lambda_i\), the assignment upper bound is \(\sum_i q_i\lambda_i+\int\max_i(s_i-\lambda_i)\). This follows pointwise from the one-label condition on the target. For the displayed source, \(s_2\ge s_3\) on \([0,1/2]\) by reflecting the integration variable: \(\cos 2\pi(\theta-t)\ge\cos 2\pi(\theta+t)\) for \(0\le\theta,t\le1/2\). Write \(c=(1+p)/4\). The score \(s_1\) decreases on the upper half, while \(s_2\) increases up to its center \(c\) and is symmetric about \(c\). These monotonicities follow by differentiating the arc integral at its two endpoints. The gain \(D=s_1-s_2\) decreases on \([0,c]\). For \(\theta\in[c,1/2]\), \(s_2(\theta)\ge s_2(1/2)=s_2(p/2)\) and \(s_1(\theta)\le s_1(p/2)\). Thus \(D(\theta)\le D(p/2)\le D(q/2)\) there. Take \(\lambda_1=D(q/2),\lambda_2=\lambda_3=0\). The centered distinguished target arc and the adjacent half-side arcs attain the pointwise maximum; reflection gives the lower half. This also handles ties, and the extreme lengths follow by continuity or direct evaluation.

**Size of the correction.** For one of the side colors let \(b_1\ge b_2\) be its two lengths and \(h=(b_1-b_2)/2,\ s=(b_1+b_2)/2\). The optimal tiled placement keeps one endpoint fixed, so the centers are displaced by \(h\). Let \(F(u)\) be the bilinear arc interaction at displacement \(u\). Differentiation at the endpoints gives
\[
 -F''(u)=k_a(u+h)+k_a(u-h)-k_a(u+s)-k_a(u-s).
\]
Using \(F'(0)=0\) and integrating on \([0,h]\) with weight \(h-u\) gives
\(F(0)-F(h)=\int_0^{2h}\min(t,2h-t)[k_a(t)-k_a(b_2+t)]dt\).
The distinguished arcs stay aligned; the two side colors give (1). As \(m+t\le1/2\), the integrand is nonnegative.

For \(w=\eta/\sqrt a\) with fixed \(\eta>0,\ m\ge m_0>0\), the correction in (1) **divided by \(u_0\)** equals
\[
 \frac{2\sqrt{2\pi}}{\sqrt a}
 \int_0^\eta\min(v,\eta-v)e^{-2\pi^2v^2}\,dv+O(a^{-3/2}).
\]
This follows by rescaling in the finite integral and expanding the cosine. The second exponential is uniformly small. This is the same order as the missing-color diagonal gain. In (1) the correction depends on the two actual slice lengths and vanishes for identical lengths; the comparison holds at finite amplitude.

**Why this does not yet reduce arbitrary partitions to arcs.** Take endpoint fractions \(q=0,\ p=1/2\). At the \(q\)-radius use two semicircles centered at 0 and \(1/2\). At the \(p\)-radius put colors 2 and 3 on the quarter-circles with the same centers, and give their two-arc complement to color 1. At that pair of radii, both contributing colors achieve their separate aligned maxima exactly; color 1 contributes zero. In contrast, (1) has a strictly positive subtraction for these lengths when \(a>0\). This example rules out applying that subtraction to arbitrary measurable source slices merely on the basis of their masses. A global argument can still charge fragmentation at other pairs of radii, notably in the self-interactions of color 1.

## Three prescribed correlations

For a finite-amplitude test with certified signs, use a disk of radial probability \(1/3\) and its complementary annulus. Their distinguished fractions are respectively 0 and \(1/2\). The other two fractions are equally split. This makes the total mass of every color exactly \(1/3\). The numbers below are rigorous outward decimal bounds for *agreement minus sector agreement*. The coupled column is the attained optimum among connected-arc slices with this profile. The centered column also bounds arbitrary measurable slices with that fixed profile.

| \(\rho\) | Exact individually aligned excess | Joint-tiling excess |
|---|---:|---:|
| 0.70 | \([-0.034437,-0.034436]\) | \([-0.046958,-0.046957]\) |
| 0.85 | \([-0.035325,-0.035324]\) | \([-0.048373,-0.048372]\) |
| 0.95 | \([-0.029403,-0.029398]\) | \([-0.036283,-0.036278]\) |

**Verification.** Put \(t=r^2/2,\ T=\log(3/2),\ d=1-\rho^2\). For angular Fourier index \(m\ge0\), expanding \(I_m(2\rho\sqrt{ts}/d)\) in the polar joint density \(d^{-1}e^{-(t+s)/d}\) gives terms indexed by \(l=2k+m\). Their common coefficient is
\[
 d(2-\mathbf1_{m=0})\rho^l W_{lm},\quad
 W_{lm}=\frac{\Gamma(1+l/2)^2}{k!(k+m)!}\le1 .
\]
The inequality is gamma log-convexity. The remaining factor for an individual color is \(|P b_{\rm in}+(1-P)b_{\rm out}|^2\), where \(P\) is the normalized lower incomplete gamma function at \((1+l/2,T/d)\). Here \(b\) is the arc Fourier coefficient \(\sin(\pi m p)/(\pi m)\) times its rotation phase, with constant coefficient \(p\). Thus these computations have no radial integration mesh. For a fixed \(l,m\), the sum over colors lies in \([0,1]\), since each Fourier modulus is at most its convexly averaged mass. The difference from the sector reference therefore has absolute value at most 1. With multiplicities there are \(l+1\) modes, giving the full tail after \(L\)
\[
 d\,\rho^{L+1}\left((L+2)/(1-\rho)+\rho/(1-\rho)^2\right).
\]
point_certificate.py uses \(L=384\), outward mpmath intervals, a positive series with geometric remainder for the first two incomplete gamma values, and the standard incomplete gamma recurrence for the rest. The largest tail bound is \(2.095\cdot10^{-6}\). A [separate numerical check](crosscheck.txt) directly integrated overlaps of shifted circular intervals in the angle and the two radii. [Interval log](point-certificate.txt)

For the *same smooth profile* used in the endpoint obstruction, the refined floating-point values (centered, tiled) at the three points are \((-1.65731,-2.53959)\cdot10^{-5}\), \((-1.20723,-2.41042)\cdot10^{-5}\), and \((-0.202692,-1.73517)\cdot10^{-5}\). These diagnose its behavior at the requested points; the finite interval near 1 was proved by the perimeter and crossing bounds. Additional finite-amplitude trials optimized a piecewise-linear distinguished fraction with a prescribed empty or full core at the same three correlations. The recorded trials kept the sector ahead, with no inference about unrestricted maximizers. [Smooth-profile comparison](smooth-three-points.txt) · [Finite-amplitude optimization](coupled-test.txt)

## What a multi-bubble bridge would need

Milman–Neeman identify the least-perimeter true cluster and its equality cases. For a fixed balanced finite-perimeter competitor strictly outside the sector orbit, the first-order perimeter limit gives a sector advantage sufficiently close to one, with the neighborhood potentially depending on that competitor. Heilman's Example 1.13 gives a negative deficit proportional to \(\sqrt{1-\rho^2}\,\mathrm{dist}(A,\Theta)^4\) alongside an \(o(\sqrt{1-\rho^2})\) remainder. Remark 1.12 expresses the remainder using normals of the competitor. Along a sequence of nonsector candidates tending to the sector orbit, a remainder small only relative to \(\sqrt{1-\rho^2}\) can dominate the negative term. One sufficient upgrade would control the remainder below the quantitative deficit on all possible maximizers, uniformly in \(\rho\). A rigidity result for such near-maximizers could serve the same purpose. [Milman–Neeman](https://arxiv.org/abs/1805.10961) · [Heilman, Corollary 1.11, Remark 1.12 and Example 1.13](https://link.springer.com/article/10.1007/s00526-026-03408-z)

A direct uniform substitution of the *full perimeter deficit* for the finite-noise deficit also encounters a simple obstruction. Twist all three sectors by a common angle \(\epsilon\sin(Nr)\) on \(1<r<2\), using a smooth cutoff equal to one on a subannulus. Every circle remains balanced. The Gaussian symmetric difference from the sectors is \(O(\epsilon)\), so the stability difference is \(O(\epsilon)\) at every correlation, by the two-indicator telescoping inequality. The perimeter of the twisted interfaces grows at least on the order of \(\epsilon N\) on the subannulus. One can take \(\epsilon\ll\sqrt{1-\rho^2}\) and \(N\) arbitrarily large. Any argument comparing a perimeter surplus to finite noise must restrict or regularize the competitors or use a weaker deficit.

The current work gives a sharp angular result for a subclass and a uniform endpoint obstruction for the unrestricted independent-alignment route. It supplies neither an unrestricted theorem at the three tested correlations nor a balanced partition beating the sectors. The near-one theorem for genuine partitions remains open here.

## Replay

From this directory, using Python with mpmath 1.3.0, NumPy and SciPy:

~~~sh
python3 -B perimeter.py
python3 -B point_certificate.py
python3 -B crosscheck.py
python3 -B prototype.py
python3 -B coupled_test.py
(cd ../frozen && shasum -a 256 -c SHA256SUMS)
~~~
