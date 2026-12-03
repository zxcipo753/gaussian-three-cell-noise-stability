# The balanced start has a strict gap in the exact first-moment control problem

At \(\rho=7/10\), a feedback using only four ordinary Gaussian partitions has terminal payoff strictly greater than \(S_\rho(\Theta)+2.74\,10^{-8}\). All diffusion matrices belong to the exact feasible moment set at the current mass. The numerical optimum of the unrestricted control problem is about \(0.64108\), compared with \(S_\rho(\Theta)=0.63978254733038815738\ldots\). The proof of the sign uses no finite-difference error estimate. The unrestricted numerical optimum and its continuum maximizing policy have not been certified. The construction concerns the mass-state control problem. Its controls can change the conditional partition along a path.

## Exact first-moment controls

Let \(E=\mathbf1^\perp\subset\mathbb R^3\) with its inherited metric, \(b=(1,1,1)/3\), and identify the vertices \(e_i-b\) with \((\sqrt{2/3},0),(-1/\sqrt6,1/\sqrt2),(-1/\sqrt6,-1/\sqrt2)\). For \(G\sim N(0,I_2)\) the rows of \(M\) are \(\mathbb E[G\,1_{A_i}]\), which sum to zero. Output in orthonormal \(E\)-coordinates gives the equivalent two-by-two matrix. Taking the row span in input space, conditioning, and purifying shows that the same covariances suffice in every input dimension \(n\ge2\).

Allowing a measurable simplex-valued label \(f(G)\) makes the set at each fixed \(p=\mathbb Ef\) compact and convex by weak-star compactness. A deterministic labeling realizes the same finite list of mass and moment integrals by purification for a finite action set on atomless Gaussian space. For a price matrix with rows \(B_i\), the exact support function is
\[
h_p(B)=\inf_\lambda\left\{p\cdot\lambda+\mathbb E\max_i(B_i\cdot G-\lambda_i)\right\}.
\]
Indeed, the right side majorizes every labeling. For interior masses the offsets are coercive modulo constants, since \(\max_i(-\lambda_i)+p\cdot\lambda\) is positive on the unit sphere modulo constants. At a minimum the subgradient condition assigns ties to obtain precisely \(p\). Normal directions of a noncollinear score triangle give three concurrent rays after fitting the offsets. Collinear distinct scores give strips. Coincident scores allow ties, with limiting fan shapes relevant to the numerical controls. The exact set satisfies the row bounds \(|M_i|\le I(p_i)\), \(I=\phi\circ\Phi^{-1}\), and the perimeter-metric trace bound of [the heat-flow note](../heat-flow.md). For a positive semidefinite Hessian the optimized quadratic is convex in \(M\), and its maximum can be approached by exposed points. Generic exposing prices give the linear partitions above by uniqueness and approximation. [Dvoretzky, Wald and Wolfowitz, purification theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC1063176/)

## A Markov feedback with a certified gain

Write \(\lambda(t)=(\rho-t)/(1-t)\). At masses \(p\), let \(H\) be the moment of the translated equiangular tripod, with shift \(z(p)\) specified by its masses \(\pi(z)=p\). The inverse is smooth because \(D\pi\) is positive definite, and the Gaussian-smoothed maximum minus \(p\cdot z\) is coercive. Let \(T_j\) first isolate color \(j\) by a half-space, then split its complement by a perpendicular half-space. For \(j=1\) put \(m=p_1,\ r=p_2/(1-m)\). In barycentric rows the matrix is
\[
T_1=\begin{pmatrix} I(m)&0\\-rI(m)&(1-m)I(r)\\
-(1-r)I(m)&-(1-m)I(r)\end{pmatrix}.
\]
The other matrices are obtained by relabeling. Let \(V_F(t,p)\) be the exact Gaussian agreement at correlation \(\lambda(t)\) of the member of family \(F\) with these masses. Each family is closed under translation and positive scalar rescaling of the input. Consequently, following its conditional first moments gives
\[
(\partial_t+\mathcal L_F)V_F=0,\qquad
\mathcal L_F u=\frac{M_F M_F^\top:D^2u}{2(1-t)},\qquad V_F(\rho,p)=\|p\|^2.
\]
This also follows directly by conditioning two Gaussian endpoints on their shared Brownian observation. The values are smooth on the interior by differentiation of translated Gaussian densities. For example \(V_{T_1}\) equals \(J_\lambda(m)+(1-2m+J_\lambda(m))(J_\lambda(r)+J_\lambda(1-r))\), where \(J_\lambda(q)\) is the joint probability of two equal lower half-spaces of mass \(q\).

Put \(\lambda_0=1/250,\ t_0=(\rho-\lambda_0)/(1-\lambda_0)\), \(\eta=10^{-12}\). Use \(H\) before \(t_0\). Subsequently at each \((t,p)\) use the matrix of the first branch giving
\[
U(t,p)=\max\{V_H(t,p),V_{T_1}(t,p)-\eta,V_{T_2}(t,p)-\eta,V_{T_3}(t,p)-\eta\}.
\]
This rule depends only on current time and masses. Each branch is a hard partition with exactly those masses. Under this rule \(U(t,P_t)\) is a submartingale. In fact, Tanaka's formula for the maximum of two continuous semimartingales chooses the earlier branch on a tie and adds half the local time of their difference at zero. Iterate in the displayed order. The drift of the selected branch is zero, and all local-time contributions are nonnegative. Localization and boundedness give the expectation inequality up to \(\rho\). Under \(H\) before \(t_0\) one has \(z(P_{t_0})\sim N(0,t_0I/(1-t_0))\). Hence
\[
\mathbb E\|P_\rho\|^2-S_\rho(\Theta)
\ge \mathbb E_H\max(0,\max_j[V_{T_j}-V_H](t_0,P_{t_0}))-\eta. \tag{1}
\]

For existence of the specified feedback as a Markov diffusion, on every edge the four families extend to a two-color half-space partition of the same masses and value. For the tripod, the half-space comparing the two surviving labels differs from the actual surviving color only on the vanishing third color. For a T, either its first color vanishes and its second cut splits almost all space, or one of its two secondary colors vanishes and the first cut splits almost all space. This gives continuous agreement at edges uniformly in \(\lambda\), since changing labels on mass \(d\) changes agreement by at most \(2d\). The penalty confines all switching to a compact subset of the interior. Set \(x=\sqrt{1-t}\,z(p)\). In these coordinates the reference generator is standard Brownian motion. The other three coefficients are smooth and nonsingular on the switching compact, since both independent coordinate cuts have positive first moments at interior masses. After selection the covariance is bounded Borel and uniformly elliptic, with bounded space-time-compact drift, extended by ordinary Brownian motion outside the time interval. Krylov's Markov weak-existence theorem applies. Transforming back gives the stated covariance. An orthogonal change of driving Brownian motion realizes the specified matrix itself. [Krylov, Theorem 6.1](https://arxiv.org/pdf/2005.08831)

## Certifying the right side of (1)

For any partition \(F\) write \(e_j(F)\ge0\) for its total degree-\(j\) Gaussian Hermite energy. Then \(e_0=\|p\|^2,\ e_1=\|M_F\|_F^2,\ \sum e_j=1\). At the same masses this gives the finite-correlation lower bound
\[
V_{T_1}-V_H\ge\lambda_0(\|T_1\|_F^2-\|H\|_F^2)
-\lambda_0^2(1-\|p\|^2).
\]
At \(z=(1.7,0)\), interval arithmetic gives \(0.8788001<p_1<0.8788052\) and \(0.0024210<\|T_1\|_F^2-\|H\|_F^2<0.0024286\). The following integration accounts for positive-probability observations under the balanced initial law.

For \(z=(x,y)\) denote the three ambient Gaussian facet lengths by \(a,b',c\), in order \(12,13,23\). For facet unit normal \(n\) and outward ray direction \(u\), its length is \(\phi(n\cdot z)\Phi(u\cdot z)\). The three normal directions are \((\sqrt3/2,-1/2),(\sqrt3/2,1/2),(0,1)\), and the ray directions are \((1/2,\sqrt3/2),(1/2,-\sqrt3/2),(-1,0)\). Differentiation of the Gaussian masses gives
\[
\partial_x p_1(x,0)=\sqrt3\,a,\quad
\partial_y p_1=(b'-a)/2,\quad
\partial_y(p_2-p_3)=(a+b')/2+2c .
\]
In particular \(\|H\|_F^2=2(a^2+b'^2+c^2)+ab'+ac+b'c\), while \(\|T_1\|_F^2\ge3I(m)^2/2+2(1-m)^2I(r)^2\). Start the axis integration at the certified value \(p_1(1.7,0)\). Integrate these first derivatives in intervals across each step, take the hull with the starting enclosure to cover the full cell, and use a lower bound on Gaussian density throughout. At \(y=0\), \(p_2-p_3=0\). On \([1.45,2]\times[0,.1]\) the computation uses squares of side \(1/400\). Reflection in the axis and rotations by \(120^\circ\) produce six disjoint interiors. Only positive lower bounds are summed. The CDF uses a Taylor remainder, the initial bivariate CDF uses monotone quadrature, and all final comparisons are directed interval comparisons. Binary64 is used only to suggest a quantile table index, which is rechecked by an interval inequality.

Of 8,800 squares before symmetry, 8,782 certify positive gains. The resulting lower sum exceeds \(2.74744\,10^{-8}\) before the penalty and \(2.74\,10^{-8}\) after it. This is a lower bound on the payoff of the actual Markov policy. The separate one-box and near-terminal checks are in [strict-gap.txt](strict-gap.txt). A coarse rigorous upper bound for the optimal control value is \(3J_\rho(1/3)<0.655675\). Indeed \(J_{\lambda(t)}(q)\) solves the scalar half-space backward equation and is convex in \(q\), as its first derivative is \(2\Phi(\sqrt{(1-\lambda)/(1+\lambda)}\,\Phi^{-1}q)\). The row bound and Itô therefore give a scalar supersolution for each color. Localization at the boundary follows by boundedness and continuity.

The strict sign also has a qualitative consequence for each fixed \(0<\rho<1\). The one-box trace advantage is uniformly positive. Select \(0<\lambda_0<\rho\) sufficiently small that the first Hermite term beats the quadratic remainder throughout that box. The pre-switch reference Gaussian at \(t_0=(\rho-\lambda_0)/(1-\lambda_0)>0\) has strictly positive density there. Choose the branch penalty smaller than the resulting positive expectation in (1). This argument needs no additional correlation runs and gives no uniform positive gap as \(\rho\downarrow0\).

## Numerical Bellman problem

Use \(s=\log((1-t)/(1-\rho))\). The forward equation in \(s\) has right side \(\tfrac12\max_M D^2W:MM^\top\). Permutation symmetry permits a sixth of the triangular mesh, with reflections on the symmetry lines. At a true side of the simplex use the exact two-color value \(1-4\,\mathrm{OwenT}(\Phi^{-1}q,\sqrt{(1-\lambda)/(1+\lambda)})\). The control grid uses all labeled score-triangle angles \((i,j,K-i-j)\pi/K\), including the one-zero-angle limits, together with the three strip controls. Translating each fan to the prescribed masses is a two-variable damped Newton solve. The reported mass residual is computed using Gauss–Legendre integration and is not a rigorous integration error bound.

The relaxed action set imposes \(Q\succeq0,\ \operatorname{tr}(H^{-1}Q)\le\operatorname{tr}H,\ Q_{ii}\le I(p_i)^2\) in the three-row representation, with row sums zero. The solver enumerates full-rank polytope vertices, rank-one directions, and all cap-intersection directions. The reference calculation fixes the regular tripod as its only action. The time scheme is BDF2 with an implicit Euler start and Howard iteration. The spatial operator uses centered derivatives on the three simplex edge directions. Some stencil weights can be negative. The refinement results and the policy residual diagnose the discretization and do not certify the digits of the continuum optimum.

See [the independent refinements](convergence.csv) for mass, control-angle, temporal and quadrature resolution. The numerical tangent Hessians at all interior nodes and time steps had positive minimum eigenvalue in the two-mass chart. At \(N=384,K=72\), the discrete maximizer at \(p=b\) keeps the equiangular partition. At \(p=(338,23,23)/384\) near the terminal time, it uses score angles \((8,32,32)\pi/72\), hence actual sector openings \(160^\circ,100^\circ,100^\circ\). At \(p=(269,77,38)/384\) it uses \((11,19,42)\pi/72\). The saved [feedback table](feedback-fine.npz) has 33 time slices and all 12,288 interior mass nodes of the symmetry wedge. The table gives discrete maximizing indices, not a verification theorem for the continuum policy.

### Reproduction

Run the commands from this directory with Python, NumPy, SciPy, Numba, mpmath and a C++17 compiler. The small interval scripts import the existing scalar interval routines in the parent directory.

~~~sh
python3 strict_gap.py
python3 box_gain.py
clang++ -std=c++17 -O3 fans.cpp -o /tmp/ssc-fans
/tmp/ssc-fans 384 72 /tmp/ssc-384-72.bin
python3 solve.py 384 72 384 /tmp/ssc-384-72.bin --relax-angles 720 --policy feedback-fine.npz
~~~

The feedback indices refer first to the score-angle triples in the NPZ, in units of \(\pi/K\), then to the three possible middle colors of a strip partition. In a different wedge permute the colors. A feedback using a tabulated shape off grid must refit its offsets to the actual masses. No frozen certificate enters either the numerical HJB or the strict-gap proof.

## Pricing one fixed admissible policy on separate grids

There is also a way to extend the saved controls to all masses without any new fan fits. Take the positive square root of the optimal nodal covariance on \(E\). This is an admissible matrix by right-orthogonal invariance of \(\mathcal M(p)\). Average its conjugates over the stabilizer of the nodal mass vector, unfold by permutations, then interpolate the **matrices** barycentrically on the full simplex and linearly between the saved times. The graph of \(p\mapsto\mathcal M(p)\) is convex by mixing labels and purifying mass and first moments together. Thus every interpolated matrix is admissible at the interpolated masses. On the edges use nodal half-space matrices and the same interpolation. The piecewise affine feedback is Lipschitz in space, tangent to each boundary face and bounded. It defines an ordinary Markov diffusion on the simplex. This description uses exact nodal masses and exact Gaussian moments of the shapes indexed by the file.

The fixed-policy evaluator solves a linear backward equation without any control optimization. It evolves the boundary with the interpolated one-dimensional volatility, which is slightly below the binary optimum between mass knots. [The fixed-policy values](fixed-policy.csv) can be reproduced, for example, with the following command.

~~~sh
python3 evaluate_feedback.py feedback-fine.npz /tmp/ssc-384-72.bin 576 504
~~~

## A smooth witness using a single terminal window

There is an alternative direct sign proof without a measurable selection theorem. At \(z_*=(1.7,0)\) write \(D=T_1-H\), with both matrices expressed in the common orthonormal axes above. With \(m=\pi_1(z_*)\), the two matrices are diagonal:
\[
 h_1={3e^{-3(1.7)^2/8}\Phi(.85)\over2\sqrt\pi},\qquad
 h_2=h_1/3+\Phi(-1.7)/\sqrt\pi,\qquad
 (T_{11},T_{22})=(\sqrt{3/2}I(m),(1-m)/\sqrt\pi).
\]
[The interval check](strict-gap.txt) gives \(H:D>0.0005104\). Choose a smooth cutoff \(\mu(z)\) between zero and one, equal to one on \(|z-z_*|\le R/2\) and zero on \(|z-z_*|\ge R\), with \(R=10^{-6}\). During the last \(L=10^{-18}\) units of physical time use \(H+\mu D\). Follow \(H\) before that. Convexity of the moment set gives admissibility. Smooth coefficients in the \(x=\sqrt{1-t}z\) coordinates agree with ordinary Brownian motion outside a compact set.

Here are bounds underlying the small constants in the checker. Bessel's inequality gives \(\|H\|_F,\|T_1\|_F<1\). Differentiating the Gaussian densities gives \(\|D_uH\|_F\le\sqrt2\) for unit \(u\), since \(\mathbb E\|(u\cdot G)G-u\|^2=3\) and each centered label has norm \(\sqrt{2/3}\). The explicit rows for \(T_1\) give \(\|D_pT_1\|\le60\) in the ball, using \(0.87<m<0.89,\ 0.49<r<0.51,\ |I'|<2,\ \|D_pr\|<20\). The operator norm here sends Euclidean mass increments to Frobenius matrix increments. Thus \(H:D\) changes by at most \(66R\), and \(\|D_pz\|\le13\). For \(C=D_p^2 V_H\), \(\|C-2I\|\le82000\lambda(t)\) there. To see the last bound, differentiate the joint Gaussian density in \(\lambda\) by \(\sum_{j=1}^2\partial_{x_j}\partial_{y_j}\). A translation derivative differentiates both inputs. For unit derivative directions the \(L^1\) norm of an order-\(k\) Gaussian density derivative is at most \(\sqrt{k!}(1-\lambda)^{-k/2}\) by its Hermite tensor norm and Cauchy–Schwarz. For \(\lambda<0.1\) this gives \(16\lambda,64\lambda\) for the first and second \(z\)-derivatives of the value minus \(\|\pi(z)\|^2\). The inverse derivative bounds are \(13,2\cdot13^3\) by the inverse function rule. Hence \(64\cdot13^2+32\cdot13^3<82000\). In the terminal window \(\lambda\le4L\). Consequently \(C\succ0,\ (CH):D>0.0008\) on the support. Itô gives nonnegative drift for \(V_H(t,P_t)\) everywhere and drift at least \(0.0008\) on the inner ball during the window.

At its start the model has probability greater than \(1.8\,10^{-15}\) of \(|z-z_*|<R/8\). Starting there, Doob's inequality gives \(\mathbb E\sup|P_t-P_{\rho-L}|^2\le14L\). A mass excursion smaller than \(R/52\) keeps \(z\) inside the inner ball by the inverse derivative bound and continuation up to its first exit. The conditional probability of leaving is at most \(0.037856\). The checker obtains a gain greater than \(1.5\,10^{-36}\) for this particular smooth feedback. The four-family feedback in (1) gives the stronger quantitative conclusion.
