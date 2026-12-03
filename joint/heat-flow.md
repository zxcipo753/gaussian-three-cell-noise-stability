# Revealing Gaussian noise one direction at a time

## Question and conclusion

For a balanced measurable three-partition \(A\) and the regular sectors \(\Theta\), the desired conclusion is \(S_\rho(A)\le S_\rho(\Theta)\) for every \(0<\rho<1\). The proposed approach compares the whole vector of conditional color probabilities along a Gaussian heat flow. It allows the two spatial directions to be revealed in different orders. This note proves a sharp perimeter-profile comparison, a matrix bound for conditional Gaussian first moments and a favorable-direction lemma at the terminal isotropic state. An admissible rule for spending the entire covariance budget, or an integrated estimate for its signed drift, is still missing. The results below give no extension of the previously certified interval for the original objective.

The underlying functional multi-bubble inequality has prior work. Milman attributes the three-color functional form to Milman and Neeman (2018, unpublished) in his Toulouse lecture. We derive the form used here directly from their published Gaussian multi-bubble theorem. The Brownian conditional-probability method for single-set noise stability is due to Eldan. We do not claim priority for the functional inequality or its semigroup consequences. [Milman–Neeman, *Annals of Mathematics*](https://annals.math.princeton.edu/2022/195-1/p02) · [Milman's lecture, functional inequality](https://indico.math.cnrs.fr/event/8783/contributions/8718/attachments/4115/6002/Milman-Toulouse2023.pdf#page=46) · [Eldan](https://arxiv.org/abs/1307.2781).

## The model coordinates

Use the Euclidean plane \(E=\{x\in\mathbb R^3:\sum x_i=0\}\). Put \(b=(1/3,1/3,1/3)\), \(v_i=e_i-b\), and let \(Z\) be a standard Gaussian on \(E\). Set
\[
 \Phi(z)=\mathbb E\max_i(z_i+Z_i),\qquad
 \pi_i(z)=\mathbb P\{z_i+Z_i=\max_j(z_j+Z_j)\}.
\]
The map \(\pi-b\) is the gradient of \(\Phi\). Define \(z(p)=\pi^{-1}(p)\) on the interior of the simplex, \(H(p)=D\pi(z(p))\) on \(E\), and
\[
 F(p)=\Phi(z(p))-\langle p,z(p)\rangle.
\]
Then \(F=\operatorname{tr}H\), \(\nabla F=-z\), and \(D^2F=-H^{-1}\), with derivatives on the affine probability plane. For a facet \(ij\) of the translated tripod let \(a_{ij}\) be its Gaussian-weighted length for standard planar Gaussian *ambient* density and \(n_{ij}=(e_i-e_j)/\sqrt2\). Differentiating the Gaussian probabilities under translation gives
\[
 H=\sqrt2\sum_{i<j} a_{ij}\, n_{ij}n_{ij}^{\mathsf T}.
\]
All three facet lengths are positive in the interior. The function \(\Phi(z)-p\cdot z\) is strictly convex and coercive there: \(\max z_i-p\cdot z\) has positive minimum on the unit circle. This gives the inverse and its smoothness. Also \(F(p)=\mathbb E\langle Z,v_{I(z+Z)}\rangle\), where \(I\) is the winning index. Gaussian integration by parts gives \(\operatorname{tr}H\). Equivalently \(F(p)\) is the largest \(\mathbb E\langle Z,v_L\rangle\) over labels \(L\) with law \(p\), by the pointwise maximum with offsets \(z\). This representation extends \(F\) continuously to the closed simplex, with \(F(e_i)=0\). Indeed the law can be changed from \(p\) to \(q\) by reassigning mass \(\|p-q\|_1/2\), allowing randomized ties. Cauchy–Schwarz bounds the cost change by a constant times \(\|p-q\|_1^{1/2}\). In this normalization \(F(b)=3/(2\sqrt\pi)\).

## A sharp comparison along the entire heat flow

Let \(B_t\) be standard Brownian motion in \(\mathbb R^n\). Let \(f\) be a measurable map to the closed probability simplex. Write
\[
 p_t=u(t,B_t)=\mathbb E[f(B_1)\mid B_t],\quad
 M_t=\sqrt{1-t}\,D_xu(t,B_t),\quad s=1-t.
\]
Thus \(dp_t=M_t\,dB_t/\sqrt{s}\). At \(t=0\) the matrix \(M_0=\mathbb E[(f(B_1)-b)B_1^{\mathsf T}]\) maps \(\mathbb R^n\) to \(E\). For a hard partition, two endpoints conditionally independent after the shared observation at time \(t\) have correlation \(t\). Their agreement is exactly \(\mathbb E\|p_t\|^2=S_t(A)\), where the squared norm includes the constant \(\|b\|^2=1/3\).

**Profile inequality.** For \(0\le t\le1\),
\[
 \big[\mathbb E F(p_t)\big]^2\ \ge\
 (1-t)F(\mathbb E f)^2+t\big[\mathbb E F(f(B_1))\big]^2.       \tag{1}
\]
For a hard partition the last summand vanishes. Regular sectors attain equality for every \(t\).

**Proof.** First mix \(f\) with \(b\) by a strictly positive proportion so that its range is in a compact subset of the interior. At a fixed time \(0<t<1\) take independent standard Gaussians \(X\in\mathbb R^n,Z\in E\). Partition their product space by the winning coordinate of
\[
 Z+z\big(u(t,\sqrt t\,X)\big).
\]
The global masses are \(\mathbb E f\). Each fiber interface is a translated ray. Parameterizing this ray over \(X\) adds the area factor
\(\sqrt{1+|\nabla_X(n_{ij}\cdot z(u))|^2}\): any motion tangent to the ray cancels from the area determinant. Junctions have codimension two. The product Gaussian density factors. Multiplying the multi-bubble comparison by \(\sqrt2\) therefore gives, with \(a_{ij},H\) evaluated at \(p_t\),
\[
 F(\mathbb E f)\le
 \mathbb E\sum_{i<j}\sqrt2\,a_{ij}
       \sqrt{1+\tfrac t{s}|M_t^{\mathsf T}H^{-1}n_{ij}|^2}.
\]
Use Cauchy–Schwarz on the positive measure with weights \(\sqrt2 a_{ij}\), including expectation over \(X\). The expression for \(H\) then gives
\[
 F(\mathbb E f)^2
 \le J(t)\left[J(t)+\tfrac t{s}\mathbb E\operatorname{tr}
                 (H^{-1}M_tM_t^{\mathsf T})\right],
 \qquad J(t)=\mathbb E F(p_t).
\]
Itô's formula gives \(J'(t)=-\mathbb E\operatorname{tr}(H^{-1}M_tM_t^{\mathsf T})/(2s)\). For \(y(t)=J(t)^2\) we obtain \(y-ty'\ge F(\mathbb E f)^2\). Integrating the derivative of \((y-F(\mathbb E f)^2)/t\) up to time one proves (1). The terminal limit follows by bounded martingale convergence. Remove the mixing by bounded convergence and continuity of \(F\). For the standard sectors, \(z(u(t,\sqrt t\,X))=\sqrt{t/s}\,X_E\), where \(X_E\) is the projection onto the sector plane. The lifted cluster is a regular simplex cylinder, and the three area factors are all \(1/\sqrt{s}\). This gives equality. Equivalently \(J(t)=\sqrt{s}\,F(b)\) follows by taking expectations of the gradient of the heat solution.

**First-moment ellipsoid.** For any such \(f\) with \(p=\mathbb E f\) interior and \(M=M_0\),
\[
 \operatorname{tr}(H(p)^{-1}MM^{\mathsf T})
   \le F(p)-\frac{[\mathbb E F(f(B_1))]^2}{F(p)}
   \le\operatorname{tr}H(p).                                    \tag{2}
\]
Differentiate (1) on the right at zero, initially for the regularized field. Pass to the limit at the single interior \(p\) to obtain (2). Apply this also to every conditional field \(g\mapsto f(x+\sqrt{s}\,g)\). In particular
\(\mathcal D_t=F(p_t)-\operatorname{tr}(H(p_t)^{-1}M_tM_t^{\mathsf T})\ge0\).
Balance is imposed on the original partition. Its posterior masses can be unequal.

## Locating the unproved part of the original inequality

Fix \(0<\rho<1\). Define \(V(t,p)\) as the agreement of the translated model tripod of masses \(p\) at residual correlation \((\rho-t)/(1-t)\), \(0\le t\le\rho\). At the terminal time \(V(\rho,p)=\|p\|^2\). This specific continuation is smooth in the interior. Under the model diffusion its generator gives
\[
 \partial_t V=-\frac{1}{2(1-t)}D_p^2V:H^2 .
\]
Here \(A:B=\operatorname{tr}(A^{\mathsf T}B)\). In particular \(D_p^2V:H^2\ge0\). For fixed \(p\), the agreement of its fixed model partition is increasing with the correlation by its Hermite expansion. No convexity of \(V\) in all directions is needed.

Write \(C=D_p^2V\), \(c=(C:H^2)/\operatorname{tr}H\), \(T=HCH-cH\), and \(Z_t=H^{-1}M_t\). The symmetric \(2\times2\) matrix \(T\) is trace free and \(c\ge0\). For a balanced field, Itô's formula for \(V(t,p_t)\) is the exact identity
\[
 \mathbb E\|p_\rho\|^2-S_\rho(\Theta)
 =\frac12\int_0^\rho
 \frac{\mathbb E\!\left[T:(Z_tZ_t^{\mathsf T})^\circ-c\,\mathcal D_t\right]}{1-t}\,dt.
                                                                    \tag{3}
\]
The superscript subtracts half the trace times the identity. The formula follows by expanding
\(C:(M_tM_t^{\mathsf T}-H^2)\). All terms are ordinary bounded-coefficient integrals on \(t\in[0,\rho]\) for the regularized fields \(f_\eta=(1-\eta)1_A+\eta b\), where \(1_A\) denotes the vector of indicators. For hard partitions the joint signed right side can be defined by this limit, avoiding any separate integrability assumption near closed faces. The left limit is the required stability difference. A bound on the signed anisotropic term by the nonnegative budget in (3), after integration, would suffice at every correlation. At the balanced initial mass the model has threefold symmetry: \(T=0\).

There is a further exact constraint across times in the plane. For an orthogonal map \(O:\mathbb R^2\to E\), write \(\|\cdot\|_F\) for the Frobenius norm. Then
\[
 F(b)-\operatorname{tr}(M_0 O^{\mathsf T})
 =\frac12\mathbb E\int_0^1
   \frac{\|H(p_t)^{-1/2}(M_t-H(p_t)O)\|_F^2}{\sqrt{1-t}}\,dt.    \tag{4}
\]
Indeed the drift of \(\sqrt{1-t}\,F(p_t)+\langle O B_t,p_t-b\rangle\) is the negative of the integrand, including its factor \(1/2\). The terminal expectation of the pairing is \(\operatorname{tr}(M_0 O^{\mathsf T})\). Localization on compact interior subsets, then bounded convergence for \(F\), domination by \(1+\sup_{t\le1}|B_t|\) for the pairing, and monotone convergence for the nonnegative action justify the endpoints for hard balanced partitions. In (4) a single orientation applies at all times and places. The left side is a first-moment cost relative to the aligned model. Equation (4) does not establish domination in (3).

## Changing the order of revelation

By positive-correlation dimension reduction it suffices to seek a rule in dimension two. Identify the physical plane isometrically with \(E\). Write \(0\preceq Q\preceq\rho I\) for the covariance already revealed and
\[
 u_A(Q,x)=\mathbb E f(x+(I-Q)^{1/2}G),\qquad
 \pi_R(z)=\mathbb E 1_\Theta(z+R^{1/2}G),\qquad R=I-Q.
\]
For a prescribed interior \(p\), take \(z_R=\pi_R^{-1}(p)\). The same strict convexity argument works for every strictly positive \(R\), since \(D\pi_R\) is the Hessian of the Gaussian convolution of the maximum and all facets have positive density. Set
\[
 V(Q,p)=\mathbb E\left\|\pi_{(1-\rho)I}
           \big(z_R+(\rho I-Q)^{1/2}G\big)\right\|^2 .
\]
This recovers \(V(t,p)\) for \(Q=tI\) by an isotropic rescaling. Let \(U=D_xu_A(Q,x)\), \(J=D_z\pi_R(z_R)\), \(C=D_p^2 V(Q,p)\). The directional drift for a positive covariance increment \(dQ\) is
\[
             \tfrac12\,\big(U^{\mathsf T}CU-J^{\mathsf T}CJ\big):dQ .             \tag{5}
\]
To see this, split a *model* Gaussian step of covariance \(dQ\) from the remaining model continuation. The tower property gives \(\partial_Q V[dQ]=-\tfrac12(J^{\mathsf T}CJ):dQ\). Along the actual field the color martingale contributes \(\tfrac12(U^{\mathsf T}CU):dQ\). The same result follows by differentiating Gaussian convolutions. Boundary directional derivatives use feasible one-sided increments or their interior limits.

Adaptive reveals retain the exact target law if their total covariance is \(\rho I\) pathwise. For instance choose finitely many increments \(D_j\succeq0\) predictably and add independent centered Gaussian innovations with these conditional covariances. For revealed position \(X_j\) and covariance \(Q_j\), \(\exp(i\xi\cdot X_j+\xi^{\mathsf T}Q_j\xi/2)\) is a bounded complex martingale for fixed \(\xi\) when \(Q_j\preceq\rho I\). At termination its characteristic function fixes \(X_N\sim N(0,\rho I)\). Adding independent residual noise of covariance \((1-\rho)I\) to two copies of this same position gives exactly the desired correlated pair. Each chosen increment may also be run continuously before choosing the next.

**Terminal direction lemma.** At the isotropic terminal state, extrapolate (5) from the interior. For every planar partition, every observation \(x\), and interior conditional mass \(p\), the coefficient has a nonpositive eigenvalue. Indeed \(C=2I_E\) and the sign matrix up to a positive scalar is \(M^{\mathsf T}M-H^2\), with \(M=\sqrt{1-\rho}\,U\), \(H=H(p)\). Let \(\sigma_1\ge\sigma_2\) be the singular values of \(M\), and \(h_1\ge h_2>0\) the eigenvalues of \(H\). Minimizing the trace over the two possible principal-axis alignments, or the trace rearrangement inequality, gives
\[
 \frac{\sigma_1^2}{h_1}+\frac{\sigma_2^2}{h_2}
 \le \operatorname{tr}(H^{-1}MM^{\mathsf T})\le h_1+h_2 .
\]
Positive definiteness of \(M^{\mathsf T}M-H^2\) would imply \(\sigma_i^2>h_i^2\) for both \(i\) by the min-max principle. The displayed bound excludes this. The lemma concerns the terminal *coefficient*. No positive covariance is available after the endpoint has been reached.

**Proposed proof step.** For a balanced \(A\), reveal rank-one increments in directions of smaller drift in (5), carrying forward previously earned negative drift. A proof would have to keep \(Q\preceq\rho I\), reach \(\rho I\), and control the *expected cumulative* drift by zero. On a side face of the matrix interval, the last available direction is prescribed. The statewise lemma does not give this budget control. Nor can one demand a supermartingale continuation from every unbalanced conditional state. The next test exhibits a state just before the terminal time whose *total remaining* isotropic expected drift is positive to first order. Reordering that remaining deterministic covariance cannot change its conditional endpoint value. A feasible argument must use balance at the starting state and the excess accumulated on earlier steps, or control the integrated quantities in (3) directly. [Dimension reduction, Heilman–Tarter](https://doi.org/10.1017/fms.2021.56).

## A balanced test at \(\rho=7/10\)

In planar physical coordinates choose color 1 when \(x_1\ge d\), \(d=\Phi_N^{-1}(2/3)\) for the standard normal distribution function \(\Phi_N\). Split the complement by the sign of \(x_2\) between colors 2 and 3. This T partition has exactly the required masses. Write the output simplex basis with \(v_1=(\sqrt{2/3},0)\) and \(v_{2,3}=(-1/\sqrt6,\pm1/\sqrt2)\).

Translate the reference tripod in the positive first-vertex direction in its input by \(\beta=3\), i.e. evaluate \(\pi((\beta,0))\). The first conditional mass is
\[
 m=\mathbb P\{X+\beta\ge |Y|/\sqrt3\}
   =\Phi_{2,1/2}(\sqrt3\beta/2,\sqrt3\beta/2)
\]
for independent standard \(X,Y\). At \(Q=\rho I\), evaluate the actual T at
\(x=(d+\sqrt{1-\rho}\,\Phi_N^{-1}(m),0)\). The model and actual posterior masses both equal \((m,(1-m)/2,(1-m)/2)\). In the specified bases the two normalized Jacobians are diagonal, with entries
\[
 \begin{split}
 h_1&=\tfrac{3}{2\sqrt\pi}e^{-3\beta^2/8}\Phi_N(\beta/2),
 &h_2&=h_1/3+\Phi_N(-\beta)/\sqrt\pi,\\
 m_1&=\sqrt{3/2}\,\phi_N(\Phi_N^{-1}(m)),
 &m_2&=(1-m)/\sqrt\pi .
 \end{split}
\]
For \(h_1\), differentiate the first displayed probability in \(\beta\) and multiply by \(\sqrt{3/2}\) for the label-axis projection. For \(h_2\), the two sloped interface normals contribute \(h_1/3\) and the horizontal ray separating the two side colors supplies the last term. For \(m_1,m_2\), differentiate the two independent threshold probabilities for the T. Directed enclosures give
\[
 \begin{split}
  1.418\,10^{-4} &<m_1^2-h_1^2<1.427\,10^{-4},\\
 -7.012\,10^{-5} &<m_2^2-h_2^2<-7.010\,10^{-5},\\
  7.173\,10^{-5} &<\|M\|_F^2-\|H\|_F^2<7.257\,10^{-5}.
 \end{split}
\]
The positive trace also holds on an open set of observations and times immediately below \(\rho\), by smoothness. Thus an isotropic pointwise supermartingale for this continuation fails on a genuinely balanced input. The transverse direction has the required sign. The full agreement of the T is in \((0.63070,0.63073)\), below the regular value in \((0.63978,0.63979)\).

The sign test can also be made for a whole short final reveal. At the observation specified above set \(Q_0=\rho I-\varepsilon vv^{\mathsf T}\) with \(|v|=1\). The actual conditional endpoint agreement minus its model continuation from \((Q_0,u_A(Q_0,x))\) equals
\[
 \frac{\varepsilon}{1-\rho}\,
 v^{\mathsf T}(M^{\mathsf T}M-H^2)v+o(\varepsilon).
\]
Indeed, for either experiment the current conditional mean is the same and its squared norm increases by the variance of the terminal posterior in the last Gaussian step. The variance divided by \(\varepsilon\) converges to the squared directional derivative at the terminal state. This follows by Taylor expansion and Gaussian domination, since \(1-\rho>0\). Thus leaving only the transverse direction for a sufficiently short final reveal gives a strictly favorable conditional comparison, whereas leaving only the axial direction gives the opposite sign. These are different allocations of the past covariance.

The same T partition rules out domination of the entire posterior vector in convex order by the sector posterior. Its first cell is a halfspace, so its first-coordinate collision exceeds that of the sector's first cell by the strict equality case of Borell's inequality for nontrivial mass and positive correlation. It is the sum of three collisions for which the covariance allocation is proposed. [Mossel–Neeman, equality in Gaussian noise stability](https://doi.org/10.4171/JEMS/507).

For the latter values, let \(J_r=\mathbb P(X\ge d,Y\ge d)\) at correlation \(r\). Independence of the two spatial coordinate pairs gives \(S_r(\mathrm T)=J_r+(J_r+1/3)(1/2+\arcsin(r)/\pi)\). For any threshold \(k\), the lower-diagonal bivariate probability is
\[
 \Phi_{2,r}(k,k)=\Phi_N(k)^2+
  \frac1{2\pi}\int_0^{\arcsin r} \exp[-k^2/(1+\sin v)]\,dv .
\]
This follows by integrating \(\partial_r\phi_{2,r}=\partial_1\partial_2\phi_{2,r}\) and then substituting \(r=\sin v\). For \(J_r\) use \(k=-d\). For the sectors one obtains
\[
 S_r(\Theta)=\tfrac13+\frac{3}{4\pi^2}
  \left[(\tfrac\pi2+\arcsin r)^2-(\tfrac\pi2-\arcsin(r/2))^2\right].
\]
Indeed the covariance derivative integrates the joint Gaussian density on the two boundary rays of each color, multiplied by the dot products of their outward normals. A ray pair of angle \(\theta\) contributes \((\pi/2+\arcsin(r\cos\theta))/(4\pi^2\sqrt{1-r^2\cos^2\theta})\) before multiplication by the dot product. This is the positive-quadrant integral of a centered bivariate Gaussian, obtained from its angular wedge probability in whitened coordinates. Each color gives two equal-ray terms and two distinct-ray terms with normal dot product \(1/2\). Integrating the resulting derivative from zero gives the formula. The Gaussian differentiation can be taken distributionally or by smooth approximation on the rays.

There is a direct test of the scalar profile (1) alone. Let \(P\) be a uniformly permuted \((0.79,0.105,0.105)\). Then \(\mathbb EP=b\). Taking a major halfspace and splitting its complement by an independent sign shows \(F(P)\ge\sqrt{3/2}\phi_N(\Phi_N^{-1}(0.79))+0.21/\sqrt\pi>0.46757\), by the maximal-covariance characterization of \(F\). This exceeds \(\sqrt{0.3}\,F(b)<0.46354\), while \(\mathbb E\|P\|^2=0.64615>S_{0.70}(\Theta)\). This is a law of probability vectors used to test a moment implication. No claim of Gaussian realizability is made for it. The preceding T test, in contrast, uses an actual partition.

The outward numerical bounds use Python with mpmath interval arithmetic. Run **heat_check.py** from this directory. The script encloses the one-dimensional monotone joint-probability integrals by 2,048 panels and Gaussian distribution values by a Taylor formula with explicit remainder. **heat_check.txt** records the enclosures. The test uses a single correlation and a single finite-amplitude partition.
