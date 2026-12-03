# The sharpened angular inequality

The coefficients used by the upper-correlation certificates are those of Heilman's first-mode sharpening. Here is a derivation in the normalization of the verifier. The trigonometric estimate on the probability simplex admits a direct two-square bound. The proof uses only elementary univariate calculus and the homogeneous centered-arc comparison proved in the half-correlation report. [Heilman, Lemmas 8.2–8.3 and Corollary A.3](https://arxiv.org/html/2608.00333v1) · [Proof of the homogeneous comparison](../half/HALF-CORRELATION.md)

Let \(g(v)\) be even of period two, nonnegative and decreasing on \([0,1]\). Write \(L_g(p,q)\) for the aligned interaction with kernel \(g(2t)\) on the unit circle. Set
\[
 T_g=\int_0^{2/3}(1+3v/2)g(v)\,dv,\qquad
 W_g=\tfrac12\int_0^{2/3}(1-3v)g(v)\,dv .
\]
With \(b=1/3,\ z=p-b\mathbf 1,\ w=q-b\mathbf 1\), the homogeneous upper bound is \(T_g z\cdot w-W_g(\|z\|^2+\|w\|^2)\) for \(\sum_i L_g(p_i,q_i)-3L_g(b,b)\). To check the scope of the earlier calculus proof, \(W_g\ge0\) follows by pairing \(v\) with \(2/3-v\). Monotonicity gives \(T_g\ge\int_0^1g\) by the substitution \(v=2/3+3t^2/4\) in the missing tail and \(T_g-2W_g\ge g(2/3)\) by integrating \(9t g(t)/2\). For the scalar residual \(L_g(s,t)-T_g st-W_g[s(1-s)+t(1-t)]\), these inequalities bound its boundary values by zero. On lines of fixed \(s+t\), the derivative in \(u=s-t>0\) has the sign of \(T_g+2W_g-u^{-1}\int_0^u g\), an increasing function. Thus its maximum is on the diagonal or boundary. On the diagonal the residual and its derivative vanish at \(b\), by substituting the two coefficient integrals. Its second derivative is \(2[g(2s)-T_g+2W_g]\); its concavity interval includes \(b\) and is symmetric about \(1/2\). Concavity there and convexity on the remaining endpoint intervals give the scalar inequality. Summing gives the claimed homogeneous comparison. All kernels used below are smooth.

For any \(m\) in the probability simplex,
\[
 3+2\sum_i\cos(2\pi m_i)\ \ge\ 6\|m-b\mathbf1\|^2.                          \tag{1}
\]
Let \(v=\min_i m_i\), write the other coordinates as \((1-v\pm u)/2\), and put \(c_0=\cos(\pi v)\). The left side of (1) is \((2c_0-1)^2+4c_0(1-\cos(\pi u))\). The right side is \((1-3v)^2+3u^2\). Concavity of cosine on \([0,\pi/3]\) gives \(2c_0-1\ge1-3v\ge0\). Since \(c_0\ge1/2\) and \(1-\cos(\pi u)=2\sin^2(\pi u/2)\ge2u^2\) for \(|u|\le1\), the second square contribution is at least \(4u^2\). This proves (1). FirstMode.lean checks this inequality in the displayed two coordinates with no placeholders.

Take \(g_1(v)=1+\cos(\pi v)\). Integration gives
\[
 W_{g_1}=c=\frac{9-\sqrt3\pi}{4\pi^2},\qquad
 T_{g_1}=1+\frac{4\sqrt3\pi-9}{4\pi^2},\qquad
 L_{g_1}(p,q)=pq+\frac{\sin(\pi p)\sin(\pi q)}{\pi^2}.
\]
The improved pair for this kernel is \(T_{g_1}-2c,\ 3c/2\). Put \(m=(p+q)/2,\ M=m-b\mathbf1,\ e=(p-q)/2\). The improvement relative to the generic upper bound subtracts \(c(3\|M\|^2-\|e\|^2)\). Thus it already holds when that expression is nonpositive. For the other case, substitute the explicit \(L_{g_1}\) and use \(\sin(\pi(m_i+e_i))\sin(\pi(m_i-e_i))=\sin^2(\pi m_i)-\sin^2(\pi e_i)\). Four times \(\pi^2\) times the improved upper bound minus four times \(\pi^2\) times the centered excess is
\[
 3+2\sum_i\cos(2\pi m_i)+4\sum_i\sin^2(\pi e_i)
   +9(\sqrt3\pi-6)\|M\|^2-3\sqrt3\pi\|e\|^2 .
\]
By (1) and \(\sin^2(\pi e_i)\ge4e_i^2\) for \(|e_i|\le1/2\), this is at least \((3\sqrt3\pi-16)(3\|M\|^2-\|e\|^2)\ge0\).

Finally write \(g(v)=e^{-a(1-\cos\pi v)}\) as \(a e^{-2a}g_1(v)\) plus \(e^{-2a}[\exp(a g_1(v))-a g_1(v)]\). The second summand is nonnegative and decreasing on \([0,1]\) because \(e^t-t\) is increasing for \(t\ge0\). Apply the improved bound to the first summand and the homogeneous one to the second. Linearity of \(L_g,T_g,W_g\), and integration by parts \(W_g=aP\), give the pair
\[
 U=T-2c a e^{-2a},\qquad aV=aP+\tfrac12 c a e^{-2a}
\]
for every \(a\ge0\). This verifies the analytic input used above \(1/2\) without assuming the preprint's radial or angular theorem.
