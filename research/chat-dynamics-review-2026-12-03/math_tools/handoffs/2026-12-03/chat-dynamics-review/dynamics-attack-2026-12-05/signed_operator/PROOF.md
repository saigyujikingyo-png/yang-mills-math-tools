# Signed production with a physical-loss remainder

This note gives an endpoint estimate for signed production with an additive local error priced by the physical loss. It also constructs a finite posterior matrix certificate for the remaining tensor terms and gives an exact soft-state obstruction to bounding those terms from the transfer eigenvalue alone.

## 1. The actual posterior operator

For the ordinary finite-volume physical Wilson Perron pair \((X,Y)\), let \(S=X+Y\), \(Z_t=tS+B_t\), and \(D_1=I-P\) with \(P=e^{-aH}\). For a centered real unit source set \(d=\langle w,D_1w\rangle\), \(W_+=(w(X)+w(Y))/2\), \(h_t(z)=\mathbb E[w(X)\mid Z_t=z]\), \(c_t=\nabla h_t\), \(T_t=\nabla^2 h_t\), \(C_t=\operatorname{Cov}(S\mid Z_t)\), and \(R(t)=\mathbb E\|c_t\|^2\). Write \(V_+=\mathbb E\operatorname{Var}(W_+\mid Z_t)\) and \(g=R/V_+\). The exact swap identities give \(V_+=V_w-d/2\), \(V_+'=-R\), \(V_+(\beta)=d/2\), and \(d=2/(1+\exp(\int_0^\beta g))\). The argument also applies to complex sources by Hermitian Gram forms.

The true observation density satisfies
\[
 \nabla^2\log p_t(z)=-t^{-1}I+C_t(z).
\]
The symmetric generator \(\mathcal L_t=\Delta+\nabla\log p_t\cdot\nabla\) and the exact filtering identity give the signed Bochner formula
\[
 R'(t)=\|\mathcal L_t h_t\|_{L^2(p_t)}^2-t^{-1}R(t)
                             -\mathbb E[c_t^* C_t c_t].
 \tag{1}
\]
Indeed the integrated Bochner identity is
\(\|\mathcal L_t h_t\|^2=\mathbb E\|T_t\|_{\rm HS}^2+t^{-1}R-\mathbb E c_t^*C_t c_t\).
Subtract this from the filtering derivative
\(R'=\mathbb E\|T_t\|_{\rm HS}^2-2\mathbb E c_t^*C_tc_t\).
Integration by parts follows using cutoffs: at fixed finite box and \(t>0\), the bounded signal gives Gaussian tails and bounds the conditional source derivatives by an exponential times \(\|w\|_2\). Multiplication by \(\sqrt{p_t}\) gives the ground-state form
\[
 -\mathcal L_t\ \cong\
 -\Delta+\tfrac14\|\nabla\log p_t\|^2+\tfrac12\Delta\log p_t .
\]
Thus (1) keeps genuine negative drift and can be tested on physically propagated predictors. Positivity of this auxiliary operator does not itself provide an upper bound for \(\|\mathcal L_t h_t\|^2/R\).

For the signed Ward branch, let \(\mathcal C\) be the even-star shape label of \(S\), let \(b=b(\mathcal C,z)=\mathbb E[S\mid\mathcal C,Z_t=z]\), \(A_{\mathcal C}=\operatorname{Cov}(S\mid\mathcal C,Z_t)\), and \(\bar A=\mathbb E[A_{\mathcal C}\mid Z_t]\). The orbit contribution is \(\Delta_{\rm orb}=\mathbb E c_t^*\bar A c_t\). Conditional covariance and the conditional Gram bound give
\[
 g'+g^2\le \frac{\mathbb E\|T_t\|_{\rm HS}^2-2\Delta_{\rm orb}}{V_+}.
 \tag{2}
\]
To see the denominator precisely, for \(u=\mathbb E[w(X)\mid\mathcal C]\) put \(B=\mathbb E\operatorname{Var}(u\mid Z_t)\le V_+\). The total covariance splits into \(\bar A+\operatorname{Cov}(b\mid Z_t)\) and \(c_t=\operatorname{Cov}(u,b\mid Z_t)\). Thus \(\mathbb E c_t^* C_t c_t\ge\Delta_{\rm orb}+R^2/B\) by Gram and Cauchy–Schwarz. With \(g=R/V_+\), this proves (2), retaining the option of the remaining nonnegative covariance terms. If \(B=0\), the conditional mean is constant and the estimate is immediate.

## 2. A physical-loss error has bounded cumulative cost

Suppose \(0<t_0\le\beta\), \(V_w(t_0)\ge\eta>0\), and for almost every \(t\in[t_0/2,\beta]\) we have
\[
 g'+g^2-\frac{p}{t}g\le A^2+F(q),\qquad
 q=\frac d{V_+},\qquad p\ge0,\quad A>0 .
 \tag{3}
\]
Assume \(F\ge0\) and \(\int_0^2F(q)\,dq/q<\infty\). This includes \(F(q)=b_1\sqrt q+b_2q\) with \(b_i\ge0\). The key facts are \(q'=gq\) and \(q(\beta)=2\).

For a convenient explicit baseline, put
\(L=\log(2/\eta)\), \(B_0=\max(p+1,2L)\), \(K=B_0-p/2\), and \(U=2\beta/t_0\). As in the earlier integration lemma, choose \(s\in[t_0/2,t_0]\) with \(sg(s)\le2L\), using \(\int_0^{t_0}g\le L\). The supersolution
\[
 h(t)=A+\frac p{2t}+\frac{K}{t(1+At/K)}
\]
satisfies \(h(s)\ge g(s)\), \(h\ge A+p/(2t)\), and \(h'+h^2-ph/t\ge A^2\). A direct verification follows by writing \(h=p/(2t)+A(1+f(At))\) with \(f(x)=K/[x(1+x/K)]\). After multiplication by \(x^2(1+x/K)^2\), the excess is proportional to a polynomial with coefficients \(K^2-K-C,\ 2K-2-2C/K,\ 2-C/K^2\), where \(C=p(p+2)/4\). They are nonnegative since \(K\ge p/2+1\).

Set \(e=(g-h)_+\). Absolute continuity and the difference of the two differential inequalities give, almost everywhere on \([s,\beta]\),
\[
 e'+2Ae\le F(q)\mathbf1_{\{g>h\}}.
\]
On the active set \(g>h\) we also have \(q'=gq\ge Aq\). Therefore \(e(s)=0\), \(e(\beta)\ge0\), and monotonicity of \(q\) give
\[
 \int_s^\beta e(t)\,dt
 \le \frac1{2A}\int_s^\beta F(q)\mathbf1_{\{g>h\}}\,dt
 \le \frac1{2A^2}\int_0^2\frac{F(u)}u\,du .
\]
The same argument works with any baseline supersolution above \(A+p/(2t)\). Integrating the displayed \(h\) yields
\[
 \boxed{\displaystyle
 \int_0^\beta g\le
 L+A\beta+\frac p2\log U
  +K\log\!\left(1+\frac{U-1}{1+A\beta/K}\right)
  +\frac1{2A^2}\int_0^2\frac{F(u)}u\,du .}
 \tag{4}
\]
The last cost is \(b_2/A^2+\sqrt2\,b_1/A^2\) in the stated example. It is independent of \(\beta\). In particular a local term with numerator \(O(d)\) stays paid at fixed \(A>0\) even if its normalized ratio is of order one near the terminal seam. This is an integrated estimate on the actual trajectory, with no assumed lower bound on \(g\) away from the active set.

If the baseline has \(A=0\), one may replace it by any fixed positive \(A\) to use (4). For \(F(q)=b_2q\) there is also a purely logarithmic bound: stop at the first \(q=(1+\beta)^{-2}\), if this level is not reached by \(t_0\). Before the hit, use effective \(A_{\rm eff}=\sqrt{1+b_2}/(1+\beta)\) and the unforced comparison with \(\beta\) as an upper bound for the hitting time. After the hit the integral of \(g\) is at most \(\log(2(1+\beta)^2)\) since \(q(\beta)=2\). If \(q(t_0)\) already exceeds the threshold, \(d\ge(\eta/2)(1+\beta)^{-2}\) directly. This gives a polynomial cost at fixed \(p,t_0,\eta,b_2\).


There is a sharper initial-price version useful when early retention is cutoff-dependent. Use \(B_0=p+1\), \(K=p/2+1\) in \(h\) and allow \(h(s)<g(s)\). On the active set the difference satisfies \(e'\le -2Ae-e^2+F(q)\), so the positive-part derivative gives
\[
 \big(\log(1+e/(2A))\big)'
   \le -e+\frac{F(q)}{2A}\mathbf1_{\{g>h\}}\quad\text{a.e.}
\]
Integrating and using \(e(s)\le2L/t_0\) gives (4) with \(K=p/2+1\) and the additional initial cost \(\log(1+L/(At_0))\). Thus a common positive \(t_0,\eta\) is sufficient and can be relaxed along a matched cutoff sequence. With fixed positive \(A\), fixed \(p\), \(\beta=O(\log(1/a))\), and a strict margin in the leading \(A\beta\) rate, it suffices that \(\log(2/\eta)=o(\log(1/a))\) and \(\log_+(1/t_0)=o(\log(1/a))\), uniformly over spatial volume and the required sources. Such a quantitative early estimate remains an input.

The full-gauge Riccati inequality alone with \(p\ge1\) and ordinary \(g(t)=O(t)\) gives no such early input. For example \(g=(p+1)k t^p/(1+k t^{p+1})\) solves the homogeneous scalar equality and satisfies \(g=O(t)\) for every \(k>0\). The normalized swap relation is realized by \(V_+(t)=(1-d/2)/(1+k t^{p+1})\), \(d=2/(2+k\beta^{p+1})\). Letting \(k\) grow makes \(V_w(t_0)\) arbitrarily small for fixed \(t_0>0\). This scalar obstruction only concerns what the differential inequality supplies and does not preclude a Wilson-specific early estimate.

## 3. Paying the local part of the full-gauge comparison

Use the full-gauge Ward estimate with \(p=4608\), \(C_N=384\), horizontal projector \(H_F\), and mask \(\Pi_N\). For the fixed terminal augmentation \(H\) of PRE-01/02 write
\[
 m_H=\mathbb E[S\mid H],\quad A_H=\operatorname{Cov}(S\mid H),\quad
 Q_H=A_H+(m_H-\mathbb E_t m_H)(m_H-\mathbb E_t m_H)^* .
\]
Its collective sparse energy is \(B_N=\mathbb E\|\Pi_N\operatorname{Cov}(w(X),Q_H\mid Z_t)\|_{\rm HS}^2\). The equality to the PRE-02 term with \(u_H=\mathbb E[w(X)\mid H]\) follows because \(Z_t\) adds no information about the hidden variables given \(H\). The sparse Ward result gives
\[
 \big(\mathbb E\|\Pi_NT_t\|_{\rm HS}^2\big)^{1/2}
       \le \sqrt{B_N}+k\sqrt d,\qquad k=1+2\sqrt{21}.
\]
For any fixed \(\delta>0\), it is enough to establish the single **collective signed** inequality
\[
 \mathbb E\|T_tH_F\|_{\rm HS}^2+384(1+\delta)B_N-2\Delta_{\rm orb}
 \le A^2 V_+(t).
 \tag{5}
\]
By Young's inequality and (2), the local error in (3) is then \(F(q)=384(1+\delta^{-1})k^2 q\). Thus the paid parts of the sparse tensor consume only the additive constant of (4). A uniform upper on the left of (5) is still needed. It contains the real full-horizontal energy and the collective \(B_N\), and leaves the original COL-23 collective susceptibility estimate open.

## 4. Exact finite posterior certificate for the collective inequality

At fixed \(t,z\), all features below are centered under the actual conditional probability. Set \(Y_{\mathcal C}=b-\mathbb E_t b\) and \(Q_{\mathcal C}=A_\mathcal C+Y_{\mathcal C}Y_{\mathcal C}^*\). If the original terminal augmentation is not swap-equivariant, let \(\mathsf K(dH_0\mid x,y,z_\beta)\) be its full regular conditional kernel, including the original exterior time slices and any paired auxiliary fields. Keep the marginal law of \((X,Y,(Z_t)_{0\le t\le\beta})\) unchanged. Draw an independent fair label \(J\) and sample \(H_0\) from \(\mathsf K(dH_0\mid X,Y,Z_\beta)\) for \(J=0\) or from \(\mathsf K(dH_0\mid Y,X,Z_\beta)\) for \(J=1\). This samples the entire exterior consistently on each branch. The map \((X,Y,J,H_0)\mapsto(Y,X,1-J,H_0)\) preserves the extended law and fixes \(S,Z_t\). It relies on exchange invariance of the central pair, not on exchange symmetry of a fixed exterior field. With \(H=(Z_\beta,J,H_0)\), each branch has the original conditional product structure, with \(X,Y\) relabeled on the second branch. The variance price \(\ell\le d\) follows since \(Z_\beta\) remains available. Since \(m_H\) and \(A_H\) are conditional moments of the invariant \(S\), \(Q_H\) is invariant under the involution. The \(B_N\) in (5) is computed for this symmetrized augmentation whenever it is used, and PRE-02's local bounds apply to it.

Let \(\mathsf f,\mathsf d\) be the finite feature vectors
\[
\begin{split}
 \mathsf f&=\left(\operatorname{vec}(Q_{\mathcal C}H_F),
      \sqrt{384(1+\delta)}\,\operatorname{vec}(\Pi_N Q_H)\right)
         -\text{conditional mean},\\
 \mathsf d&=\sqrt2\,\bar A^{1/2}Y_{\mathcal C}.
\end{split}
\]
Use the exact joint posterior of \((\mathcal C,H)\). For the conditional source \(u=\mathbb E[W_+\mid\mathcal C,H,Z_t=z]\) put \(f=u-\mathbb E_tu\). The first feature responds by \(T_tH_F\) from total covariance and shape conditional independence. The second responds by the desired pure collective tensor: the swap invariance of \(Q_H\) gives \(\operatorname{Cov}(W_+,Q_H\mid z)=\operatorname{Cov}(w(X),Q_H\mid z)\). The drift feature responds by \(\sqrt2\bar A^{1/2}c_t\). Conditional projection gives \(\|f\|_{L^2(\mu_z)}^2\le\operatorname{Var}(W_+\mid Z_t=z)\) pointwise, where \(\mu_z\) is the joint posterior. Averaging gives \(V_+\) as the variance budget for the combined test.

For any centered feature vectors \(\mathsf f,\mathsf d\) on any probability space, define the conditional response operators \(Ff=\mathbb E[\mathsf f f]\), \(Df=\mathbb E[\mathsf d f]\) on \(L^2_0\), and \(\Sigma_{FF}=FF^*\), \(\Sigma_{FD}=FD^*\), \(\Sigma_{DD}=DD^*\). For \(A>0\), the condition
\[
 \boxed{\displaystyle
 \Sigma_{FF}-\Sigma_{FD}(A^2 I+\Sigma_{DD})^{-1}\Sigma_{DF}
       \ \preceq\ A^2I}
 \tag{6}
\]
is equivalent to \(\|Ff\|^2-\|Df\|^2\le A^2\|f\|^2\) for **all** conditional test functions. Proof: \(\mathcal B=A^2I+D^*D\) is invertible, and \(F^*F\preceq\mathcal B\) iff \(F\mathcal B^{-1}F^*\preceq I\). Woodbury gives
\(A^2\mathcal B^{-1}=I-D^*(A^2I+DD^*)^{-1}D\).
Equation (6) is a finite, order-sensitive test on second moments of the joint features, even though the posterior source space is infinite-dimensional. In the actual application, integrating (6) is sufficient for (5) because \(\mathbb E\|f\|^2\le V_+\). The source-blind pointwise test can be stronger than (5).

The matrix test admits exact additions of drift and tensor blocks.
- With drift blocks \(D_j\) already used, set \(\mathcal B_j=A^2I+\sum_{i\le j}D_i^*D_i\). Appending the next block updates \(F\mathcal B_j^{-1}F^*\) by subtracting
\[
 F\mathcal B_j^{-1}D_{j+1}^*(I+D_{j+1}\mathcal B_j^{-1}D_{j+1}^*)^{-1}
 D_{j+1}\mathcal B_j^{-1}F^*.
\]
It is PSD. Since \(\bar A\) is star-block diagonal, the blocks can be the actual even-star contributions. Append only genuine drift blocks.
- For growing tensor feature sets the matrix \(M=I-F\mathcal B_j^{-1}F^*\) is partitioned into the retained \(r\) and proposed \(o\) blocks. If \(M_{oo}\succeq mI\), \(m>0\), the exact requirement is \(M_{rr}\succeq M_{ro}M_{oo}^{-1}M_{or}\). A verified upper bound \(M_{ro}M_{or}/m\) suffices. Keeping verified margin provides an induction in feature dimension. Dropping the cross block without a margin cannot certify an extension.

A weaker finite check on a fixed physical source table \(W\) can retain integrated source information. Let \(S_F,S_D\) be the integrated positive response Gram matrices and \(V_+\) its integrated symmetric variance Gram, and write \(G=W^*W,\ E=W^*D_1W\). On the source table, a sufficient certificate for the band \(\langle w,D_1w\rangle\le\varepsilon\|w\|^2\) is
\[
 A^2V_+ + S_D - S_F +\lambda(E-\varepsilon G)\succeq0,\qquad \lambda\ge0 .
\]
The low-energy sign is what permits dropping the penalty on those vectors. Evaluating this certificate does not presume a gap. Proving it requires either verified full matrix margins or controlled extensions past tested sources. For increasing spatial volume, (6) and its integrated variants still need actual Wilson bounds on the conditional mixed feature correlations and on omitted blocks. In particular, the recurrence is a valid certificate construction and not an a priori correlation-decay theorem.

## 5. No-go for a low-energy-only uniform Riccati bound

Fix \(\beta>0\). Let \(X\) consist of two independent signs, each repeated on \(M\) coordinates of size one, and take the same four-point state space for \(Y\). Use constant spatial weights and electric stationary pair weight \(e^{\beta X\cdot Y}\). The two binary transitions are independent and each has nontrivial eigenvalue \(\lambda=\tanh(\beta M)\). The positive transfer on the four states is strictly positive entrywise, and \(w(X)\) the product of the two signs is a centered unit eigenvector of eigenvalue \(\lambda^2\). Its loss \(d=1-\lambda^2=4\epsilon(1-\epsilon)\) with \(\epsilon=(1+e^{2\beta M})^{-1}\). Thus \(d\to0\) exponentially, even after any number of physical transfer iterations on this eigenstate. The source is invariant under simultaneous sign reversal and its initial mixed response is zero. The Gaussian seam is exact. The spatial sign constraints extend across whole blocks, so this pair is an abstract bounded-coordinate control and not a Wilson action.

Each block's observation reduces to the projection onto its unit constant vector. If \(z\) is this projection, define \(x=2\sqrt{M}\,z\) and \(q_t=e^{-2M(\beta-t)}\). The posterior mean of the scalar sign is \(\sinh x/(\cosh x+q_t)\); the density of \(x\) is
\[
 (1-\epsilon)\,\frac{e^{-2Mt}}{\sqrt{8\pi Mt}}\,
 e^{-x^2/(8Mt)}(\cosh x+q_t).
\]
The expected scalar residual variance is
\[
 v(t)=(1-\epsilon)\frac{e^{-2Mt}}{\sqrt{8\pi Mt}}\,I_M(t),\qquad
 I_M(t)=\int_{\mathbb R} e^{-x^2/(8Mt)}
        \left(2q_t+\frac{1-q_t^2}{\cosh x+q_t}\right)dx .
\]
On any compact subinterval of \((0,\beta)\), \(I_M\to\pi\), \(I_M'\to0\) and \(I_M''\to0\) uniformly. The first term is \(2q_t\sqrt{8\pi Mt}\), and its first two derivatives are exponentially small there. The second integrand and its first two derivatives in \(q_t\) are bounded by a constant times \(\operatorname{sech}x\) for \(0\le q_t\le1\). The weight derivatives are bounded by \(O(M^{-1})\) times polynomials in \(x\) on the interval. Since the derivatives of \(q_t\) are exponentially small, dominated integration gives the claims and \(\int\operatorname{sech}x\,dx=\pi\).

Independence gives \(V_w(t)=2v-v^2\), so \(V_+=2v-v^2-d/2\). On that interval \(d/v\to0\) exponentially with its first two derivatives. From the expansions above,
\[
 g/M\longrightarrow2,\qquad
 g'/M^2\longrightarrow0,\qquad
 \frac{g'+g^2-pg/t}{M^2}\longrightarrow4
\]
uniformly for each fixed \(p\). Thus even the exact Riccati expression cannot have a uniform bound from small \(d\), the exact low-energy eigenvector relation, a sign symmetry, bounded coordinates, positive transfer and seam algebra alone. This observation does not assert that the raw signed derivative \(R'\) is positive, since normalizing by the rapidly decaying variance matters. It rules out a uniform Riccati closure using only those hypotheses and shows why the actual Wilson collective feature estimate is essential.

## 6. Verification and continuum price

The accompanying script checks 2,009 exact rational assertions. These exercise the source-vs-feature criterion, drift block updates, tensor block margins, the oriented joint posterior variance and response, the active-set forcing bounds, the singular-start controls, and the repeated-bit eigenvector and likelihood algebra. The integral asymptotics and the continuum price are analytic. No production chain or propagated-state experiment was run.

Under a common positive \(A\) and uniform estimates supplying (3) or (5), the earlier positive spectral closure uses \(d=2/(1+e^J)\) and \(0\preceq D_1\preceq I-P^2\). The local error term in (4) costs a constant and the full-gauge time coefficient still costs \(p/2=2304\) logarithmic units in \(\beta\). A strict leading slope margin on the independently matched \(\beta(a)\) absorbs that logarithmic cost. This is coherent as a contradiction test on a specified candidate low-energy band: a strict slope below one actually forces \(d/a\to\infty\), and cannot be asserted on all matched finite-energy sources of a nontrivial continuum theory. A direct finite physical-rate criterion is \(J\le\log(1/a)+C\) with uniform bounded excess; a critical slope alone is insufficient. The improved initial cost and this precise scale calibration are in [the integrated proof](../INTEGRATION.md). Actual estimates uniform over the required late sources and spatial volumes, the continuum transfer matching, and coverage of the physical spectrum remain open. See [SOURCES.md](SOURCES.md) for the public proof passages and their scope.
