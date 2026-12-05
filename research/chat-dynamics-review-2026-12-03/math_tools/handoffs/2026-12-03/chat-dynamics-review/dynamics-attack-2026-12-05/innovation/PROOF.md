# Ordinary Wilson color response and a radial obstruction

The full Gaussian channel gives a volume-independent early variance reserve on every noninteracting color of the actual ordinary Wilson pair. At its calibrated terminal precision it also gives a quantitative constraint on every genuine low-energy state. The previous angular 2-core comparison gives a separate fourth-order statement after the true radii are included. A Wilson one-edge conditional shows why the radial step cannot be paid by a fixed positive constant uniformly in the exterior.

## 1. Full-vector Gaussian comparison with an input-independent erasure

Let \(U=\sqrt t S+G\), \(G\) a standard four-dimensional Gaussian, \(\|S\|\le 2\). For an arbitrary prior and a hidden square-integrable \(F\) independent of the noise given \(S\), put
\[
\rho(t)=\max\{e^{-4t},\,2\Phi(-2\sqrt t)\},\qquad q(t)=1-\rho(t).
\]
For a source measurable with respect to \(S\), the channel satisfies \(\mathbb E\operatorname{Var}(F\mid U)\ge \rho(t)\operatorname{Var}(F)\). For a general hidden source write \(f(S)=\mathbb E[F\mid S]\). The conditional Markov property gives the exact split
\[
\mathbb E\operatorname{Var}(F\mid U)
=\mathbb E\operatorname{Var}(F\mid S)
  +\mathbb E\operatorname{Var}(f(S)\mid U)
\ge \mathbb E\operatorname{Var}(F\mid S)+\rho(t)\operatorname{Var}(f(S)).
\]
The right-hand side is exactly the variance under the experiment that reveals \(S\) with probability \(q(t)\), independently of the input, and otherwise erases it. Thus the Gaussian channel is dominated for posterior variance by this erasure. The conclusion holds for any conditional prior on \(S\), including those after other noisy or exact reveals.

For the first bound, take two independent hidden copies \(h,h'\) with signals \(s,s'\), source values \(f,f'\), output densities \(p_s,p_{s'}\), and prior mixture \(m\). The exact variance identity and Cauchy–Schwarz give
\[
\mathbb E\operatorname{Var}(F\mid U)
=\tfrac12\mathbb E_{h,h'}\left[|f-f'|^2\int\frac{p_s p_{s'}}{m}\right],\qquad
\int\frac{p_s p_{s'}}m\ge
\left(\int\sqrt{p_s p_{s'}}\right)^2=e^{-t\|s-s'\|^2/4}.
\]
The diameter four gives \(e^{-4t}\).

For the second bound, let \(K\) be the additive Gaussian channel and \(K^\leftarrow\) its Bayes reverse for the input law \(\pi\). The reversible positive Markov operator \(P_\pi=K K^\leftarrow\) on the input space has Dobrushin coefficient at most that of \(K\). Indeed postprocessing the output by a Markov kernel contracts total variation. Two equal-covariance Gaussians at separation \(\sqrt t\|s-s'\|\) have total variation \(1-2\Phi(-\sqrt t\|s-s'\|/2)\), by the likelihood-ratio half-space. Consequently \(\delta(P_\pi)\le\delta=1-2\Phi(-2\sqrt t)\). For bounded centered \(g\), \(\operatorname{osc}(P_\pi^n g)\le\delta^n\operatorname{osc}(g)\) and centeredness yield
\[
\langle g,P_\pi^n g\rangle\le \|g\|_1\operatorname{osc}(g)\delta^n.
\]
Since \(P_\pi\) is positive, the spectral theorem and the convexity of \(x^n\) imply \((\langle g,P_\pi g\rangle/\|g\|_2^2)^n\le \langle g,P_\pi^n g\rangle/\|g\|_2^2\). Taking roots and using density proves \(\langle g,P_\pi g\rangle\le\delta\|g\|_2^2\) for all centered \(g\), with complex sources by splitting real and imaginary parts. Apply this to \(g(S)=\mathbb E[F\mid S]-\mathbb E F\). Thus \(q(t)=O(t)\) at zero and, for an absolute \(c>0\),
\[
\rho(t)\ \ge\ c(1+t)^{-1/2}e^{-2t}.
\tag{1}
\]
The latter follows by integrating the normal density over \([x,x+1/(1+x)]\) starting at \(x=2\sqrt t\).

For product observations, replace one edge's Gaussian output at a time by the independent erasure. Conditional on all other outputs of the current hybrid, use the one-edge inequality with the posterior prior on \(S_e\). The replacement leaves those other outputs' law intact and increases their additional variance reduction. Hence, with \(A\) a Bernoulli-\(q(t)\) edge set independent of the hidden state,
\[
V_w(t)=\mathbb E\operatorname{Var}(w(X)\mid U)\ \ge\
\mathbb E\operatorname{Var}(w(X)\mid A,S_A).
\tag{2}
\]
This argument uses the complete vector \(S_e\), including its length. The conditioning law remains the original law.

## 2. Genuine Wilson exterior and two regional conclusions

Work on the stationary ordinary finite spatial Wilson transfer, in its temporal representative, with central slices \(X,Y\), original neighboring slices \(X_{-1},X_2\), and \(S=X+Y\). For spatial edge set \(D\) let \(\mathscr F_D\) reveal raw original path variables outside the two central copies of \(D\). Conditioning on \(\mathscr F_D\) leaves the exact DLR density on the unrevealed links
\[
\frac{1}{Z}\exp\!\left\{A_X(x)+A_Y(y)+\beta\sum_{e\in D}x_e\cdot y_e\right\}\prod_{e\in D}d\omega_3(x_e)d\omega_3(y_e).
\tag{3}
\]
Here \(A_X,A_Y\) contain respectively the spatial plaquettes meeting \(D\) on that slice and the electric couplings to \(X_{-1}\) or \(X_2\). The stationary Perron path boundary factors are fixed by the exterior. In a three-dimensional spatial cubic graph of side at least four, an edge has four spatial staples and one outer electric neighbor per central slice.

Let \(\mathcal E_D(w)=\mathbb E\operatorname{Var}(w(X)\mid\mathscr F_D)\). For arbitrary \(D\), on \(A\cap D=\varnothing\) the output \(S_A\) in (2) is known from the raw exterior. Add this exterior to (2) and restrict to that event, which is independent of the original path. This gives
\[
V_w(t)\ \ge\ \rho(t)^{|D|}\mathcal E_D(w).
\tag{4}
\]
More generally, given any coupling of two copies of the full prior chosen independently of \(A\), let \(D\) be their changed signal set in the observed coordinates. On \(A\cap D=\varnothing\) subtract the same \(A,S_A\)-conditional source mean from both sources. The inequality \(|u-v|^2\le2|u|^2+2|v|^2\) gives
\[
V_w(t)\ \ge\ \tfrac14\mathbb E\bigl[\rho(t)^{|D|}|w(X)-w(X')|^2\bigr].
\]
Both statements protect the true radial signal and require no gauge factorization.

For a legal color \(C\), no spatial plaquette contains two edges of \(C\). Formula (3) conditioned on its raw exterior factors across paired edges. Let \(\mu_C\) be the resulting product marginal law of \(X_C\), and write \(w(X)=\sum_{B\subseteq C}w_B(X_B)\) for its orthogonal product ANOVA, taken separately at each exterior. The term indexed by \(B\) lies in the tensor product of centered spaces for its occupied edges. Conditional on \(\mathscr F_C\), the operators \(f(X_e)\mapsto\mathbb E[f(X_e)\mid U_e,\mathscr F_C]\) have squared norms at most \(q(t)\) on their centered spaces by section 1. Their tensors preserve orthogonality across \(B\), so conditioning additionally on the raw exterior proves
\[
\boxed{\displaystyle
 V_w(t)\ \ge\
 \mathbb E_{\mathscr F_C}\sum_{\varnothing\ne B\subseteq C}
 (1-q(t)^{|B|})\,\|w_B\|_{\mu_C}^2\ \ge\ \rho(t)\mathcal E_C(w).}
\tag{5}
\]
The observations outside \(C\) are immaterial after revealing \(\mathscr F_C\), because their signals are then fixed. The bound consumes no factor proportional to the number of changed links on a color. It gives the full pre-observation conditional source variance at \(t=0\), and for an individual nonempty \(B\) its loss factor is at most \(q(t)^{|B|}\).

The ordinary Gaussian seam at \(t=\beta\) gives \(V_w(\beta)=d_w=\langle w,(I-P)w\rangle\). In particular on any centered unit vector in the actual spectral band \(H_{\rm phys}\le E_0\),
\[
\mathcal E_C(w)\le \frac{aE_0}{\rho(\beta)}
\ \lesssim\ aE_0\sqrt{1+\beta}\,e^{2\beta},\qquad
\mathbb E\!\sum_{|B|\ge m}\|w_B\|_{\mu_C}^2
\le \frac{aE_0}{1-q(\beta)^m}.
\tag{6}
\]
These are necessary low-energy constraints on the **same** source under the true Wilson measure. Conditional on the conventional matched relation \(\beta=(11/(3\pi^2)+o(1))\log(1/a)\), the first upper bound vanishes as \(a^{\,1-22/(3\pi^2)+o(1)}E_0\), uniformly in volume and color. This calculation uses the terminal DLR and transfer identification. It does not supply matching of the trajectory, or any reverse comparison from the sum of the \(\mathcal E_C\) to the global source variance. A proof that an actual late state retains substantial \(\mathcal E_C\) or a regional reserve at a suitable scale is a separate input. The local constraint is evidence that a fixed microscopic conditional component itself cannot supply an order-one early reserve for a genuine low state on this trajectory.

The Gaussian-clock bound (6) is weaker at the endpoint than the existing COL-15 bound on the same raw pair exterior. COL-15 proves a one-edge \(X_e\)-from-\(Y_e\) reserve \(c_{\rm lin}=(1+83\beta)^{-1}\) for arbitrary linear exterior fields. Its local tensorization compares \(\mathcal E_C\) to \(D_2=I-P^2\), giving in the actual low band
\[
\mathcal E_C(w) \le (1+83\beta)(1-e^{-2aE_0}).
\]
This uses the observation \(Y\) and the physical two-step loss, rather than the one-step terminal Gaussian identity in (6). The contribution in (5) is the full-precision \(V_w(t)\) lower bound including its early-time ANOVA weights, together with (4) for regional hidden couplings. For example, the coupling inequality at \(t=\beta\) shows that every low-band source satisfies \(\mathbb E[\rho(\beta)^{|D|}|w(X)-w(X')|^2]\le4aE_0\) for each correctly marginalized coupling, even if \(D\) is random.

For a sequence of raw color projections \(\Pi_j F=\mathbb E[F\mid\mathscr F_{C_j}]\) on full path \(L^2\), the exact accumulated variance is
\[
\|F_0\|_2^2-\|F_m\|_2^2
=\sum_{j=1}^m\mathbb E\operatorname{Var}(F_{j-1}\mid\mathscr F_{C_j}),
\qquad F_j=\Pi_jF_{j-1}.
\]
Each term uses the updated observable. A fixed finite sweep still almost preserves a true low-band \(F_0=w(X)\) by telescoping the product of contractions and using \(\|(I-\Pi_j)F_0\|_2^2=\mathcal E_{C_j}(F_0)\) and COL-15. A longer sweep requires an accumulated, same-law estimate. A region at fixed positive physical size contains increasingly many edges in lattice units, so neither a fixed number of microscopic colors nor (4) on all its edges supplies a paid physical-scale response.

## 3. Fourth-order angular protection for a whole color

Let \(R_e=|S_e|\). For one paired edge \(e\) of a legal color, at fixed raw exterior the second-slice field is \(k_e\), with \(\|k_e\|\le5\beta\). The first-slice field may be arbitrary. If \(k_e=0\), under the electric-only coupling with any first-slice field the true radius law \(\pi_\beta\) is independent of \(X_e\). This follows by rotating \(Y_e\) to align with any given \(X_e\); the base density is proportional to \(e^{\beta X_e\cdot Y_e}\). With \(k_e\) restored, write \(f(x,r)=\mathbb E_0[e^{k_e\cdot Y_e}\mid X_e=x,R_e=r]\), and \(\bar f(x)=\int f(x,r)\pi_\beta(dr)\). Thus the actual joint density of \((X_e,R_e)\) relative to its actual \(X_e\) marginal \(\mu_e\) times \(\pi_\beta\) is exactly \(f/\bar f\ge c_e=e^{-2\|k_e\|}\). Minimizing squared prediction error over functions of \(r\) gives
\[
\mathbb E\operatorname{Var}(F(X_e)\mid R_e,\mathscr F_C)
\ge c_e\,\operatorname{Var}_{\mu_e}(F).
\tag{7}
\]
Only the second-slice field is paid. The factor is explicit and can be refined by tighter integrated bounds on \(f/\bar f\).

Use the previous angular erasure theorem at fixed true \(R\). Enlarge its independent reveal rates to their common supremum \(p_*(t)=\sup_{0\le r\le2}\bar p(t,r)\le\min(1,16t+16t^2)\). One can reveal additional erased edges by independent draws conditional on \(R\), retaining their true signals. The resulting flag set \(A\) is Bernoulli-\(p_*(t)\) independently of the original path and \(R\). The revealed gauge orbit \(O_A\) is determined by \(R\) and the exact links on its 2-core \(K(A)\), which may include bridges between cycles. Set
\[
\epsilon_1(t)=\min\left(1,\frac{(36p_*(t))^4}{1-36p_*(t)}\right)
\]
when \(36p_*(t)<1\), and take \(\epsilon_1=1\) otherwise. The earlier per-edge connected-core bound gives \(\Pr(e\in K(A))\le\epsilon_1(t)\).

After the comparison we may add the raw \(\mathscr F_C\) and exact paired links on \(C\cap K(A)\). These variables, \(R\) and \(A\) determine \(O_A\). The raw exterior is added after the gauge-orbit comparison. Given that exterior and \(A\), the remaining paired edge law is still product across the color before radial observations. On a fixed ANOVA support \(B\), write \(L_e=T_e^*T_e\) on centered functions, where \(T_e F=\mathbb E[F(X_e)\mid R_e,\mathscr F_C]\). The explained-variance operator at fixed \(A\) is the tensor product of \(L_e\) on \(B\setminus K(A)\) and the identity on \(B\cap K(A)\). Different supports remain orthogonal when averaging the exact revealed coordinates. All operators on any given support are functions of the commuting \(L_e\) acting in their separate slots. Their joint spectral values are \(\lambda_e\in[0,1-c_e]\) by (7).

For fixed \((\lambda_e)_{e\in B}\), mark each edge of \(B\) independently with probability \(1-\lambda_e\), independently of \(A\). The variance bracket \(1-\prod_{e\in B\setminus K(A)}\lambda_e\) is the probability of a mark outside the core. Given a nonempty set of marks, choose one by a deterministic ordering. The chosen edge avoids \(K(A)\) with probability at least \(1-\epsilon_1(t)\). Thus the averaged bracket is at least \((1-\epsilon_1(t))(1-\prod_{e\in B}\lambda_e)\). Applying the inequality in the joint spectral calculus gives
\[
\mathbb E\operatorname{Var}(w(X)\mid R,U)
\ge (1-\epsilon_1(t))\mathbb E\operatorname{Var}(w(X)\mid R,\mathscr F_C)
\ge (1-\epsilon_1(t))
\mathbb E_{\mathscr F_C}\sum_{\varnothing\ne B\subseteq C}
 \left[1-\prod_{e\in B}(1-c_e)\right]\|w_B\|_{\mu_C}^2.
\tag{8}
\]
This is an \(O(t^4)\) angular loss at bounded degree across an entire legal color, with the true radial conditioning paid explicitly. It complements (5), which usually gives a larger lower bound for the unaugmented clock. In particular (8) retains coarse radial protection \((1-\epsilon_1)e^{-10\beta}\mathcal E_C(w)\) even if the exact radii are made available.

## 4. An actual Wilson exterior in which the true radius reads a local source

Take \(D=\{e\}\). At the two central slices choose the four spatial staples and one outer electric neighbor so the exterior fields are \(2\beta\mathbf 1\) and \(-2\beta\mathbf 1\), respectively. Here \(\mathbf1\) is the real unit quaternion. This is a concrete exterior of (3). For an edge in coordinate direction \(1\), fix its adjacent transverse edges to identity, and put the desired staple values on the four distinct parallel edges at offsets \(\pm e_2,\pm e_3\), with the orientation convention chosen for transport to \(e\). Use four staples \((1,1,u,\bar u)\) on the first slice and \((-1,-1,-u,-\bar u)\) on the second, with \(u=(-1+\sqrt{3}\,i)/2\). Choose the incoming and outgoing outer electric neighbors to be \(1\) and \(-1\), respectively. The totals are the prescribed fields.

With this exterior, let the actual gauge-invariant source be \(W_\beta=\sqrt\beta(1-\operatorname{Re}B_P(X))\), with \(P\) the first plaquette whose staple was set to identity. It reads only the central \(X\) slice; restricted to this exterior it is \(\sqrt\beta(1-X_1)\), where \(X_1\) now denotes the real component of the quaternion at \(e\). The one-edge pair density on \(S^3\times S^3\) is proportional to
\[
\exp\bigl\{\beta[x\cdot y+2(x_1-y_1)]\bigr\}
=\exp\left\{3\beta-\tfrac{\beta}{2}|x-y-2\mathbf 1|^2\right\}.
\tag{9}
\]

Put \(r=|x+y|\), \(d=\sqrt{4-r^2}\) and \(\omega=(x-y)/d\) away from the endpoints of the radius support. Under the Haar pair reference, \(x\cdot y\) has density \((2/\pi)\sqrt{1-z^2}\); changing variables gives the density \(r^2d/\pi\) for \(r\). At fixed \(r\), \(\omega\) is uniform on \(S^3\) and the direction of \(x+y\) is uniform on the perpendicular unit sphere. Under (9) only \(\omega\) is tilted, by concentration \(2\beta d\) toward \(\mathbf1\), so the marginal radius density is proportional to
\[
r^2d\ e^{\beta(r^2/2-1)} Z_4(2\beta d).
\]
The exponent after taking the leading term in \(Z_4\) has the exact deficit
\[
3-\bigl(r^2/2-1+2d\bigr)=\tfrac12(2-d)^2
=\frac{r^4}{2(2+d)^2}\ge\frac{r^4}{32}.
\]
For \(\kappa\ge1\), the identity
\[
Z_4(\kappa)=\frac2\pi e^\kappa\int_0^2 e^{-\kappa v}\sqrt{v(2-v)}\,dv
\]
shows \(Z_4(\kappa)\asymp e^\kappa\kappa^{-3/2}\) and gives the precise constant asymptotic by dominated convergence after \(v\mapsto v/\kappa\). On \(r\le1\) this supplies an integrable envelope \(C u^2 e^{-u^4/32}\) for the scaled, unnormalized \(u=\beta^{1/4}r\) density after division by \(e^{3\beta}\beta^{-9/4}\). On \(r>1\), the simpler \(Z_4(2\beta d)\le e^{2\beta d}\) gives exponentially vanishing contributions even with every fixed polynomial weight in \(u\). Dominated convergence therefore gives convergence of \(u\), including every fixed moment, to the positive density proportional to \(u^2 e^{-u^4/32}\) on \(u>0\).

The same one-dimensional tilted integral gives \(\mathbb E[(1-\omega_1)^j\mid r]\lesssim_j \beta^{-j}\) uniformly on \(r\le1\), for \(j=1,2\). Since \(S=x+y\) is perpendicular to \(\omega\), its real coordinate satisfies \(|S_1|^2\le r^2(1-\omega_1^2)\). The radius-only predictor \(a_\beta(r)=\sqrt\beta(1-d/2)\) has
\[
\mathbb E|W_\beta-a_\beta(r)|^2
\le \tfrac\beta2\mathbb E\!\left[d^2(1-\omega_1)^2+r^2(1-\omega_1^2)\right]
=O(\beta^{-1/2}).
\]
Here the first term costs \(O(\beta^{-1})\), the second uses \(\mathbb E r^2=O(\beta^{-1/2})\), and \(r>1\) is exponentially negligible. Meanwhile \(a_\beta(r)=u^2/[2(2+d)]\) has variance converging to \(\operatorname{Var}(u^2/8)>0\) by the moment convergence. We conclude that at this exterior
\[
\frac{\mathbb E\operatorname{Var}(W_\beta\mid r,\mathscr F_{\{e\}})}
{\operatorname{Var}(W_\beta\mid\mathscr F_{\{e\}})}
=O(\beta^{-1/2}).
\]
The expectation in the numerator is only over the conditional radius law at the displayed exterior. The DLR conditional kernel is continuous in the exterior. At each finite \(\beta\), the denominator and the risk of the fixed bounded predictor \(a_\beta\) are continuous in surrounding links, so the same failure of a uniform positive ratio occurs on an open set of exteriors of positive finite-volume probability. This pointwise obstruction does not estimate the weight of such exteriors in the Wilson state. The plaquette source here has not been projected to the true low band. It rules out a proof that uses only a uniformly positive radial reserve in all Wilson local environments.

The finite checks use exact Wilson staple assignments, dyadic and rational identities, and an optional deterministic quadrature for the one-edge conditional. No production Wilson configuration or chain is used. The remaining issue is to turn the low-energy upper constraint (6) into a quantitative global obstruction, or to show regional observability at a scale compatible with (4) and (5).
