# Localizing full-gauge angular information by edge erasure

Independent audit of COL-28 at `5481dd799e8ec0e9a4586f20ca04286618bba294`. The comparison below applies to the actual finite two-slice Wilson prior. It gives a fourth-order angular bound for changes confined to specified edges, with no spatial-volume factor. A separate positive-mass, gauge-invariant countermodel shows that spatial locality of the source alone cannot guarantee this bound for its entire variance.

## Setting and audit

Let \(S=X+Y\) on the full finite graph, \(R_e=|S_e|\le 2\), and \(U_e=\sqrt t S_e+G_e\) with independent standard four-dimensional Gaussians. Write \(O_A=[S|_A]\) for the orbit under independent vertex gauges on the subgraph of revealed edges \(A\). Let \(W\) be any jointly gauge-invariant square-integrable source. Auxiliary baseline information \(H\), when used below, is jointly gauge-invariant hidden information sampled before the observational Gaussian noises.

COL-28's product reference, Haar leaf cancellation, edge-support orthogonality, connected-core count and Hellinger posterior bound are correct under its simple bipartite graph assumption. In particular, the Gaussian reference gives \(\int (p_x/\gamma)^2\,d\gamma=e^{tr^2}\) and \(\nu_r/\gamma\ge e^{-tr^2/2}\), yielding the displayed one-edge factor \(e^{3tr^2/2}-1\). The affinity step uses \(\int p p'/p_{\rm mix}\ge (\int\sqrt{pp'})^2\) by Cauchy–Schwarz, so it incurs no lower bound on the global mixture density. The full-graph estimate is an all-prior statement. A proper observation subgraph gives its own posterior and does not lower-bound the variance under the full observation.

The finite-volume fourth-order coefficient in COL-28 also checks. Conditional orbit integration kills all nonradial terms below fourth order, and the only new support at fourth order is a simple four-cycle. Its multilinear scalar quaternion tensor has squared norm \(4^3\), giving the factor \(1/64\) after the Hermite normalization cancels the \(4!\) slot permutations. With \(\mathbb E[W\mid R]=0\), the unaugmented coefficient is \(\sum_C |\mathbb E[W B_C(S)]|^2/64\). The corresponding coefficient with exact \(R\) revealed is \(\mathbb E_R\sum_C |\mathbb E[W B_C(S)\mid R]|^2/64\). The denominator has a fixed-volume Gaussian-reference lower bound \(e^{-2t|E|}\) by gauge centering and Jensen. The Hermite remainder is still a finite-volume assertion. Short winding cycles count if they occur. If the chosen graph has loops, parallel edges or triangles, use its actual minimum connected core size in place of four.

Sources for the audit are [COL-28](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/full-gauge-cycles-1204/CYCLE-INFORMATION.md), [M42–M45](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/full-gauge-cycles-1204/METHOD-CARDS-M42-M45.md), [PRE-04](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/localization-prep-1204/SPECTATOR-CONTROL.md) and [COL-23](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5481dd799e8ec0e9a4586f20ca04286618bba294/research/frontier-method-distillation-2026-12-03/gaussian-seam-1750/COLLECTIVE-SUSCEPTIBILITY.md).

## Erasure comparison for the complete angular observation

Set \(M_e=|U_e|\), \(Q_e=U_e/M_e\), and \(\kappa_e=\sqrt t R_e M_e\). Conditional on \(S\), the \(M_e\) are independent noncentral Gaussian magnitudes with laws depending only on \(R_e\). Consequently \(M\) is independent of the hidden prior and source given \(R\). Conditional on \(R,M,S\), the directions \(Q_e\) are independent, with densities on the unit sphere

\[
k_x(y)=\frac{\exp(\kappa x\cdot y)}{Z_4(\kappa)},\qquad x=S_e/R_e.
\]

Zero-radius or zero-precision edges have a uniform direction and reveal probability zero. The event \(M_e=0\) has probability zero.

Define

\[
p(\kappa)=\min\!\left(1,\kappa^2,\frac{\kappa^2e^{3\kappa}}{4Z_4(\kappa)}\right),\qquad
\bar p(t,r)=\mathbb E\,p(\sqrt t\,r\,|G+\sqrt t\,r e_1|).
\]

Draw independent edges \(A\) conditional on \(R\), with probabilities \(\bar p(t,R_e)\), independently of the remaining hidden state. Then

\[
\mathbb E\operatorname{Var}(W\mid R,H,U)
\ \ge\ \mathbb E\operatorname{Var}(W\mid R,H,A,O_A).
\tag{1}
\]

Both sides use the original correlated hidden prior. Inequality (1) also holds for the expected conditional covariance matrix of any fixed source vector, in Loewner order.

### One-edge contraction and arbitrary posterior priors

For any input distribution \(\pi\) on the sphere, write \(m(y)=\mathbb E_\pi k_x(y)\). If \(f=f(x)\) is centered under \(\pi\), Cauchy–Schwarz at each output yields

\[
\mathbb E|\mathbb E[f\mid Q]|^2
\le \mathbb E_\pi |f|^2
\int \frac{\operatorname{Var}_\pi(k_x(y))}{m(y)}\,d\sigma(y).
\]

The bound \(m(y)\ge e^{-\kappa}/Z_4\) and the Lipschitz constant \(\kappa e^{\kappa}/Z_4\) for \(u\mapsto e^{\kappa u}/Z_4\) on \([-1,1]\) give

\[
\int \frac{\operatorname{Var}_\pi(k_x(y))}{m(y)}\,d\sigma(y)
\le \frac{\kappa^2e^{3\kappa}}{Z_4}\int\operatorname{Var}_\pi(x\cdot y)\,d\sigma(y)
\le \frac{\kappa^2e^{3\kappa}}{4Z_4}.
\]

For the second quadratic bound, a variable in \([a,b]\) with mean \(m\) has variance at most \((b-m)(m-a)\), and this divided by \(m\) is at most \((\sqrt b-\sqrt a)^2\). With \(a=e^{-\kappa}/Z_4\), \(b=e^\kappa/Z_4\), this gives \(4\sinh^2(\kappa/2)/Z_4\). The spherical moment series \(Z_4=\sum_{j\ge0}\kappa^{2j}/(4^j j!(j+1)!)\) dominates \(2(\cosh\kappa-1)/\kappa^2\) coefficientwise. Indeed the ratio \((2j+2)!/[2\cdot4^j j!(j+1)!]\) starts at one and multiplies by \((2j+3)/(2j+2)\) at each step. This proves the bound by \(\kappa^2\). The contraction also has the trivial upper bound one. In particular

\[
\bar p(t,r)\le \min(1,tr^2(4+tr^2)),\qquad
\bar p(t,r)=tr^2+O(t^{3/2})\quad(0\le r\le 2).
\]

The effective reveal probability has small-\(\kappa\) expansion \(\kappa^2/4+O(\kappa^3)\), and the same error bound with an absolute constant holds for all \(\kappa\) by the quadratic bound and a split at a fixed small \(\kappa\). The Gaussian magnitude moments are uniformly bounded on \(t\le1, r\le2\). Unequal radii can be kept in every use of \(\bar p\).

Replace one direction \(Q_e\) at a time by an erasure that reveals \(x=S_e/R_e\) with probability \(p(\kappa_e)\). First hold fixed \(R,M,H\) and all other outputs of the hybrid experiment, denoted \(T\). Those outputs may include exact reveals and can induce an arbitrary prior on \(x\). The conditional Markov relation remains \(W\to x\to Q_e\) given \(T\), because the edge observation noise is conditionally independent of other outputs. Take \(f(x)=\mathbb E[W\mid x,T]-\mathbb E[W\mid T]\). The conditional variance reduction from \(Q_e\) is at most \(p(\kappa_e)\mathbb E[|f|^2\mid T]\), which is exactly the reduction from the erasure. The other-output law is identical in the two adjacent experiments, so integrating this inequality and repeating proves the comparison with all erasures. Applying the same argument to every fixed linear combination of a source vector proves the matrix claim. It is essential to use a uniform bound over \(\pi\) at each step.

Conditional on \(R,M,A,H\), the exact reveals are gauge-covariant and the likelihood of \(W\) depends on the revealed configuration only through \(O_A\). This follows by Haar symmetry for the joint hidden law and the fact that the flag law depends only on \(R,M\). After replacing exact reveals by their orbit, conditioning on \(M\) contributes no additional hidden information given \(R,A,H,O_A\). Averaging over the independent \(M_e\) gives independent flags with probabilities \(\bar p(t,R_e)\), proving (1).

The edge-replacement method follows the less-noisy tensorization idea in Polyanskiy and Wu, Theorem 3 of *Application of information-percolation method to reconstruction problems on graphs* and Propositions 15–16 of *Strong data-processing inequalities for channels and Bayesian networks*. Their graph comparison already admits correlated latent inputs. Abbe and Boix use \(\chi^2\) information and graph erasures for reconstruction of independent binary vertex labels. Here the uniform contraction is proved for conditioned continuous quaternion directions and the observable is an arbitrary invariant \(L^2\) source. The gauge comparison uses the exact open orbit. [Polyanskiy–Wu, graph percolation](https://arxiv.org/pdf/1806.04195) · [Polyanskiy–Wu, SDPI](https://arxiv.org/pdf/1508.06025) · [Abbe–Boix, spin synchronization](https://arxiv.org/pdf/1806.03227).

## Connected bound for a specified changed region

Let \(K(A)\) be the 2-core of \(A\), obtained by repeatedly deleting vertices of degree at most one and their incident edges. For given true radii, \(O_A\) is determined by \(O_{K(A)}\). Given any gauges aligning the two configurations on the surviving graph, extend them back along the removed edges in reverse deletion order. At each step there is at most one edge constraint, solved by the gauge at the newly attached vertex. If a component is a tree, start its extension at an arbitrary root. Zero-radius edges impose no constraint.

For a fixed changed edge set \(D\), define its exact open-core probability \(\varepsilon_D(R)=\Pr(K(A)\cap D\ne\varnothing\mid R)\). Let \(p_*\) be a bound on \(\bar p(t,r)\) for \(0\le r\le2\), and let \(\Delta\) be the maximal graph degree. If \(\Delta^2p_*<1\) on a simple bipartite graph, then

\[
\varepsilon_D(R)\ \le\ 
\min\!\left(1,\sum_{\substack{F\text{ connected, minimum degree}\ge2\\F\cap D\ne\varnothing}}\ \prod_{e\in F}\bar p(t,R_e)\right)
\ \le\ \min\!\left(1,|D|\frac{(\Delta^2p_*)^4}{1-\Delta^2p_*}\right).
\tag{2}
\]

A component of the open core meeting \(D\) is a witness for the sum. For each edge of \(D\), any connected \(k\)-edge witness containing it can be encoded by a canonical doubled-edge walk of length \(2k\) from a specified endpoint of that edge. There are at most \(\Delta^{2k}\) such walks. Witnesses require at least four edges. The small-precision cost in (2) is \(O(|D|t^4)\) at bounded degree, uniformly in the size of the exterior.

Take \(H_D=O_{E\setminus D}\) to be the exact exterior orbit. On \(K(A)\cap D=\varnothing\), the full revealed orbit \(O_A\) is determined by \(R,A,H_D\). Applying (1) with this baseline, and monotonicity of the averaged conditional variance, gives the local contribution

\[
\mathbb E\operatorname{Var}(W\mid U)
\ge \mathbb E\operatorname{Var}(W\mid R,U)
\ge \mathbb E\left[(1-\varepsilon_D(R))\operatorname{Var}(W\mid R,H_D)\right].
\tag{3}
\]

The same inequality holds in matrix form. One can add any invariant baseline before applying it. In particular, when the prior is supported on a single exterior orbit at each \(R\), (3) protects its entire radial-conditional variance. More generally, it protects exactly the conditional variance that remains after the exterior reveal. There is no bound here on how much of an actual late Wilson state's variance that exterior reveal consumes.

There is also a source-weighted form for a single prior without a specified common exterior. Given \(R\), let \(\theta,\theta'\) be independent copies of the full hidden state and let \(b(\theta,\theta')=\Pr_A(O_A(\theta)=O_A(\theta')\mid R)\). Then

\[
\mathbb E\operatorname{Var}(W\mid R,U) \ge \tfrac12\mathbb E\left[|W(\theta)-W(\theta')|^2 b(\theta,\theta')\right].
\tag{4}
\]

For fixed \(R,A\), the equal-orbit event for independently sampled copies is supported on atoms of the orbit distribution. Each such atom of probability \(q\) contributes \(q^2\operatorname{Var}(W\mid O_A)\) to the right-hand side before averaging over \(A\), while the exact expected conditional variance contributes \(q\operatorname{Var}(W\mid O_A)\). Any nonatomic part adds a nonnegative term to the latter. More flexibly, one may use any coupling of both copies with the correct conditional marginal given \(R\), with factor \(1/4\) instead of \(1/2\). Select this coupling before drawing the independent flags \(A\) conditional on \(R\). On an equal-orbit event, subtract the same conditional source mean from both sources and use \(|a-b|^2\le2|a|^2+2|b|^2\). If coupled representatives can be gauged to agree outside \(D(\theta,\theta')\), then \(b\ge1-\varepsilon_{D(\theta,\theta')}(R)\). Uncoupled continuous shapes generally give a weak equality test. A useful coupling must preserve the true hidden marginal and carry source differences on geometrically sparse changes.

### Why bridges can matter

Take two four-cycles joined by a single bridge. Let the cycle holonomies at the bridge endpoints both be \(i\), and compare bridge labels \(1\) and \(j\), with fixed radii. Transporting one loop along the bridge and multiplying the holonomies gives scalar trace of \(i^2=-1\) in the first configuration and of \(i(ji\bar j)=1\) in the second. Every individual simple cycle has identical restricted orbit in the two inputs. The full revealed orbit distinguishes them exactly when both cycles and the bridge are open. If the bridge is erased, the two loop gauges can be chosen separately. If either cycle is broken, that endpoint side is a tree, so its gauge can be chosen when extending away from the other side. The distinguishing event has probability \(p^9\) at common flag rate \(p\), compared with \(p^4\) for one changed holonomy on a single square. This realizes a bridge in the 2-core and shows why a union over simple cycles meeting \(D\) would miss some source information.

## Gauge-invariant massive control with redundant distant holonomies

Take a finite connected degree-bounded bipartite lattice graph with \(N\) vertex-disjoint squares. Choose each square's distinguished edge label to be the same bit \(B\in\{-1,1\}\), and give all other edges label \(1\). Apply a common draw of independent Haar vertex gauges to all time slices. The bit follows a stationary reversible two-state Markov chain with eigenvalues \(1\) and \(\lambda=e^{-a m_0}\), \(m_0>0\). These central link configurations have exactly two spatial gauge orbits, identified by the gauge-invariant first-square holonomy \(W=B_X\). The transfer on the two-dimensional physical space is positive, with gap exactly \(m_0\) in physical energy units. This singular prior serves as a control for general gauge-invariant priors. Its temporal transfer is specified independently of the Gaussian observations and lacks the Wilson terminal-seam calibration \(P=\mathcal Q_\beta^*\mathcal Q_\beta\) at prescribed \(\beta\).

For consecutive slices, \(R\) reveals only whether the bit flipped. That event has probability \((1-\lambda)/2\) and is independent of \(W\). On a flip the distinguished signal edges are zero and the remaining signal edges contain no information on \(W\). On no flip every signal radius is two. For the Gaussian observations of each selected square, gauge invariance removes the vertex gauges, and the randomness used on distinct squares is independent conditional on the common bit. Let \(H_j=B_{C_j}(U)\) be the scalar product around square \(j\), conjugating reversed links. Then

\[
\mathbb E[H_j\mid B,\text{no flip}]=16t^2B,\qquad
\operatorname{Var}(H_j\mid B,\text{no flip})=\frac{(4+4t)^4-(4t)^4}{4}.
\]

For the second moment, remove the gauges and the central sign to obtain a product of four independent quaternions \(m+G\), \(m=2\sqrt t\). If \(L_k\) is the expected squared norm after \(k\) products and \(F_k\) the expected square of the scalar component, independence and isotropy give \(L_k=(m^2+4)^k\), \(F_{k+1}=m^2F_k+L_k\) and \(F_0=1\). This yields the stated variance. The sign of \(\sum_j H_j\) has squared-error risk at most four times its misclassification probability. Chebyshev conditional on the bit yields

\[
\mathbb E\operatorname{Var}(W\mid R,U)\le \frac{1-\lambda}{2}+
\frac{(1+t)^4-t^4}{Nt^4}.
\tag{5}
\]

When the exact radii are withheld, the same square statistic has squared-error at most four on flips, giving \(2(1-\lambda)\) in place of the first term. With \(t=1/n, N=n^6, \lambda=1-1/n^2\), either risk tends to zero while \(a=-\log\lambda/m_0\to0\) and the physical gap stays \(m_0\). Every source is still the first local holonomy, with radial-conditional variance one. The distant squares carry copies of the same source information. At fixed cutoff the selected squares contribute \(N(1+\lambda)^2\) to COL-28's coefficient since \(\mathbb E[W B_{C_j}(S)]=16(1+\lambda)/2\). On a graph consisting of squares joined by bridges there are no additional four-cycle terms.

The exact tests in `check.py` enumerate reveal patterns for the changed square, spectator squares and non-Abelian bridge. They also verify the rational moment recurrence and evaluate (5) on a sequence with fixed physical mass. The erasure argument pays the angular observation cost of changed cores. Estimating how much variance of a true Wilson source survives exact radii and exterior information, or constructing a true-law coupling that carries that source on sparse changes, remains the input needed to turn (3) or (4) into an unconditional physical window.
