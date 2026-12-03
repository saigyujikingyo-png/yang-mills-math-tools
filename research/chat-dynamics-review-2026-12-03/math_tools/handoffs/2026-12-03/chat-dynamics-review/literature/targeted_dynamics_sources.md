# Targeted sources for the December 3 band-loss / past-loss frontier

Read-only literature review, 2026-12-03. This note does not claim a new Wilson mass-gap estimate. All proposed transfers below retain their unpaid model-specific assumptions.

## 1. Matrix coercivity: Menz 2014

Georg Menz, *A Brascamp–Lieb type covariance estimate*, Electronic Journal of Probability 19 (2014), DOI 10.1214/EJP.v19-2997.

Primary text: https://arxiv.org/pdf/1402.5160

Read: Theorem 2.3, Theorem 2.7, Corollary 3.3, and the random-walk expansion in Section 3.1.

The theorem concerns Euclidean product Gibbs measures. Assume each single-block conditional law has Poincare constant rho_i > 0, uniformly in the other variables, and mixed Hessians obey |nabla_i nabla_j H| <= kappa_ij. The symmetric comparison matrix A has A_ii = rho_i and A_ij = -kappa_ij. If A is positive definite, covariance is bounded by the bilinear form of A^{-1} acting on coordinate gradient L2 norms. A stronger exponentially weighted comparison matrix gives exponential spatial decay. The proof uses a Poisson equation and a directional Poincare estimate for its solution.

Project use: keep the diagonal response margin and the complete matrix of normalized old/new cross terms. A positive comparison matrix, or a weighted Schur row bound, is the right target; individually positive diagonal blocks do not suffice. Banded interactions plus a summable tail can be enough even when the sum of total old/new interaction at every extension is divergent.

Unpaid: the paper does not establish the needed conditional constants or mixed terms for isotropic Wilson. Its literal setting is Euclidean, not a product of compact Lie groups modulo gauge. Any geometric adaptation must handle the metric and gauge constraints. The Poisson operator is auxiliary, not automatically the physical Hamiltonian.

## 2. Two-scale closure: Grunewald–Otto–Villani–Westdickenberg 2009

*A two-scale approach to logarithmic Sobolev inequalities and the hydrodynamic limit*, AIHP 45 (2009), 302–351, DOI 10.1214/07-AIHP200.

Primary text: https://www.numdam.org/article/AIHPB_2009__45_2_302_0.pdf

Read: Theorem 3 and Proposition 20; the coarse-convexity construction in Lemmas 28–29.

For a linear coarse map P with P N P^t = I, assume: uniform conditional/fiber LSI with constant rho; marginal/coarse LSI with constant lambda N; mixed microscopic/macroscopic Hessian norm kappa finite. The full constant is

    rho_hat = (rho + lambda + kappa^2/rho
       - sqrt((rho + lambda + kappa^2/rho)^2 - 4 rho lambda))/2 > 0.

The information in the marginal law is a separate hypothesis. Fast mixing on each fiber does not pay it. Proposition 20 computes how differentiating a conditional mean produces a covariance/score cost, and combines it with the two entropy pieces.

Project use: write a literal conditional/marginal budget for the same source and denominator. A near-end word retaining almost all of the projection onto a restricted past dictionary is not a bound on all coarse memory. The theorem makes that distinction precise. An actual Wilson proof would need a coarse-variable construction whose remaining law can be estimated, not merely bounded conditional variance inside frozen blocks.

Unpaid: neither a suitable gauge-compatible coarse map nor a uniform coarse inequality on the target continuum family is supplied by this theorem. A target-specific weaker source inequality may be more realistic than a full LSI.

## 3. A direct gauge-theory two-scale success: Piazza–Shen 2026

Jack Piazza and Hao Shen, *Log-Sobolev inequality for 2D SU(N) lattice gauge theory at all couplings*, arXiv:2610.35286v1, October 26, 2026.

Primary text: https://arxiv.org/pdf/2610.35286

Read: Theorem 1.1; Section 2 convolution bounds; Section 3 disintegration; Section 4 marginal Hessian bound.

For every fixed beta and N the two-dimensional Wilson measure has a volume-uniform LSI; the constant depends on beta and N. Block integration is exact group convolution: an m by m block of n = m^2 faces produces w^{*n}(W_boundary). The k-fold convolution approaches Haar in C^2 with an explicit factor r^{k-1}, r = 1 - (1/2)exp(-2 N^2 |beta|). The boundary word has perimeter 4 sqrt(n), and its derivative costs are controlled. After choosing a sufficiently large block, the coarse Hessian is small relative to positive group Ricci curvature. Conditional blocks tensorize, and two-scale estimates complete the proof.

Project use: this is an actual mechanism, not only a sufficient-condition theorem. First integrate a structured set exactly, then control the whole generated effective action and its derivatives, and finally combine conditional and coarse estimates. A four-dimensional analogue needs a norm on the entire generated multiloop action, not just the original plaquette coupling.

Unpaid: the article explicitly says higher-dimensional integration generates larger nonlocal Wilson loops. Its constants are for fixed beta; r tends to 1 as beta grows. Nothing here proves cutoff-uniform four-dimensional control.

## 4. Replica switching and source-weighted connectivity: Shen 2026

Hao Shen, *Anisotropic lattice Yang–Mills: mass gap at semi-strong couplings*, arXiv:2611.39042v1, November 28, 2026 (PDF dated December 1).

Primary text: https://arxiv.org/pdf/2611.39042

Read: Theorems 1.1–1.3; Section 2 replica/mark law; Lemma 3.1; Section 4 box-chain counting; Section 5 higher dimensions.

In four dimensions, beta_12 and beta_34 can be arbitrary finite values, while the other four orientations satisfy N^2 beta_ij <= b_*(4). Plaquette covariances have a volume-uniform exponential bound. The paper states that the proof extends to local bounded observables. It also explicitly says the method does not seem to treat all beta_p large.

Mechanism: two independent full Wilson replicas are augmented with nonnegative marks on weak plaquettes. Conditional mark probabilities are bounded by q = 1-exp(-4 N^2 beta_weak). In each unmarked two-dimensional layer, tree integration removes the exterior exactly. Disconnected observed components admit a replica exchange that reverses the covariance integrand and preserves the remaining measure. Hence covariance is supported only on a connection event. A combinatorial count of connecting box chains, combined with small mark activities, yields the exponential estimate. This is not a claim that an arbitrary heatbath algorithm mixes quickly.

The following interface is a direct deduction from such an exchange identity, rather than a theorem already proved for the project's isotropic sources.

Let the augmented law have marginal mu tensor mu, Delta F = F(X)-F(X'), and let A be an event such that

    Cov_mu(F,G) = (1/2) E[Delta F Delta G 1_A].

Define

    alpha_F = E[(Delta F)^2 1_A] / (2 Var_mu(F)).

Then |Corr(F,G)|^2 <= alpha_F alpha_G <= alpha_F. If the same A connects the support of F to an entire boundary sigma-algebra B and the exchange cancellation holds for every B-measurable G, the variational characterization of conditional expectation gives

    ||E[F|B]-E F||_2^2 <= alpha_F Var(F),
    E Var(F|B) >= (1-alpha_F) Var(F).

For nonnegative weights w_j, the aggregate bound only needs control of the variance-weighted average of alpha_{F_j}. It does not require a pointwise lower bound for every signed time combination.

Unpaid: the event must genuinely be common to the whole boundary observable class; for a single pair F,G it only bounds that covariance. An ordinary small P(A) does not control alpha_F if F is concentrated on A. Translating to the project therefore requires source-weighted connectivity, particularly for late propagated or cancelling sources. Extending the replica construction to the target boundary geometry and physical scale is also additional work.

### Fourth-moment payment and sharp rare-event check

The root review adds a useful quantitative way of paying the source weight. By Cauchy–Schwarz,

    alpha_F <= K_F sqrt(P(A)),
    K_F = sqrt(E|F-F'|^4) / (2 Var(F)).

For real centered F with kappa_F = E F^4 / Var(F)^2, independence of the full replicas gives

    E(F-F')^4 = 2 E F^4 + 6 Var(F)^2,
    K_F = sqrt((kappa_F+3)/2).

Consequently a same-source normalized fourth-moment bound plus a connection probability upper bound can pay a strictly positive relative conditional variance, provided K_F sqrt(P(A)) < 1. For a positive weighted source family the estimate may be summed with weights w_j Var(F_j); it is enough to control that aggregate cost. This connects to the project's earlier still-unpaid same-state fourth-moment input. It does not justify borrowing fourth moments from a bare plaquette or a different source.

Sharp warning: let F=G be Bernoulli(epsilon), centered when forming moments, and A={F != F'}. Then P(A)=2 epsilon(1-epsilon) tends to zero but alpha_F=1. In fact kappa_F+3=1/[epsilon(1-epsilon)], so K_F sqrt(P(A))=1 exactly. Thus the fourth-moment cost detects precisely the failure of unweighted rare-event control.

If F is replaced by a propagated residual, its support and transformation under replica exchange must be verified again. One cannot prove exchange cancellation for the bare source and reuse it for a different nonlocal function without a new argument.

The conditional variance here is a probability-space quantity. Before substituting it into a physical bridge inequality, identify the same measure, source, boundary sigma-algebra and normalization as in that inequality. The replica calculation by itself does not construct this identification.

## 5. Stable decomposition: Xu 1992

Jinchao Xu, *Iterative Methods by Space Decomposition and Subspace Correction*, SIAM Review 34 (1992), 581–613, DOI 10.1137/1034116.

Primary text: https://numerik.mi.fu-berlin.de/wiki/SS_2020/NumericsIII_Dokumente/Xu92.pdf

Read: Section 4, in particular conditions (4.2)–(4.3) and Theorem 4.1.

Subspace correction estimates depend on a stable decomposition constant and a strengthened Cauchy–Schwarz interaction constant. In a simple Hilbert-space specialization, if every target v admits v = sum v_i with v_i in V_i and sum ||v_i||^2 <= C ||v||^2, then the orthogonal projections Pi_i satisfy sum ||Pi_i v||^2 >= C^{-1}||v||^2. This follows by pairing the decomposition against v and applying Cauchy–Schwarz.

Project use: construct local or scale-adapted response subspaces and prove a stable reconstruction of each relevant source. This is more informative than adding an arbitrarily large dictionary with no lower frame bound. The strengthened interaction constant naturally connects to the band's weighted cross-block comparison.

Unpaid: proving a stable decomposition uniformly in cutoff, volume and source-table size is itself the required dynamical input. Calling the unknown decomposition an inverse, a coarse mode, or an optimal frame does not construct it. Preconditioning an auxiliary solver does not create a physical mass gap.

## Priorities

1. Near-term: turn normalized source cross costs into a weighted comparison matrix and certify band plus tail, using Menz/Xu as mathematical templates.
2. Mechanism exploration: reproduce the source-weighted replica connection estimate in Shen's anisotropic domain before attempting an isotropic version.
3. Scale closure: use the exact 2D block-convolution example to specify what a 4D effective-action norm must control, including generated loops and coarse marginal memory.

These sources are a targeted selection, not an exhaustive search or a proof of newness.
