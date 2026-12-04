# 2026-12-04 · YM transfer experiments (T06–T09)

These are elementary conditional lemmas / research diagnostics synthesized from public research methods. Not claims of mathematical originality or Wilson mass-gap proof. All physical use requires the same target, state, normalization, fixed physical slab, and valid limits. B below is a finite normalized defect or a rigorously certified lower frame operator, 0≤B≤I, e.g. from T02 and Net-step. No use of artificial transfer eigenvalues as physical states.

## T06. RH-style common-main-term and local normalization

Let n≤D, H≥0, m>0, E_A,E_C,δ≥0, and suppose two *independently established* bounds for one covolume c are c≤n(H−mR+E_A) and c+2δ≥D(H−E_C). Then

  mR≤ E_A+(D/n)E_C+2δ/n + (1−D/n)H
      ≤ E_A+(D/n)E_C+2δ/n.

Proof: subtraction; sign from n≤D and H≥0. When n≥θD, bound the two ratios by 1/θ. In the RH proof, the difficult arithmetic lower bound has additional near-full-span prerequisites. This formal rearrangement does not supply any such lower bound.

For Wilson, candidate c might be a log Gram determinant or a relative log trace/pressure derived from the same reflection-positive transfer. The two estimates must refer to exactly the same object and share the same H. The independent lower bound must not be inferred from the upper bound. Large beta, volume and source renormalization factors should be cancelled only by an actual identity or a controlled signed remainder.

Counterexample warning: an averaged determinant lower bound exp(-C d) for d×d B does NOT bound λ_min uniformly; B=diag(exp(-Cd),1,...,1) saturates it. For 0<B≤I the stronger *unnormalized* log-det budget −log det B≤C gives λ_min≥exp(−C). Alternatively for unit v and any orthonormal basis adapted to v, the conditional ratio det B / det(B|v⊥)=1/<v,B^{-1}v>. If that ratio is uniformly ≥γ for all v, B≥γI. A full-space average cannot replace the all-directions condition. Singular B must first be handled; do not divide by zero.

## T07. Balanced amplification depth

Suppose a legitimate sequence of m distinct extensions has gain m R and costs at most A_N+B_N m^p (p>1, A_N,B_N>0) in the same units. Then

  R≤A_N/m+B_N m^{p−1}.

For continuous m>0 the minimizing depth is m*=(A_N/((p−1)B_N))^{1/p}; impose integer and admissible range and re-evaluate. If p=2, A_N=N^−s and B_N=N^−t, with t>s, m*≈N^{(t−s)/2}; minimum =2N^{−(s+t)/2}. This is an optimization lemma, not the GRH proof and not a claim about YM costs. Gain or remainder derived by simply raising an identical inequality to the m-th power may have error O(m) and gives no improvement.

YM use: decide window length / number of legitimate blocks / spatial dictionary expansion jointly rather than grow each arbitrarily. Measure A_N,B_N,p against original Wilson action and preserve target physical h. If costs include exponentially growing support, the power model may be false; report that failure. Need separately prove gain, extension error, and admissible range.

## T08. Filtered replicated trace test: amplify one hidden low eigenvalue

Aim: convert a statement about most eigenvalues to an exact finite-space lowest-eigenvalue exclusion without pretending that normalized trace controls minimum on its own.

Let 0≤B≤I on a d-dimensional space, d≥1. Fix thresholds 0≤g_-<g_+≤1. For any ε=1/(4d), pick a polynomial f mapping [0,1] to [0,1] with f(t)≤ε for t≤g_- and f(t)≥1−ε for t≥g_+. Such a filter exists explicitly: let q=(g_-+g_+)/2 and f_L(t)=Σ_{k≥ceil(Lq)} binom(L,k) t^k(1−t)^{L−k}, the binomial upper tail. Hoeffding gives both errors ≤exp(−L(g_+−g_-)²/2); choose L≥2log(4d)/(g_+−g_-)² (ceil Lq respects strict lower-tail event). This is a positive Bernstein polynomial, not a signed approximation or a spectral gap assumption.

Consider F_d=(tr f(B)/d)^d, the normalized trace of f(B)^{⊗d} for independent tensor copies. If B has even one eigenvalue ≤g_-, F_d≤(1−(1−ε)/d)^d≤exp(−1+ε)≤exp(−3/4)<1/2.
If all eigenvalues ≥g_+, then F_d≥(1−ε)^d≥1−dε=3/4.

Therefore a rigorous lower bound F_d>1/2 excludes even a single eigenvalue ≤g_-; all eigenvalues ≥g_+ suffice for the test. This test has a margin band. It is equivalent to very tight normalized filtered-trace budget, not an inexpensive shortcut: error in tr f(B)/d must be controlled on the order of 1/d. No need to form the tensor product; factorization is exact only for independent tensor copies of the same operator. A same-field replica, phase mixture, or physical interacting composite is not automatically an independent tensor copy. Do not assume a physical replication lift.

For certified B on physical target Gram support, the criterion can replace explicit smallest eigenvalue calculation when polynomial trace moments can be certified uniformly in target dimension and all cross terms. If only a partial spectrum or fixed source sector is tested, the result says nothing about missing directions. Potential research question: obtain a Wilson-specific trace-defect estimate stringent enough to pay 1/d error. Numerical examples and exact finite checks do not provide it.

Simple cold-start capsule: Given B contraction, dimension d, a one-sided threshold filter with error ≤1/(4d). Find an independent-copy aggregate that detects one hidden low eigenvalue with a dimension-free separation. Derive thresholds and then state what this does not prove.

## T09. Reach/Split perturbation budget with the quantifier explicitly paid

Let H_n be nested Hilbert spaces and D_n self-adjoint positive contractions on them. Assume for all n (identified by isometric embeddings) ||D_{n+1}|_{H_n}^{compression}−D_n||≤e_n. If the quadratic forms converge on the union to a bounded D∞ and at each n D_n≥γ_n I, then for fixed n on H_n,

  D∞|_{H_n}^{compression} ≥ (γ_n−Σ_{k≥n}e_k) I.

Proof: telescope compressed quadratic forms, then pass to the limit. If an unbounded sequence of nested prefixes has γ_n−tail_n≥γ*>0, density yields D∞≥γ* I. Merely γ_n>0 at every finite n is not sufficient: diag(1,1/2,1/3,...) is exactly consistent across prefixes with e_n=0, each has γ_n=1/n, and the limit has no positive lower spectral bound. A valid transfer can use a relative Gram/support version with the corresponding form inequality; the contraction alone does not give it.

This is the quantifier distinction between ISP proof (one pair of vectors has a witness with a stage-dependent margin) and YM gap (every normalized nonvacuum vector has a common margin). ISP's choose-next-error-after-old-margin discipline transfers, its nonselfadjoint counterexample and pair-dependent positivity do not. In actual YM, the target positive-energy sector and limiting OS Gram must be matched, not invented as fixed nested finite subspaces. Direct tasks: pay genuine cross-stage physical compression error and prove γ_n−tail stays uniformly positive, or find an alternative whole-space operator inequality.

## Reproducibility checks

The inline inequalities are elementary; the companion 1204-CHECKS.json records exact rational arithmetic diagnostics for the filtered trace implication and the balanced-depth model (no Lean or Wilson simulation). The source of motivation is public, but these lemmas are standard analysis/linear algebra manipulations. All claims remain conditional.
