# PM3 — adaptive actual thermal proposals drive a complete residual moment

**PROVED-DRAFT; conditional exact-sampling theorem.** This sharpens PM1's landmark-existence interface. It bounds the deterministic residual moment itself after a specified number of *proposals*, including rejected proposals. It does not assert an efficient Wilson sampler, cheap actual-kernel evaluations, or a physical heat budget.

## 1. Same physical measure, adaptive native projection

Use C=A^N/Tr A^N from PM1, with Tr C=1, ||C||=1/Z, N even, and actual thermal law nu(dx)=C(x,x)dx. Let G be the eight-element electric center group. All configurations are complete spatial configurations under the original Gauss-projected Wilson law.

Start with the empty center-invariant feature space S_0, F_0=0, E_0=C. At each proposal k+1:

1. Draw x from nu, independently of the previous proposals conditional on the current history; draw an independent uniform number u in [0,1].
2. Accept if u<=E_k(x,x)/C(x,x). If E_k(x,x)=0, reject. Since 0<=E_k<=C, this probability lies in [0,1]. The actual kernel C is strictly positive on its diagonal.
3. On acceptance, add all center transforms of C^(1/2)(.,x) to S_k and rebuild the exact native projection F_(k+1)=C^(1/2)P_(S_(k+1))C^(1/2). On rejection, leave it unchanged.

Common scalar factors cancel from the acceptance ratio and from the native formulas. The new space has rank at most8k after k proposals. No pointwise positive transition law is assigned to E_k(x,y) for x!=y; such values may be negative. Only its nonnegative diagonal is used as a probability.

For a single accepted point without the extra center orbit, the exact Cholesky update is

    E' = E - |E(.,x)><E(.,x)|/E(x,x).                    (PM3.1)

This follows by projecting out the component of the new midpoint feature orthogonal to the old feature space. Including the entire center orbit can only decrease the residual further in positive-semidefinite order. Thus (PM3.1) is a conservative bound for the center-complete construction, including dependent orbit columns and singular Gram matrices. Exact zero new directions are skipped.

The accepted-point distribution, conditional on E and acceptance, is E(x,x)dx/Tr E. Its total acceptance probability is Tr E. Although the accepted points are adapted and dependent, all proposals are drawn from the same actual thermal law. They must not be fed into TC7 as independent samples.

## 2. A higher-moment decrease per proposal

For positive compact trace-class operators 0<=B<=D and any integer p>=2,

    Tr B^p <= Tr(D^(p-1) B).                             (PM3.2)

Proof: diagonalize B with eigenvectors v_j and eigenvalues b_j. Scalar Jensen applied to the spectral measure of D gives

    <v_j,D^(p-1)v_j> >= <v_j,Dv_j>^(p-1) >= b_j^(p-1).

Multiply by b_j and sum. All terms are nonnegative and bounded by trace-class quantities, so monotone convergence justifies the infinite sum. This is a trace inequality; the false assertion that D↦D^(p-1) is operator monotone is not used.

Apply (PM3.2) with D=E and B equal to the single-point residual (PM3.1). Trace monotonicity under the extra orbit projection then proves that the decrease on acceptance is at least

    Tr E^p-Tr E_next^p
       >= [E^(p+1)](x,x)/E(x,x).                        (PM3.3)

Multiplying by the actual proposal density C(x,x) and acceptance probability E(x,x)/C(x,x), and integrating, gives the exact useful cancellation

    E[Tr E_next^p | E] <= Tr E^p-Tr E^(p+1).             (PM3.4)

Every zero pivot contributes zero. For p=1 the single-point operator expectation is exactly E-E^2, and the full orbit satisfies the corresponding operator upper bound. We use (PM3.4), not a bound on the norm of the *mean* residual, to control all random omitted modes.

This is where the physical proposal normalization matters. A Haar proposal substituted without its actual density would not give (PM3.4).

## 3. Solve the full-spectrum moment recurrence

Write r=p-1 and m_k=E Tr E_k^p. Hölder applied to the positive eigenvalues, together with Tr E_k<=1, gives

    Tr E_k^(p+1) >= (Tr E_k^p)^(p/(p-1)).               (PM3.5)

For clarity, the interpolation identity is

    sum e_j^p <= (sum e_j^(p+1))^((p-1)/p)
                                      (sum e_j)^(1/p).

Scalar Jensen over the proposal history now yields

    m_(k+1) <= m_k-m_k^(1+1/r),       m_0<=Z^(-r).       (PM3.6)

If 0<m_k<1, put v_k=m_k^(-1/r). The inequality

    (1-y)^(-1/r)>=1+y/r       (0<=y<1)

implies v_(k+1)>=v_k+1/r. If a moment is zero it stays zero; if m_k=1, (PM3.6) forces the next moment to vanish. Thus all cases satisfy

    E Tr E_k^p <= [Z+k/(p-1)]^(-(p-1)).                  (PM3.7)

This argument is on the entire physical Hilbert space. There is no cutoff in eigenvectors, centers, or rare source supports.

## 4. A linear heat-budget, inverse-linear accuracy proposal bound

Fix 0<eta,delta<1 and a proved physical budget Z<=Z_*. Choose an integer

    r>=max(1,ceil(log(Z_*/(delta eta)))),    p=r+1,
    k>=ceil(Z_* r (exp(1)/eta-1)).                       (PM3.8)

Markov applied to the nonnegative exact moment and (PM3.7) gives

    Pr{(Tr E_k^p)^(1/p)>eta/Z}
       <= Z eta^(-p) [1+k/(rZ)]^(-r)
       <= (Z/eta) exp(-r) <= delta.                     (PM3.9)

Therefore a deterministic residual certificate with tau_p<=(eta/Z) exists after at most

    O((Z_*/eta) log(exp(1)*Z_*/(delta eta)))

actual thermal proposals, with probability at least1-delta, and rank at most8k. Compared with TC7's covariance discovery bound, the accuracy factor is inverse-linear rather than inverse-quadratic. PM1's high-moment conversion and the new rejection update use different routes; this theorem controls the moment directly and does not apply TC7 to the adapted accepted points.

To obtain a passing spectral test, compute actual finite ell,v and the moment enclosure as in PM2. On (PM3.9)'s good event,

    ell_exact>=(1-eta)/Z,
    v_exact<=q_phys(t)/Z,
    (v_exact+tau_p)/ell_exact <= (q_phys(t)+eta)/(1-eta).  (PM3.10)

If a true margin q_phys(t)<=q0<1 exists and 2eta<1-q0, sufficiently accurate deterministic integration will therefore certify it at this proposal budget. Whether the actual four-dimensional target has a uniform q0 and Z_* is still OPEN. The deterministic test, once evaluated, is valid without any sampling assertion; the sampling theorem only bounds discovery cost.

## 5. Exactness, costs, and adversarial controls

The proposal count is not a wall-clock complexity bound. Each accepted orbit may require new continuous endpoint-kernel integrals; PM2's direct evaluation of the final moment uses kernels to time(p+1)t. PM4 provides an alternative for even moments with a shorter primitive propagator but a separately paid two-endpoint integral. Poor Gram conditioning and numerical cancellation remain explicit prices. The thermal measure is the genuine periodic Wilson slab marginal. Neither an efficient exact sampler nor a certified mixing bound for a practical Gibbs chain is furnished.

A low acceptance rate is already included: k counts every proposed configuration. No uncharged factor1/Tr E is concealed in (PM3.8). A source-free Haar or product-link proposal is not allowed without a comparison. If a different proposal has a history-uniform density lower bound a times nu, while the same acceptance ratio is used, (PM3.4) weakens to a Tr E^(p+1) and k in(PM3.7) becomes ak. This direct consequence counts zero new events and is only useful when that *actual* density bound is proved.

An explicit finite PSD residual with negative off-diagonal entries is included in the replay: the acceptance law remains valid, whereas treating its entries as transition probabilities fails. Noncommuting residual tests check(PM3.2)–(PM3.4) exactly with rational matrices. These are algebraic controls, not Wilson samples. The separate magnetic-native check integrates a genuine continuous magnetic Wilson graph with an infinite representation tail; it does not establish the proposal theorem's sampling assumptions on the target torus.

Adding a slow free winding spectator still changes the complete spectrum and prevents a uniform passing physical margin. The selection algorithm does not make an ungapped theory gapped. The U(1) and Gaussian controls from the prior packets remain admitted.

## 6. Primary proofs read and exact novelty scope

The pre-lookup trigger and its transparent wall-clock typo correction are in ROOT-TRIGGERS.md. Read Y. Chen, E. N. Epperly, J. A. Tropp and R. J. Webber, *Randomly pivoted Cholesky: Practical approximation of a kernel matrix with few entry evaluations*, arXiv:2207.06503v6, Sections5.1–5.2, expected-residual formula(5.3), complete proof of Lemma5.3 and Theorem5.1's use of the conditional residual. Downloaded PDF SHA256 `65c5c12ce1c83eb8a8679b9f51c01f768170cc7d2f3c3875d02abe683e62874c`, https://arxiv.org/pdf/2207.06503 .

Also read E. N. Epperly, J. A. Tropp and R. J. Webber, *Embrace rejection: Kernel matrix approximation by accelerated randomly pivoted Cholesky*, arXiv:2410.03969v3, Section2.1 and the full rejection-law derivation through Section2.2, PDF pages6–7. SHA256 `756db5b3b45f9dad203fd7ebf68bcb01c0c7d8c144dae803e6906c8f94a7c684`, https://arxiv.org/pdf/2410.03969 . Their finite matrix operation counts and empirical speedups are not claimed for continuous Wilson integrals.

The new single return is the actual thermally normalized, center-complete, infinite-spectrum *higher-moment per-proposal* drift and its explicit physical-scale certification budget(PM3.8). Ordinary pivoting, the generic native formula, source lookup, and the exact checks add zero events. A same-model internal algebra audit by positive_kernel39 found no failure in the moment, recurrence, or center-orbit step; this is not an external independent review or formal proof.
