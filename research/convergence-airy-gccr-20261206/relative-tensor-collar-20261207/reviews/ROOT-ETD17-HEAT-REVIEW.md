# Root analytical review: ETD17 positive heat mixture and paid prefix

2026-12-07. Reviewed the actual manuscript at `aa1ab7f2ee49fe6f4ecc0a6d21b187b2bb4f745b`, unchanged from its pinned `dfc261b06b0ef22f5e3114f19fd6fadbf75814a4` proof. This is a **zero-cycle concurrent analytical review**, not the author's checker replay or a new external session. Read [Matsumoto–Yor, math/0511517](https://arxiv.org/pdf/math/0511517), §2, the conditional Bessel-process relation (2.8), printed p.316 probability-transform display and (2.10). Also read the actual historical [MR3 no-divisibility proof](../../etd11-actual-law-20261206/response/MR3-WILSON-HEAT-DIVISIBILITY.md).

## 1. R6: the transform really has the required positive probability law

The primary source defines a probability measure eta_beta on positive time with Laplace transform I_|nu|(beta)/I_0(beta) at nu²/2. The tilt

nu_beta(dt) = [I_0(beta)/I_1(beta)] exp(-t/2) eta_beta(dt)

has mass one. With unit-radius S3 heat generator Delta/2, its d-th multiplier is exactly I_d(beta)/I_1(beta), since the heat exponent (d²-1)t/2 plus the tilt t/2 equals d²t/2. Absolute interchange is justified by the complete, finite positive sum sum_d d² I_d(beta)/I_1(beta). Consequently the normalized Wilson weight is exactly the positive mixture stated in R6. No assumption about independent face holonomies is used.

At finite lattice size, Tonelli applies to the positive augmented integrand. An arbitrary fixed nonnegative link/label source W is retained exactly, even if it couples internal links. Given those links and labels, the clocks are conditionally independent. This conditional statement does not make the original gauge variables or the marginal clocks independent.

**Verdict:** scoped analytical PASS. The external probability identity is adopted from the actual primary paper; it is not a newly proved result of either research head.

## 2. R7: check the full representation tail, including the posterior denominator

Let m=ceil(16 beta), beta>=1. The transformed heat integral is bounded by

sum_(d>=1) d² I_sqrt(d²+m²)(beta)/I_1(beta).

Monotonicity in real order follows directly from the positive Hartman–Watson transform. For d<=m, sum d²<=m³. For d=m+j, the defining positive Bessel series gives I_(n+1)/I_n<=beta/[2(n+1)]<=1/32 once n>=m; (m+j)²<=m²(j+1)² and sum_(j>=1)(j+1)²/32^j<=1/7. Thus 2m³ I_m/I_1 is a valid whole-tail bound.

Multiplying the integer-order inequalities gives

I_m/I_1 <= (2/beta)(e beta/(2m))^m <= 2·8^(-m).

The actual density denominator obeys f_beta(g)>=exp(-2 beta), uniformly in g. Exponential Markov at t0=1/(16 beta) therefore yields the manuscript's

delta_beta = 4(17 beta)^3 exp(-20 beta).

The exponent check is literal: m²/(32 beta)<=289 beta/32, 2 beta is the posterior denominator price, and m log8>32 beta, so the remaining exponent is less than -20 beta. No asymptotic density approximation or finite spin cutoff enters this proof. Use min(1,delta_beta) as a probability bound and require delta_beta<1 for a nontrivial positive prefix.

For P=O(a^-4) and the **stipulated**, not constructively derived, tuning beta=(11/(3 pi²)+o(1))log(1/a), P delta_beta tends to zero because 220/(3 pi²)-4>0. The same union bound holds for each admissible label, endpoint and fixed link/label source, since the posterior bound is pointwise. This is a good event for auxiliary clocks, not for raw monopoles or smooth gauge fields.

**Verdict:** scoped analytical PASS. This review does not claim to have sampled the Hartman–Watson density or replayed the author's unavailable archive.

## 3. R8: the prefix pays a nonzero error, resolving the MR3 issue

Set f^G(g)=int_(t>=t0) H_t(g)nu_beta(dt). Positivity and R7 give

(1-delta_beta) f_beta <= f^G <= f_beta,
f^G=H_t0*rho_beta

with rho_beta a positive subprobability measure. For P faces and any common fixed source, the complete weight ratio lies in [c,1], c=(1-delta_beta)^P. Thus Z_h^G/Z_h lies in [c,1] for every sector h, and

|log[(Z_1^G/Z_0^G)/(Z_1/Z_0)]| <= -log c.

There is no extra factor two: both individual log retention factors lie in [log c,0]. The normalized original link law is a marginal of the joint law, while the truncated one is the marginal conditioned on all clocks good. Hence their TV distance is at most 1-c.

To make the word affinity unambiguous, let z_m(y) be unnormalized pushforward densities and z_m^G their truncated counterparts. Both conventions satisfy the claimed bracket:

- normalized affinity A_N = int sqrt(z_0 z_1)/sqrt(Z_0 Z_1);
- common-mass affinity A_C = 2 int sqrt(z_0 z_1)/(Z_0+Z_1).

For either, c A<=A^G<=A/c, by c z_m<=z_m^G<=z_m. These statements permit internal positive sources but not a source that is changed during comparison or depends on the newly introduced clocks.

MR3 proves that the **exact** finite-beta Wilson kernel cannot equal H_t*mu for a fixed positive t and any finite measure mu: inverse-heat Fourier coefficients grow without bound. R6 is a mixture over times approaching zero, and R8 factors only f^G, not f_beta. The strictly positive discarded part contains the Fourier tail that obstructed exact divisibility. Even a uniform relative error tending to zero does not control inverse-heat norms. The heat convention differs by a factor four; the no-go holds for every positive time in either convention.

**Verdict:** scoped analytical PASS. Preserve both MR3 and R8; neither refutes the other.

## 4. Four-dimensional sewing and sources still need their own proof

Two heat factors combine by convolution only when the eliminated group variable has exactly the required series dependence. A four-dimensional link participates in six plaquettes. Its other four factors, fixed endpoint carriers and internal sources cannot be deleted. RN2's common-tree normalization and PB2's interface price describe the same unresolved bookkeeping from complementary coordinates.

R6–R8's arbitrary-W comparison must not be transferred for free to R9's source-free typed even-circuit expansion. At fixed projective variables, a non-center-even source contributes Fourier components W_A and changes the allowed currents to partial J=A, exactly as in ES3. R9's pointwise clock-posterior identities remain valid for every fixed link/label W, but the resulting graph expansion must retain these currents or restrict to the explicitly compatible source class. Global center neutrality alone is insufficient. See the separate ES heat review for this qualification.

The new **P1-POSITIVE-HEAT-NETWORK** route is retained as the live primary route. Relative tensor/class scalars from this packet are a complementary downstream input. Auxiliary heat smoothing is not a physical Euclidean-time gap, and no center balance, four-dimensional RG, infinite-volume or continuum gate is promoted by this review.
