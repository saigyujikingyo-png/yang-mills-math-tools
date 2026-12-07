# SW3 — positive all-spin Wilson approximation with the common scalar retained

Baseline `474aa90ee9d2a8e119bbfeb50c74b05243977103`; target `P1-REPAIRED-PHYSICAL-CLASS-BALANCE`. Status: `PROVED-DRAFT`. This is a quantitative certification interface, not a lower bound on the unknown physical class overlap.

## 1. Trigger, retrieval and distilled operation

SW2 exposed the unpaid magnetic/source price of an electric low-rank surrogate. Sharp character cutoffs do not automatically preserve the pointwise positivity needed by the common-measure affinity. A new SciSpace search located Poisson-uniformization work. Primary PDFs read: Glynn, *Upper bounds on Poisson tail probabilities* (1987), §§1–2; Fox–Glynn, *Computing Poisson probabilities* (1988), §§1–3. The distilled operation is to represent an exponential remainder by a **positive** Poisson tail, preserving a finite polynomial below the original positive kernel. The following Wilson adaptation is derived here; it is not a theorem those papers assert about gauge theory.

## 2. SW3.1 — local relative positive polynomial envelope

For beta>=0 and -1<=t<=1 define

    p_{beta,J}(t) = exp(-beta) sum_{k=0}^J [beta(1+t)]^k/k!,
    r_{beta,J} = Pr{Poisson(2 beta)>J}.

Then p is strictly positive, has polynomial degree J, and

    (1-r_{beta,J}) exp(beta t) <= p_{beta,J}(t) <= exp(beta t).   (1)

Proof: the ratio p/exp(beta t) is exactly Pr{Poisson(beta(1+t))<=J}. The upper tail is increasing in its mean: couple Poisson(lambda_2) as Poisson(lambda_1) plus an independent nonnegative Poisson increment. The mean ranges from 0 to 2 beta. No plaquette smallness or small-coupling condition occurs.

Put t=s_p w_p(U), with s_p in {+1,-1} any prescribed twist and w_p=tr(U_p)/2. Thus (1) applies to the **actual** twisted Wilson factor, including frustrated sheets.

For ordinary SU(2) t=w, the character expansion of p has nonnegative coefficients: 1+w=chi_0+chi_{1/2}/2, and products of characters have nonnegative fusion multiplicities. The largest plaquette spin is J/2. The negative-twist coefficients acquire the usual center parity, while the pointwise factor stays strictly positive. This is a positive polynomial approximation, not a sharp deletion of the Wilson character tail; some low-spin coefficients also change.

## 3. SW3.2 — arbitrary positive source and common physical integration

Consider a finite actual Wilson block with replaced plaquette set P. Couplings and cutoffs may vary. Define

    kappa = product_{p in P}(1-r_{beta_p,J_p}),  eta=-log(kappa).

Retain all other Wilson factors, all fixed twist/neutral labels, arbitrary nonnegative source factors h_s(U), and any common nonnegative coarse integration kernel. The source can depend on internal fields; unlike AS3, this comparison does not require exterior measurability. Assume only finite nonzero total masses. Let z_s(y) be the resulting unnormalized sector density and z_{s,J}(y) the same construction with (1) substituted. Positivity of integration gives

    kappa z_s(y) <= z_{s,J}(y) <= z_s(y), s=+,-.                 (2)

The statement remains true after inserting the same measurable good-event indicator, including AS3's density event, or repaired-class indicators. It does not restore any conditional independence lost under those events.

Write Z_s=integral z_s and

    A = 2 integral sqrt(z_+ z_-)/(Z_+ + Z_-).

The true common normalization is retained. From (2), both the geometric-mean numerator and total denominator lie between kappa times their originals and their originals. Hence

    kappa A_J <= A <= kappa^-1 A_J,                            (3)
    |log(Z_{+,J}/Z_{-,J})-log(Z_+/Z_-)| <= eta.                 (4)

Equations (3)–(4) are source-uniform and include all spins. They make no assertion that A_J is bounded below. They do not replace the mixture affinity by the normalized-sector Hellinger affinity.

With AS3's independently paid density restriction, the direct concatenation is

    A >= (1-exp(-t)) kappa A_{G,J},                            (5)

where A_{G,J} must be computed from the genuinely integrated, restricted polynomial law. No old layer-product formula is reused.

## 4. SW3.3 — explicit cutoff and exact rational tail certificate

Let lambda=2 beta and k=J+1>lambda. Exponential Markov at u=log(k/lambda) yields

    r <= exp[-k log(k/lambda)+k-lambda].                        (6)

At u=log 2 the simpler bound is r<=exp(lambda-k log 2). Therefore for P factors and a target 0<delta<1, it suffices to choose

    J+1 >= [2 beta + log(P/delta)]/log 2.                      (7)

Then r<=delta/P and kappa=(1-r)^P>=1-delta. A coarser convenient sufficient condition is J+1>=4 beta+2 log(P/delta). Unequal plaquette budgets can be assigned separately and summed.

For a fully rational check at rational beta, use J+2>lambda and any N>=0:

    r <= {lambda^(J+1)/(J+1)!}
          /{(1-lambda/(J+2)) sum_{k=0}^N lambda^k/k!}.          (8)

The tail terms after the first have ratio at most lambda/(J+2); the denominator partial sum is a lower bound on exp(lambda). This proves (8) without a floating-point Poisson CDF. The checker uses exact Fraction arithmetic and verifies P times this bound <=delta.

Conditionally on beta(a)=O(log(1/a)) and P(a)=O(a^-4) at fixed physical volume, (7) requires J(a)=O(log(1/a)) for fixed delta. This is a tail-payment statement, not a derivation of the running coupling or a physical coarse truncation of fixed dimension.

## 5. SW3.4 — actual Wilson transfer/GCCR norm interface

Suppose a reflection-symmetric finite block yields a compact self-adjoint nonnegative integral kernel T on the same boundary L2 space, and use the same symmetric cutoffs for T_J. The actual pointwise kernels satisfy kappa T(x,y)<=T_J(x,y)<=T(x,y). This is an entrywise statement, **not** an assertion of Loewner order.

For any f,

    |(T-T_J)f| <= (1-kappa) T|f|,

so ||T-T_J|| <= (1-kappa)||T||. For these symmetric nonnegative kernels the operator norm is their positive Perron eigenvalue. Positivity order gives kappa lambda_0(T)<=lambda_0(T_J)<=lambda_0(T). Consequently

    ||T/lambda_0(T)-T_J/lambda_0(T_J)|| <= 2(1-kappa).          (9)

One obtains (9) by splitting the difference using denominator lambda_0(T); the two summands are each at most 1-kappa. This does not require identifying the two Perron eigenvectors. Weyl's variational inequality therefore gives for their ordered eigenvalue ratios

    |lambda_j(T)/lambda_0(T)-lambda_j(T_J)/lambda_0(T_J)|
       <= 2(1-kappa).                                        (10)

For fixed orthogonal GCCR projections E,O on this same space, every block error E(P-P_J)O, O(P-P_J)O, E(P-P_J)E is bounded by the same amount. A source-dependent projection or changing Perron-centered subspace requires an additional comparison; (9) does not waive it. If a symmetric block is built from finitely many ordinary Wilson plaquettes, with no extra boundary source or geometric class indicator, and private integrations are ordinary Haar integrations, T_J has finite Peter–Weyl boundary range. A boundary link touches at most six 4D plaquettes, so its spin is at most 3J for a common cutoff, with a conservative unconstrained boundary dimension bound

    [sum_{n=0}^{6J}(n+1)^2]^{|E_boundary|}.

Gauge projection can reduce this bound. A polynomial endpoint multiplier adds its own representation degree to this spin cap. A fixed bounded nonnegative **separable** endpoint multiplier h(x)h(y) preserves finite rank of M_h T_J M_h, but a nonpolynomial h can spread its range over infinitely many Peter–Weyl spins. Thus finite rank survives in that case; the displayed spin cap does not. Boundedness is a sufficient condition ensuring a well-defined compact operator, and reflection symmetry requires the same real multiplier on both endpoints. General repaired-class indicators, arbitrary internally coupled source functions and arbitrary coarse observations preserve (2)–(4) but **need not preserve finite polynomial boundary rank or finite operator rank**. Their integrations still require certified evaluation. No finite-rank claim is made for that general case.

## 6. Adversarial acceptance and remaining gate

The construction holds for U(1) as well. That is appropriate for a rigorous numerical envelope; it is not a nonabelian mass-generation mechanism. The missing input remains a positive uniform A_{G,J}, or a genuine spectral estimate with its physical scaling, for the actual SU(2) law. Nothing in (1)–(10) supplies it. The boundary dimension can grow exponentially with refined interface size even though J grows only logarithmically. Family 381's finite-width cohomological bound cannot remove that cost by identification of vocabulary.

Unlike a fixed-spin experiment, a certified finite calculation combined with (8), (3), and, where applicable, (10) now has an explicit valid return to the infinite-spin Wilson object. This is the new paid sub-interface.

## Sources

- https://web.stanford.edu/~glynn/papers/1987/G87b.pdf
- https://web.stanford.edu/~glynn/papers/1988/FG88.pdf
- Repository ETD11 `ACTUAL-LAW-INTEGRATION.md`, AS3 common-law interface; no historical proof files modified.
