# FR3: certify the actual observed response without differentiating an effective-action fit

Date 2026-12-07. Baseline f9e888a. PROVED-DRAFT finite positive-law comparison. No new Wilson overlap value, RG entry theorem or continuum gap is claimed.

## Trigger and primary return

FR2 exposed a genuinely unpaid actual-background susceptibility. To measure it or the sharper observed covariance, one needs the actual coarse pushforward. A fitted beta_F or an APE sample does not specify that density. The prewritten FR3 trigger also identifies a derivative trap: uniform approximation of weights need not approximate their parameter derivatives.

The new SciSpace natural-language query found density-ratio comparison papers. The original Dümbgen–Samworth–Wellner, *Bounding distributional errors via density ratios*, arXiv:1905.03009v6, Proposition 1, equation (2), and its section 5.1 proof (PDF pp. 2–3, 16–17) were read. The distilled mechanism is normalized density-ratio domination and its conditional version; the following Fisher-response adaptation is derived here. Sason–Verdu arXiv:1508.00335v7 was opened only for discovery/introduction and is not a proof dependency.

## FR3.1: a pointwise envelope transfers the ORIGINAL projected score

Let w_t be a differentiable positive unnormalized density on a common finite measure space; common nonnegative source/event factors may be included on their common support. Let p_t=w_t/Z_t. Let Y be the same fixed measurable observation or fixed Markov kernel at every t. Suppose a positive approximation w_{J,t} satisfies

  kappa_t w_t <= w_{J,t} <= w_t, 0<kappa_t<=1.       (1)

No derivative bound on w_J is assumed. Let p_{J,t}=w_{J,t}/Z_{J,t}, let S_t=partial_t log w_t be the ORIGINAL unnormalized score, and suppose its range is at most R_t. Define the probe quantity

  I_hat_J(t)=Var_{p_{J,t}}(E_{p_{J,t}}[S_t|Y]).       (2)

This is not in general the Fisher information of the approximate path. Then

  sqrt(I_Y(t)) <= kappa_t^(-1/2) sqrt(I_hat_J(t))
                  +R_t(1-kappa_t).                 (3)

Consequently the actual geometric Fisher length satisfies

  L_Y <= (1/2) integral_0^1
         [kappa_t^(-1/2) sqrt(I_hat_J(t))
                         +R_t(1-kappa_t)] dt.       (4)

Proof. Integration in (1) gives kappa Z<=Z_J<=Z, so p<=kappa^-1 p_J and p_J<=kappa^-1 p. These bounds survive a common observation and, separately, conditioning on Y: on each fiber the ratio w_J/w remains in [kappa,1], with its own normalizer. In particular the total variation distance of the two conditional laws is at most 1-kappa, by the elementary domination/mixture bound in the source. Thus, writing a(Y)=E_p[S|Y], b(Y)=E_pJ[S|Y],

  |a-b| <= R(1-kappa).

Using standard deviations as quotient L2 norms modulo constants,

  sd_p(a)<=sd_p(b)+sd_p(a-b)
          <=kappa^-1/2 sd_pJ(b)+R(1-kappa).

The first variance comparison follows by taking the infimum over constants in E_p(b-c)^2<=kappa^-1 E_pJ(b-c)^2. Pollard's conditional-score identity, or direct finite differentiation, identifies sd_p(a)=sqrt(I_Y). Integrate with the same factor 1/2 as FR1. This proof also covers a fixed stochastic observation by adjoining its conditional kernel to the common measure.

If the approximation additionally supplies a computable score surrogate S_J with ||S-S_J||_infty<=epsilon_t, one may replace sqrt(I_hat_J) by sd_pJ(E_pJ[S_J|Y])+epsilon_t. Such a derivative/moment error must be stated; it does not follow from (1).

## FR3.2: explicit all-spin price for a Wilson seam response

Use the already proved repository SW3 positive polynomial envelope

  p_{lambda,J}(v)=exp(-|lambda|) sum_{k=0}^J
                  [|lambda|(1+sgn(lambda)v)]^k/k!,
  |v|<=1.

At lambda=0 use p=1. A uniform bound |lambda_p(t)|<=B_p gives

  kappa >= product_p[1-Pr(Poisson(2B_p)>J_p)].       (5)

This pointwise comparison holds with any fixed common positive source, class indicator, boundary condition and coarse kernel. It does not establish that the remaining integral has finite polynomial rank if those retained factors are nonpolynomial. The original score S_t=sum_p dot(lambda_p(t)) w_p is retained as an insertion, even where the approximation is not differentiable in t.

For A simultaneously flipped Wilson factors with lambda_p(t)=(1-2t)beta, R_t<=4beta A. If kappa>=1-delta uniformly, (4) gives

  L_Y <= (1-delta)^(-1/2) L_probe,J +2beta A delta,
  L_probe,J=(1/2) integral sqrt(I_hat_J(t))dt.        (6)

Thus a rigorous upper enclosure of L_probe,J, together with (5), can certify L_Y<pi/2. Ordinary regression estimates or MC error bars without a conditional-bias certificate cannot be substituted for that enclosure. The scalar endpoint prior still has to be retained; SW3 independently gives |log(Z_1J/Z_0J)-log(Z_1/Z_0)|<=-log kappa for sector-uniform envelopes.

For a desired additive response-tail cost epsilon, delta<=epsilon/(2beta A) suffices. With P replaced factors and B=max B_p, SW3's rational Poisson certificate or its sufficient cutoff

  J+1 >= [2B+log(P/delta)]/log 2

pays this. Conditionally on the usual beta(a)=O(log(1/a)), P(a)=O(a^-4), A(a)=O(a^-2), the needed J is still O(log(1/a)) for a fixed epsilon. For a vanishing error choose, for example, delta=a^(2+epsilon_0)/beta(a) with fixed epsilon_0>0; more generally delta=o(a^2/beta(a)) makes 2beta A delta vanish. The polynomial choice still has J=O(log(1/a)). An arbitrarily faster prescribed delta may increase J beyond that order. This is an error-payment statement, not an efficient dimension bound or a proof of the coupling trajectory. It does not cure a genuinely long chosen Fisher path.

## FR3.3: exact derivative countercontrol

Uniform weight approximation alone does not compare path Fisher information. On sigma=+1,-1 take

  w_t(sigma)=1+a sin(Nt) sigma, 0<a<1,
  w_J,t(sigma)=1-a.

Then kappa=(1-a)/(1+a) satisfies (1) for all t. The approximating path is constant, with Fisher information zero. At t=0 the true score is Na sigma, giving I_Y=N^2 a^2 when Y=sigma. This can be arbitrarily large at fixed kappa. Formula (3) is safe because its probe uses Na sigma, not the derivative of the constant approximating density. The checker uses rational a=1/10, N=100 at t=0: I_Y=I_hat_J=100 exactly.

## FR3.4: what a genuine coarse action must carry

For a strictly positive finite coarse weight W(q,x,m), with binary retained center variables x and twist labels m, log W has a unique Walsh expansion over ALL these bits. The coefficient independent of x AND m is a common bit-blind background. Coefficients independent of x but depending on m retain class-prior information and cannot be absorbed into a common adjoint measure. Global-center invariance alone is weaker than independence of every link-center bit.

Exact integration generates multi-center characters. For example integrate one binary star s against exp[K s(sigma_1+sigma_2+sigma_3+sigma_4)]. The resulting weight is 2cosh[K sum sigma_i]. Its log contains

  J_2=(1/8)log cosh(4K) for each of six pairs,
  J_4=(1/8)log cosh(4K)-(1/2)log cosh(2K)

on the four-body character. At K=log 2,

  exp(8J_4)=32896/83521<1,                         (7)

an exact nonzero negative four-body interaction. This is an algebraic decimation example, not a gauge model assertion. In a gauge-covariant Wilson pushforward the characters must respect gauge invariance and can involve loops, loop products and global twist labels; they are still not forced into a single fundamental-plaquette coefficient.

To enter CB3A, the exact coarse character activities must have specified supports/fillings and pass its weighted incidence budget, including all tails and any relative twist remainder. To enter FR1/FR2, the same complete action or the original-score pushforward must be used. Both interfaces tolerate a large common center-even action algebraically; neither infers the needed observed susceptibility from it.

APE/block smoothing may define a legitimate fixed observation Y=Q(U), whose exact law is the pushforward Q_*p_t. It does not by itself identify that law with a Wilson action at a fitted beta_F. FR3 permits computations directly on the exact original-law pushforward if its conditional integrals are certified, avoiding the uncontrolled identification. A non-smooth or many-to-one map is not a problem for the fixed-observation formulation; a t-dependent map requires additional transport/derivative terms and is outside (3).

## Returned gate and numerical claim discipline

The finite certification interface is now explicit: integrate the actual positive polynomial law with original score insertions; certify (2) and its t integral; pay (5)–(6); retain the endpoint scalar. It supplies no measured beta_F threshold. In particular neither .5 nor 1.0 is certified for an actual SU2 box. The surviving physical task is an actual common-law covariance/overlap calculation with source, twist, geometry and RG transfer all specified. This comparison is valid in U(1), as a certification tool should be; any non-Abelian gain must arise from the evaluated law.
