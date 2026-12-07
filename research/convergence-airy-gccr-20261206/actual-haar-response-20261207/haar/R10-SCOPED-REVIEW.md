# Scoped cold review of R10 private Stein certificate

Reviewer: separate same-team agent `/root/actual_star_marks`, 2026-12-07. This review is **not** an ETD cycle and **not** an external Fable review or Lean replay. Files reviewed: root's `R10-PRIVATE-STEIN.md`, `stein_certificate.py`, `STEIN-CERTIFICATE.json`, and `stein_environment.py`.

## Verdict and exact correction

The core mathematical adapter and the stated finite-star calculations pass this analytical review, **provided R10.1 specifies that m is constant**. Only the coefficients a_j may be Y-measurable. Allowing m(Y) would invalidate the assertion: take S=Y, no controls, m(Y)=Y, so the residual is zero but the observed Fisher is Var(Y)>0. This wording correction was sent to root; the review does not silently change root's file.

The full eleven-face realization must have two parallel free links sharing **exactly one** plaquette (for example a suitable open rectangle, or periods at least three with all other links fixed to I). A period-two transverse direction may supply two shared plaquettes and is not the displayed model. This scope guard was also sent to root.

## 1. Conditional centering and inequality direction

For retained y, the private product SU(2) manifold is compact without boundary. The operator L=Delta_u+grad_u log w dot grad_u is divergence form relative to the original conditional density. Thus E[Lf|y]=0 and then E[Lf|Y]=0 for fixed Y measurable in y. A retained-only source is constant in the integration-by-parts variables. Original internal sources or hard restrictions require their derivative/flux and cannot be ignored.

For constant m and Y-measurable a_j,

    E[S-m-sum a_j H_j | Y] = E[S|Y]-m.

Conditional Jensen bounds E[(E[S|Y]-m)^2] by the residual square; the left side is Var(E[S|Y])+(E S-m)^2. This gives the claimed upper bound. At m=E S and constant coefficients, minimizing the quadratic gives V-c^T G^dagger c; c lies in the range of G because every null Gram combination vanishes almost surely. Finite observed regression would give the wrong direction, as root's adversarial example correctly records.

## 2. Positive-envelope transfer uses the original operator

From kappa w<=w_J<=w, normalized densities obey p<=kappa^(-1) p_J. Apply this to the **nonnegative** residual square. Its Stein centering is needed only under p, where the original operator is used. It need not be centered under p_J. Therefore the multiplicative moment transfer is valid without differentiating w_J or requiring a surrogate Stein identity. Source and endpoint scalar masses are not lost.

## 3. Single-star G and full-path factors

In the h(v)=1 star, conditional on u, v has S3 von Mises–Fisher density proportional to exp(beta u.v). For D=v0-(u.v)u0,

    E[D|u]=0,
    E[D²|u]=[I2(beta)/(beta I1(beta))](1-u0²).

Squaring H=−3u0+k(1-u0²)+beta D gives exactly root's (R10.5). Also E[u0 H]=−E(1-u0²) by the original integration by parts.

On a cell |s-s_i|<=h, unnormalized likelihood ratio is exp(beta(s-s_i)u0), so the normalized ratio is bounded by exp(2 beta h). The change in the control is beta(s-s_i)(1-u0²). Minkowski and the square-root density-ratio bound give exp(beta h)[sqrt(q_i)+|a_i| beta h]. Integrating over a cell of width 2h with the half-Fisher convention contributes exactly h times this bound. No factor of two is missing.

The normalized endpoint affinity is at least cos(L), and cos(L)>=1-L²/2. Actual mixture affinity additionally needs sqrt(1-b²); using 1-b² is conservative. Small normalized local length does not contradict the large actual prior imbalance.

## 4. Eleven-face source and weighted Bochner check

For original weight exp{k u0+beta u.v+external v0}, regard v as fixed for the private operator. Unit S3 has Ric=2g, Hess(u0)=−u0 g and Hess(k u0+beta u.v)=−(k u0+beta q)g, q=u.v. Integrated Bochner gives

    E[(L u0)²]
      =E[3u0²+(2+k u0+beta q)(1-u0²)]
      =E[2+u0²+k(u0-u0³)+beta q(1-u0²)].

This is exactly the `g` in `stein_environment.py`. The field external=5 beta is fixed when differentiating the conditional v integral with respect to the coefficient of q; the code differentiates beta²+external²+2 beta external u0 with external held fixed, which is correct for computing q moments. A total derivative along external=5 beta would be wrong, but is not used.

## 5. Positive integrated series and tails

For beta,external,k>=0, a=beta²+external² and b=2 beta external are nonnegative. The Bessel polynomial in a+b x has nonnegative monomial coefficients. Multiplying by the positive coefficient series of exp(kx), and then integrating x^j against S3 Haar, gives nonnegative individual integrated terms because odd Haar moments vanish and even moments are positive. This proves the lower interval endpoints even for odd j. The pointwise magnitude tails use |x|<=1, a+b x>=0, and zmax=(beta+external)².

The Bessel-tail ratios and derivative-tail ratios are respectively zmax/[4(N+2)(N+3)] and zmax/[4(N+2)(N+4)], matching the code. The combined error e^k tail_P+tail_exp upper_P is conservative. The derivative q polynomial can change sign pointwise, but its expanded integrated terms still have nonnegative coefficients; the absolute tail bound covers that case. Interval division uses the positive normalization lower bound.

Suggested implementation guard (not a correction to the displayed certified input set): explicitly assert beta>=0, external>=0, k>=0 and k<degree_e+2 in the public moment helper, since those are the positivity/tail hypotheses. The executed main uses beta in {1/2,1,3/2,2}, external=5 beta and k in [3 beta,5 beta], all inside those conditions.

## 6. Evidence limits

The review separately replays both root scripts; results and byte-comparison are recorded in `R10-REPLAY-STATUS.json` after completion. This is a same-team check of the finite formulas and exact rational acceptance, not a proof of physical coarse-block hypotheses. No internal-source, arbitrary physical-source, global magnetic twist, fixed positive physical time, RG or neutral-spectrum upgrade is endorsed.
