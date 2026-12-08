# BT2 — Uniform normalized price of the actual nonlinear domino message

Status: **PROVED-DRAFT**, exact compact SU(2) conditional estimate. This does not pay a collective target-class move.

## Obstacle and primary retrieval

BT1 leaves an exact message log F0(|b+c u|). Its raw oscillation can grow with beta. Ruiz-Antolín and Segura, *A new type of sharp bounds for ratios of modified Bessel functions*, arXiv:1606.02008, Theorems 1–2 and their proofs, pp. 2–5, give the Riccati comparison mechanism and the lower barrier I2(h)/I1(h)>h/(2+sqrt(4+h^2)). The reattack below converts that barrier into an exact covariance/Hessian bound and a beta-independent normalized message price; no globally convex approximation of Wilson action is assumed.

## SU(2) log-Haar Hessian

Let phi(H)=log F0(|H|), m(H)=gradient phi(H), and A(h)=I2(h)/I1(h). Differentiation of the positive Haar integral gives

    Hess phi(H)=Cov_H(u),
    eigenvalues A'(h) (radial), A(h)/h (three tangential).

The Riccati equation is A'=1-A^2-3A/h. The cited lower barrier implies 1-A^2<=4A/h, hence

    0 <= A'(h) <= A(h)/h <= 1/h,
    0 <= Hess phi(H) <= |H|^{-1} I,   H != 0.

For completeness, the barrier can be checked directly: q=h/(2+sqrt(4+h^2)) has A-q>0 near zero; at a hypothetical first crossing, the Riccati right side minus q' is positive. Thus no downward crossing occurs. The covariance identity supplies A'>=0. A second elementary barrier is

    A(h) >= 1-3/(2h), h>0.

For h<=3/2 it is trivial. For h>3/2, q=1-3/(2h) starts below A and its Riccati residual is 3/(4h^2)>0. This proves the bound used below, including small h.

## Self-consistent marginal axis

Assume c>=0, |a|>c, |b|>c and

    theta = c^2 / ((|a|-c)(|b|-c)) < 1.

Define on S^3

    G(u) = [a+c m(b+c u)] / |a+c m(b+c u)|.

Along every chord of the unit ball, |b+c u|>=|b|-c. Therefore the Hessian estimate bounds the Lipschitz constant of m(b+c u) by c/(|b|-c). The normalization map obeys

    |x/|x|-y/|y|| <= |x-y| / min(|x|,|y|).

Since |a+c m|>=|a|-c, G is a contraction with constant at most theta. Banach's theorem on the complete sphere gives a unique u0=G(u0). Put

    B0=b+c u0,  m0=m(B0),
    h=|a+c m0|,  kappa=c^2/(|b|-c),  vartheta=kappa/h<=theta.

Every definition is equivariant under simultaneous SO(4) rotations; the auxiliary frame of BT1 is not needed to define this axis.

## Exact Bregman remainder and scalar price

Define

    r(u)=phi(b+c u)-phi(B0)-c m0·(u-u0).

Convexity and the actual Haar Hessian give, for every u in S^3,

    0 <= r(u) <= (kappa/2)|u-u0|^2 = kappa(1-u·u0).

The exact first marginal and the actual joint normalizer are

    p^u(u) = p_{h u0}(u) exp[r(u)] / R,
    R = E_{p_{h u0}} exp[r],
    log Z(a,b,c) = phi(B0)-c m0·u0+phi(h)+log R.

All quantities on the right are from the true eleven-face conditional. Because h>kappa,

    1 <= R <= exp(kappa) F0(h-kappa)/F0(h)
            <= (h/(h-kappa))^(3/2).

The last inequality follows by integrating 1-A(t)<=3/(2t) over [h-kappa,h]. In particular

    p^u(u) >= (1-vartheta)^(3/2) p_{h u0}(u),
    0 <= log R <= (3/2) log[1/(1-vartheta)],
    D(p_{h u0} || p^u) <= (3/2) log[1/(1-vartheta)].

These are normalized bounds. A pointwise upper likelihood ratio independent of beta is not asserted. A useful forward-KL consequence is

    D(p^u || p_{h u0}) <= (3/2) vartheta (1-vartheta)^(-5/2).

Indeed D=E_p r-log R<=kappa E_p(1-u·u0). Bound the numerator by the heatbath integral tilted with exp[kappa(1-u·u0)], use R>=1, the displayed bound for its normalizer, and 1-A(h-kappa)<=3/[2(h-kappa)].

## Uniform strong-field specialization

For c=beta and |a|,|b|>=4 beta, theta<=1/9 and

    p^u >= (8/9)^(3/2) p_{h u0},
    log R <= (3/2)log(9/8).

At the aligned five-staple value |a|=|b|=5 beta the corresponding conservative theta is 1/16. These bounds retain arbitrary relative directions of a and b; no coherent background is required for the conditional theorem.

## What remains after the improvement

The previous exponential-beta oscillation price has been replaced by an exact self-consistent heatbath center and a finite nonlinear remainder. For a retained-variable move F, the scalar change still contains the full differences of phi(B0)-c m0·u0+phi(h), and the sum of log R corrections. A finite local correction is not a uniform cost for a growing collection. BT3 asks whether admissible fields actually occupy a positive fraction under the real law; the later composition analysis must retain the total scalar message.

Primary source: https://arxiv.org/pdf/1606.02008 (Theorems 1–2, pp. 2–5).
