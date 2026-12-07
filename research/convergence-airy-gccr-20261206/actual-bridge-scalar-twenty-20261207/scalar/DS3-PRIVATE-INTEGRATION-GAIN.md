# DS3 — Actual private integration improves bridge overlap, not the class prior

Status: PROVED-DRAFT. This is an adaptation of conditional-variance/data-processing identities to the original unnormalised Wilson pair; it is not a new general probability theorem.

## Frozen object and paid source

Write the same original finite Wilson weights from DS1 as `w_m(R,Y)>0`, with retained links R and genuinely private links Y. The original source, all boundary staples, twists and any exterior factors are inside w_m. Define

\[
K_m(R)=\int w_m(R,Y)dY,\quad K=K_0+K_1,
\quad s=w_0+w_1,\quad p=w_1/s,\quad \bar p=K_1/K.
\]

All integrals use the original Haar base measure. Set

\[
H=\int {w_0w_1\over w_0+w_1},\qquad
H_R=\int {K_0K_1\over K_0+K_1}dR.
\]

## Exact return

Under the *pooled* conditional law `s(R,Y)dY/K(R)`, the conditional mean of p is bar p. Therefore

\[
\boxed{H_R-H=\int K(R)\operatorname{Var}_{s/K}(p\mid R)dR\ge0.}
\]

Proof: expand the two quadratic functions `p(1-p)` and `bar p(1-bar p)`; their difference after the conditional integral is the conditional variance. No independent-arm replacement, exterior Haar averaging, or reset of the sector prior occurs.

DS2's two marginal anchors are now

\[
h_0^R={K_1\over K},\quad h_1^R={K_0\over K},\quad
a_m^R=H_R/Z_m.
\]

Consequently `a_0^R/a_1^R=Z_1/Z_0` exactly, while both anchor expectations improve by the same factor `H_R/H` when H>0. This gives an exact condition-number gain for the bounded bridge without assuming that the sector masses become balanced.

## Adversarial prior audit

Let `Z=Z_0+Z_1`, `pi_m=Z_m/Z`, and `Q_R=K(R)dR/Z`. The remaining global scalar is

\[
{H_R\over Z}=\mathbb E_{Q_R}\bar p(1-\bar p)
\le\pi_0\pi_1,
\quad
b^2=1-4\pi_0\pi_1\le1-4H_R/Z.
\]

The upper bound follows by variance decomposition once more. Equality holds when `K_1=cK_0`, but then the normalized exterior laws coincide for *every* c>0 while `b=(1-c)/(1+c)` can be arbitrarily close to 1. Thus perfect marginal shape matching does not identify or balance the class prior. Choosing a trivial R maximizes the overlap algebraically, but evaluating its anchors then requires the very partition functions being sought; it is not an algorithmic solution.

For actual TS/TW private blocks, substitute their exact source-weighted K_m, including the outside class factors. Dropping those factors changes both the posterior and the scalar. The gain formula does not require reflection positivity or independence beyond the justified private integration.

## Triggered primary reading

Read Y. Polyanskiy's author-hosted `LN_fdiv.pdf`, Section 7.2, Theorem 7.1 and its conditional-Jensen proof, and Theorem 7.2 (printed pp. 76–77):
https://people.lids.mit.edu/yp/homepage/data/LN_fdiv.pdf

The return above retains unequal unnormalised masses and extracts an exact variance remainder; no numerical SDPI constant is imported. Ordentlich–Polyanskiy's binary-input SDPI paper was also read, but its countable-alphabet extremal theorem is not used to claim a Wilson contraction.

## Next obstacle

Private integration can improve H without making either actual expectation `a_m^R` computable to a certified relative accuracy. Rare overlap makes a fixed additive moment error useless. DS4 therefore attacks a source-correct *relative* Poisson residual certificate for the actual bounded anchors.
