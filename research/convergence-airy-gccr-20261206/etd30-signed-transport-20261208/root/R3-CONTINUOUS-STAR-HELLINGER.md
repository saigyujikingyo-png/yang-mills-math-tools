# R3 — A continuous-star comparison has a beta-squared volume threshold

**Status:** exact auxiliary continuous SU(2) star model and its product
asymptotics. This is a counterexample to a *general local-to-global
replacement inference*. It is not a claim that distinct stars in the
four-dimensional Wilson law are independent, or that that law is far
from every effective Gram model.

## 1. Trigger and an exact positive control

R2 gives an actual one-star mean action error of order `1/beta`. Such a
bound cannot, by itself, justify replacing all exact star factors in a
region whose number of stars grows with refinement. To measure the
normalized error, retain the exact Haar factor in the following control.

Fix five of the six unit staples to `n=1` and integrate the sixth staple
`v` with Haar measure. Set

\[
 x=1-\operatorname{Re}v\in[0,2],\quad L=6\beta,\quad
 h=\beta\sqrt{36-10x},\quad Q=\frac{5\beta x}{6},\quad
 \psi=\log\frac{F_0(6\beta)}{F_0(h)}.
\]

Define two normalized probability measures on this same continuous
variable:

\[
 d\mu_\beta=\frac{e^{-\psi}dv}{\int e^{-\psi}dv},\qquad
 d\nu_\beta=\frac{e^{-Q}dv}{\int e^{-Q}dv}.
\tag{R3.1}
\]

Both are strictly positive. The radial constant `F0(6 beta)` has already
canceled. Any remaining discrepancy is an angular, normalized-law
effect; it is not the radial factor eliminated in ETD27.

## 2. The leading normalized likelihood fluctuation

Under `nu_beta`, the variable `q=Q` has density proportional to

\[
 q^{1/2}\left(1-\frac{3q}{5\beta}\right)^{1/2}e^{-q}
 \mathbf1_{[0,5\beta/3]}(q).
\tag{R3.2}
\]

It converges with every fixed polynomial moment to `Gamma(3/2,1)`,
with a moment error of order `1/beta`: the cutoff tilt `f_beta(q)` in
R3.2 obeys `0<=1-f_beta(q)<=3q/(5beta)` on the entire positive half-line
when defined as zero beyond its support. Also `h>=4beta` everywhere,
so the large-positive-argument Bessel expansion may be used uniformly
away from its zero-argument singularity. Expanding
`h=6beta sqrt(1-q/(3beta))` and `log F0(h)` gives

\[
 e_\beta(q):=\psi-Q
 =\frac{r(q)}\beta+O\!\left(\frac{q+q^2+q^3}{\beta^2}\right),
 \qquad r(q)=\frac{q^2-3q}{12}.
\tag{R3.3}
\]

For a fully uniform moment justification, use this Taylor estimate on
`q<=beta/2` and the exponential tail in R3.2 on its complement. The
deterministic aligned-star bounds also give globally

\[
 -\frac{2q}{3\beta}\le e_\beta(q)
 \le\frac{4q^2}{27\beta}.
\tag{R3.4}
\]

Thus `|e_beta|<=C(q+q^2)/beta`, while negative exponential tilts
`exp(-t e_beta)`, `0<=t<=1`, grow by at most `exp(2q/(3beta))`.
All Taylor remainders through cubic order are dominated by an integrable
polynomial times `e^(-q/2)` for `beta>=2`. No uniform smallness of
`e_beta` over its whole expanding support is assumed.

Gamma moments now yield the exact constants

\[
 E_\gamma r=-\frac1{16},\qquad
 \operatorname{Var}_\gamma r=\frac3{32}.
\tag{R3.5}
\]

Consequently `Var_nu(e_beta)=3/(32 beta^2)+O(beta^-3)`.

## 3. Affinity and normalized relative entropy

Let `Z(t)=E_nu exp(-t e_beta)`. Uniformly for `0<=t<=1`,

\[
 \log Z(t)=-t E_\nu e_\beta+
 \frac{t^2}{2}\operatorname{Var}_\nu(e_\beta)+O(\beta^{-3}).
\]

The Hellinger affinity is

\[
 \rho_\beta=\int\sqrt{d\mu_\beta d\nu_\beta}
 =\frac{Z(1/2)}{\sqrt{Z(1)}}.
\]

The first-order mean cancels under normalization, but the variance does
not. It gives

\[
 \boxed{\rho_\beta=1-\frac{3}{256\beta^2}+O(\beta^{-3}),}
 \qquad
 \boxed{D_{KL}(\mu_\beta\|\nu_\beta)
 =\frac{3}{64\beta^2}+O(\beta^{-3}).}
\tag{R3.6}
\]

For the second formula expand the exact derivative
`Z'(t)=-E_nu[e_beta exp(-t e_beta)]` using the same dominated third
moment, and then divide by `Z(t)`. This justifies the differentiated
cumulant estimate; a uniform big-O alone is not automatically
differentiable. Retain the normalized log density
`-e_beta-log Z(1)` to obtain the displayed KL value.

## 4. Product crossover and the failed inference

For `N` independent copies of this *specified control*, Fubini gives

\[
 \rho(\mu_\beta^{\otimes N},\nu_\beta^{\otimes N})
 =\rho_\beta^N.
\]

The elementary affinity/total-variation inequalities give

\[
 1-\rho_\beta^N\le
 \|\mu_\beta^{\otimes N}-\nu_\beta^{\otimes N}\|_{TV}
 \le\sqrt{1-\rho_\beta^{2N}}.
\tag{R3.7}
\]

In particular:

- if `N/beta^2 -> 0`, total variation tends to zero;
- if `N/beta^2 -> infinity`, total variation tends to one;
- if `N/beta^2 -> lambda in (0,infinity)`, the affinity tends to
  `exp(-3 lambda/256)`, an explicit nontrivial crossover.

This happens with every local scaled moment finite, a local mean
action error of order `1/beta`, and a local normalized information error
of order `1/beta^2`. Multiplying factors can still destroy whole-law
closeness on a much larger volume. The exact center-relative band
quantity may cancel these bulk errors; R3 says that this cancellation
has to be proved, not inferred from a one-star mean estimate.

The model uses actual continuous SU(2) integrals, but its independent
copy construction is intentionally only a logical control. It does not
assert an independent-star decomposition of the interacting lattice.

## 5. Retrieval and reproducibility

The primary Kakutani paper metadata was located at DOI
[10.2307/1969123](https://www.jstor.org/stable/1969123), but its full text
was not accessible through that page. We do not claim to have read it.
Instead the actual primary research text retrieved was Ayanbayev,
Klebanov, Lie and Sullivan,
[arXiv:2108.04598v3](https://arxiv.org/pdf/2108.04598v3), Appendix A,
which explicitly states the product-affinity criterion. Only the finite
Fubini identity is needed here and it is proved in the displayed line;
no infinite-dimensional equivalence theorem is imported.

The Bessel asymptotic is the same primary DLMF formula previously
audited for ETD28, with its positive-argument remainder scope retained.
The Gamma coefficients are recomputed exactly and the continuous
affinity/KL integrals are independently evaluated at multiple beta.
Those quadratures check the expansion; they are not four-dimensional
Gibbs samples or a proof by fitted asymptotics.
