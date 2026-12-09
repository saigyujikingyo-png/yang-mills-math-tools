# Scoped cold review of NG1–NG3

Reviewer: `physical_power`, 2026-12-09. Read the complete sibling
`local_nongaussian/REPORT.md`, its SOURCES.md and the relevant checker
formulas. This is a same-model/team review, not outside-model or formal
verification. It adds **zero** ETD events. No NG file was modified.

## Outcome

No blocking mathematical contradiction was found under the report's
explicit family, source and geometry restrictions. The normalized local
coefficients, the full-precision optimization argument, and the actual
unnormalized slab comparison have consistent constants and quantifiers.
The statements remain PROVED-DRAFT. The following details were checked.

## 1. Geodesic square-root expansion and full optimization

With t chi-squared with three degrees of freedom, independently recomputed
the moments of `L_1=(t^2-8t+9)/24`: mean zero, squared norm 1/4,
covariance with t-3 equal to 1/2, and variance of t-3 equal to 6.
The normalizer contributes **positive** `3/(8h)` to log(p/phi), consistent
with the actual SU(2) Bessel asymptotic. The optimum precision shift is
therefore -1/6 and the residual `(t^2-10t+15)/24` has squared norm 5/24.
The Hellinger-affinity coefficient is its squared norm divided by eight,
giving 5/192 as stated.

The square-root L2 argument can legitimately use the indicated split.
On `|x|<=h^(1/24)`, the normalized density Taylor remainder is bounded
by fixed polynomial Gaussian moments at the required order. On its
complement one estimates the **squared square-root error** by a sum of
the actual probability tail, Gaussian tail, and polynomial Gaussian tail.
Thus one never needs a global L2 bound on the unsquared likelihood ratio.
The cosine lower bound and a small-ball normalizer lower bound pay the
actual tail, including the antipodal chart boundary.

For the optimization, a candidate has Hellinger distance O(h^-1).
If kappa/h stays away from one, the limiting centered Gaussian affinity
is strictly below one; if that ratio tends to zero or infinity, elementary
radial concentration bounds force affinity to zero. After kappa/h->1,
the Hellinger triangle inequality with q_h and the local nondegenerate
Gaussian covariance metric imply `kappa-h=O(1)`. This is the missing
compactness step that would fail in a purely guessed-precision expansion;
the report includes it.

One can make the final stationarity/nondegeneracy step particularly
explicit. Let
`D(kappa)=E_(q_kappa)|y|^2-E_(sqrt(p q_kappa))|y|^2`, where the geometric
mean is normalized. The affinity derivative vanishes exactly when D=0,
and

`D'=-Var_q(|y|^2)/2+Var_bridge(|y|^2)/4`.

On kappa=h+alpha with bounded alpha, `h^2 D' -> -3/2` uniformly.
The normalized expansions therefore give a unique zero in that bounded
region and `alpha=-1/6+O(h^-1)`. All global maximizers were already
confined there. This verifies the report's full optimum and uniqueness
claims; no global concavity in kappa is being assumed.

At bounded h, the actual density has vanishing boundary limit and every
finite-precision Gaussian has a positive boundary limit. Equality almost
everywhere would force equality of their continuous interior densities
and their limits, which is impossible. Uniform decay as kappa->infinity
then supplies the stated strict compact-h bound. Its positive constant
is an existence result, not a numerical certificate, as the report says.

## 2. Chord coordinates

Directly recomputed the Jacobian:
`r=2 sin(theta/2)` gives
`sin^2(theta) dtheta=r^2 sqrt(1-r^2/4) dr`.
The exact Wilson exponential is Gaussian and
`log J=-t/(8h)-t^2/(64h^2)+O(t^3/h^3)`.
The first precision shift is therefore **+1/4**.

At second order,
`Cov(t^2-15,t-3)=60`. Projecting `-(t^2-15)/64` onto t-3 gives the
further precision shift `5/(16h)` and residual
`-(t^2-10t+15)/64`. Its squared norm is 15/512, hence affinity loss
15/(4096 h^4). The weighted L2 remainder and boundary tails improve by
the needed additional power after this first shift. The same localization
of the optimizer now gives `kappa-h-1/4=O(h^-1)` before minimizing the
second-order form. The stated O(h^-2) precision remainder and O(h^-5)
affinity remainder are consistent with a differentiated third-order
normalized expansion.

The two U(1) coefficients were also recomputed using the fourth Hermite
polynomial of squared norm 24: they are 1/192 and 3/4096. The different
inverse-square-root chord Jacobian is correctly excluded from the direct
NG3 transplant.

## 3. Newman range and the explicit degree inequalities

The original Newman scan was opened but did not expose text lines to this
reviewer's retrieval interface; this review does not claim an independent
visual audit of that scan. Read the exact product and Lemma A.2 in the
author's PMLR supplement:
https://proceedings.mlr.press/v70/telgarsky17a/telgarsky17a-supp.pdf
It states the same product from 1 to n-1, n>=5, positive denominator, and
the conservative error bound `3 exp(-sqrt(n))`. Its denominator proof was
read. The error theorem there is explicitly attributed to Newman, not
presented as a new proof by that source.

The standard elementary error split was separately reconstructed. Put
q=P_n(-x)/P_n(x). On `[0,alpha^n]`, 0<=R_n(x)<=x so the error is at most
alpha^n. On `[alpha^n,1]`, partition at the alpha powers; the factor ratios
are bounded by the product `prod_(j=1)^(n-1)(1-alpha^j)/(1+alpha^j)`.
Using `(1-t)/(1+t)<=exp(-2t)` and
`2(alpha-alpha^n)/(1-alpha)>=sqrt(n)` for n>=5 gives
`|q|<=exp(-sqrt(n))`. Then the error is at most
`2 exp(-sqrt(n))/(1-exp(-sqrt(n)))<=3 exp(-sqrt(n))`.
For an explicit endpoint check, `1/sqrt(5)<9/20`, the alternating cubic
Taylor lower bound gives `alpha>10177/16000`, and the positive exponential
series through degree six gives `exp(2)>331/45`, hence
`alpha^n<45/331`. Their difference exceeds 1/2 by `587/5296000`.
Together with `1-alpha<=1/sqrt(n)` this proves the displayed sum bound
for every n>=5, rather than relying on a rounded decimal at n=5.
This confirms the n>=5 range without borrowing an estimate for another
Newman-product convention.

Evenness makes the composition with sqrt(s) rational in s; the loose
degree bound at most n is safe. Adding delta gives J<=J_n<=J+2delta on
the entire closed ball. At h=0 the exact Gaussian-volume expectation of
J is 3pi/16, and its derivative under the radial exponential tilt is
nonnegative. Hence the uniform normalization multiplier is indeed
`u_n=32 exp(-sqrt(n))/pi`.

For r>=1 and 0<epsilon<1 both logarithms used in NG3.5 and NG3.8 are
positive. In particular `16r/(pi epsilon)>1`, so squaring the logarithm
and taking its ceiling cannot reverse the desired inequality. The maximum
with 5 retains the theorem's range even near epsilon=1. The second
argument `32r/(pi log(1+epsilon))` is also greater than one throughout
the stated range. Substitution gives respectively `r u_n/2<=epsilon`
and `r u_n<=log(1+epsilon)`, exactly the needed budgets.

## 4. Actual exterior, private sources and operator order

The coordinate transformation depends on retained z, but z itself is not
changed. Its full Jacobian is block triangular, so the conditional
private-link changes of variables remain exact. All exp(h_e), normalizers,
labels and retained interactions may be absorbed into w(z) without a
factorization of the exterior. Sources independent of private links do
not change the conditional stars. Thus integrating positive weights gives
the stated total partition-function ratio even when the new exterior
marginal differs from the original one.

The affinity lower bound correctly uses the *unnormalized* pointwise
inequality w_n>=w. A pointwise upper Radon–Nikodym bound is neither used
nor true at the chord boundary. This is why the restriction excluding
arbitrary sources on private links is essential and correctly preserved.

For a slab, fixed endpoints and private links strictly inside the slab
allow the same integration first at every endpoint pair. Thus the kernel
bound K<=K_n<=(1+u_n)^r K is legitimate before any endpoint source is
chosen. Gauss averaging and, if needed, symmetrization retain it. For
complex or sign-changing endpoint sources, kernel domination gives
`|(K_n-K)f|<=d_n K|f|`, hence the complete L2 operator norm estimate.
This uses positivity preservation of the coordinate kernel. It does
**not** assert Loewner order or positive semidefiniteness of K_n; the report
explicitly distinguishes these notions.

The original denominator is `||A^N||=lambda_0(A)^N`. Center-sector
restrictions inherit a bound with that same global denominator; no
sector-specific small Perron denominator has been paid. Gauge/center
covariance of the integrated h-only factors is consistent with the
original action. The count of private links already includes the full
slab size, so there is no separate hidden N-fold telescoping charge;
there is also no free algorithm for the remaining exterior integral.

## Limitations retained

The Gaussian no-go concerns the specified centered isotropic conditional
families. It is not an obstruction to arbitrary correlated Gaussians or
nonlinear transports. The positive rational repair concerns the exact
conditional Wilson stars and exterior-source slab law, not arbitrary
low-energy one-slice wavefunction insertions. None of these results pays
the remaining full centered spectral norm or produces an infrared mass.
