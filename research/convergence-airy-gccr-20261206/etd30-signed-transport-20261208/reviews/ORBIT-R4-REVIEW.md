# Internal scoped review of R4 Gaussian Fricke calibration

2026-12-08. Reviewer: `orbit_audit`. **Zero additional ETD cycles.** This is an internal mathematical cross-review; no new numerical run, outside-model review, or proof-kernel claim is made.

Reviewed `root/R4-GAUSSIAN-FRICKE-BASELINE.md`. Also reread the complete `root/R2-COCHAIN-REFLECTION-MOMENTS.md`; the optional R2 cross-check is recorded separately below.

## 1. Verdict on R4

The tangent determinant limit, domination in every finite `L^p`, all one-site constants, the chaos decomposition, and both spatial covariance coefficients are correct. In particular,

\[
\operatorname{Cov}(J(x),J(y))
=432\sigma^4C(x-y)^2+324C(x-y)^4,
\qquad E[H(x)H(y)]=324C(x-y)^4.
\]

The stated Gaussian-control scope is appropriate. The note explicitly avoids identifying these compatible Gaussian star variables with a full lattice-link configuration or the interacting Wilson measure.

## 2. Global tangent domination

For the map

\[
\operatorname{Exp}(X)=(\cos|X|,\widehat X\sin|X|)
\]

from Euclidean `R^3` to unit `S^3`, the differential has radial singular value one and tangential singular values `|sin r|/r<=1`. Integrating along a Euclidean straight segment gives a spherical path of no greater length. Chordal distance is no greater than that length, so the global estimate

\[
|\operatorname{Exp}(X/\sqrt\beta)-\operatorname{Exp}(Y/\sqrt\beta)|
\le |X-Y|/\sqrt\beta
\]

is valid without a truncation or an injectivity-radius assumption.

The Gram determinant is the squared exterior-product norm. Subtracting the first vector from each of the other two gives the exact identity used in the draft. Consequently

\[
\beta^2\det G_{ijk}
\le |X_j-X_i|^2|X_k-X_i|^2.
\]

The limit of the wedge is the cross product of the two tangent differences. The dominating polynomial has every Gaussian moment, which proves finite-`L^p` convergence. Similarly

\[
\beta(1-v_i\cdot v_j)
=\tfrac\beta2|v_i-v_j|^2
\le\tfrac12|X_i-X_j|^2.
\]

Thus the same domination applies to the finite total deficit and to the finite sum of minors.

## 3. One-site contractions and counts

For `A=X_j-X_i`, `B=X_k-X_i`, the covariance blocks are `2 sigma^2 I`, `2 sigma^2 I`, and `sigma^2 I`. Wick contraction gives

\[
E|A|^2|B|^2=36\sigma^4+6\sigma^4=42\sigma^4,
\]

\[
E(A\cdot B)^2=9\sigma^4+12\sigma^4+3\sigma^4=24\sigma^4.
\]

Their difference is `18 sigma^4`. There are 15 staple pairs and 20 triples, so the factors `45 sigma^2` for `beta ED` and `360 sigma^4` for `beta^2 EN` are correct with the stated definition `N=sum det G_ijk`. A commutator-deficit sum would instead carry the extra factor two from the Fricke identity; the draft does not conflate these normalizations.

The orthogonal colour-index change gives

\[
A=\sqrt{3/2}\,Y-Z/\sqrt2,
\quad B=\sqrt{3/2}\,Y+Z/\sqrt2,
\quad A\times B=\sqrt3\,Y\times Z.
\]

The fields `Y` and `Z` are independent as entire Gaussian fields, not merely uncorrelated at one site: their cross covariance vanishes for every pair of sites.

## 4. Full connected Wick check

Write `A_Y=|Y|^2-3 sigma^2`, `A_Z=|Z|^2-3 sigma^2`,

\[
W=A_YA_Z,
\qquad S=\sum_{a,b}:Y_aY_b::Z_aZ_b:.
\]

Expansion of the normal-ordering subtractions gives exactly

\[
J=18\sigma^4+6\sigma^2(A_Y+A_Z)+3(W-S).
\]

Because the `Y` and `Z` families are independent, their products of second chaoses are pure fourth chaos. Different total chaos orders are orthogonal also between different sites.

Let `c=C(x-y)`. The elementary cross-site contraction is

\[
E[:Y_aY_b:(x):Y_cY_d:(y)]
=c^2(\delta_{ac}\delta_{bd}+\delta_{ad}\delta_{bc}).
\]

It yields the four scalar contractions

\[
E[W(x)W(y)]=36c^4,
\quad E[W(x)S(y)]=E[S(x)W(y)]=12c^4,
\quad E[S(x)S(y)]=24c^4.
\]

Therefore

\[
E[H(x)H(y)]
=9(36-12-12+24)c^4=324c^4.
\]

Also `E[A_Y(x)A_Y(y)]=6c^2`, with the same value for `Z` and zero mixed terms. The second-chaos contribution is consequently

\[
(6\sigma^2)^2(6+6)c^2=432\sigma^4c^2.
\]

For `sigma>0`, the independent `chi^2_3` and `chi^2_2` product check gives means 3 and 2 and second moments 15 and 8, hence `Var J=9(120-36)sigma^8=756sigma^8`. The zero-variance case is trivial. This agrees with `432+324` at equal sites.

## 5. Spatial reference scope

The displayed four-dimensional lattice covariance is positive definite and has finite point variance, because its spectral density behaves as `|k|^-2` near the only zero of the denominator. Its standard large-distance Green-function asymptotic is proportional to `|x|^-2`, so the second- and fourth-chaos terms have the claimed polynomial powers. A `|x|^-8` tail is summable in dimension four but has zero exponential decay rate. This is a valid calibration of a composite Gaussian observable; it is not an actual Wilson spectral statement or a simultaneous plaquette/link realization.

## 6. Optional R2 reread: no structural reflection or dyadic defect found

The written cochain representation retains the correct uniform coordinate-subgroup prior: each permitted cohomology class has the same number of exact-cochain representatives, and a link-center Haar change of variables preserves every corrected plaquette observable. This is correctly restricted to those observables rather than arbitrary unchanged link sources.

For the stated site reflections, elementary links/faces/cubes have normal width at most one and therefore belong to one closed half or to the shared site boundary. The boundary reflection acts trivially on tangential boundary variables. A forbidden tangential coordinate flux can be placed there. A forbidden normal flux has the exact equality-character decomposition `(1+F^+F^-)/2`; multiplying these constraints gives positive coefficients in the sum of squares. The exclusions of nonuniform sector priors, arbitrary affine flux restrictions, and arbitrary sources are justified and should remain explicit.

The repeated reflections of a side-two closed cell produce `V/2^d` labelled cell factors. Shared boundaries can duplicate images, but a face belongs to at most `2^d` such cells. With `t_d=2^-(d+1)`, the total source exponent is at most `beta Delta/2`. This gives R2.5 with the displayed outer exponent. No independence of image faces is used.

The later Holder step and bad-star exponent also check: `h<L/2` implies `Q>3L/8=9 beta/4`, so the moment parameter `t_d/6` gives the exponent `3t_d beta/8`. At `L=6 beta`, `lambda=beta`, the first, sharper ETD28 response remainder bound is more than sufficient for the conservative `2(Q+Q^2)/beta^2` used in R2.

### Requested scope clarification

The `O(beta^-1)` and `O(beta^-2)` simplifications in R2.9 and R2.10 require the already stated uniform bound on `M_(beta,V)`, for example along a family with `log(beta)/V` bounded and fixed dimension/coordinate subgroup. This should be repeated explicitly next to those asymptotic conclusions. At fixed `V`, the displayed partition-bound formula for `M_(beta,V)` itself grows as a power of `beta`, so those particular inequalities alone do not establish the same fixed-volume big-`O` simplifications. The intended physical refinement family satisfies the stated condition.

This optional reread did not separately re-audit the selected-plaquette construction in R1, run the geometric enumeration code, or replace the other reviewer's independent reconstruction. It is an additional zero-count consistency check of the full written R2 argument and its asymptotic scope.
