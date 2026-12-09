# L5 — adaptive finite motions of actual physical sources, with magnetic price

**Status: PROVED-DRAFT.** Contract: [CONTRACT.md](CONTRACT.md).

## Distinct obstruction

L4 controls a fixed infinitesimal generator. A frame-alignment move can
depend on the entire retained configuration; it need not preserve Haar,
the source or a finite polynomial space. Treating it as a unitary change
of variables would leave an unpaid Jacobian and source term. We instead
compare the **rows of the exact continuous kernel** before any change of
variables. This works even for a measurable adaptive map on the smooth
low-energy space.

Primary read: F.-Y. Wang, arXiv1203.4023v4, Section2.1 Definition2.1 and
Theorem2.1, including the change-of-measure proof; and
Arnaudon--Thalmaier--Wang, Bull.Sci.Math.130(2006)223--233, Introduction
and Section2 coupling construction through equations(2.5)--(2.8). The extracted discipline is to price the
changed source and its measure before claiming regularity. Our finite
Wilson row comparison below uses neither a diffusion theorem nor a
curvature assumption. The earlier Harnack references in the repository
are not counted as a physical Wilson estimate.

## Actual adaptive map and its precise source action

Fix b original spatial links S. Let `Phi(U)` change them by
`U_e -> a_e(U) U_e`, leave all other links fixed, and satisfy the pointwise
unit-S3 geodesic bound `d(a_e(U),I)<=rho_e<=pi`.
No independence or measure preservation of a_e is assumed. Define

\[
 (\mathcal U_\Phi f)(U)={M(U)\over M(\Phi(U))}f(\Phi(U)).
 \tag{L5.1}
\]

This **includes** an explicit magnetic action price. It is not the bare
pullback `f o Phi`. Low-energy vectors are smooth on the compact original
configuration space, so(L5.1) is well defined without choosing versions
of arbitrary L2 functions. For a physical gauge-invariant output, require
Phi to be gauge equivariant; the analytic bound holds without that
additional symmetry.

## Exact kinetic row comparison

For `0<alpha<1`, put

\[
 \chi_\alpha(\rho)=
 \sqrt{(1-\alpha)^2+2\alpha(1-\cos\rho)}-(1-\alpha)
 \le{\alpha\over1-\alpha}(1-\cos\rho).
\]

The normalized Haar integral gives `z(alpha beta)/z(beta)<=alpha^(-3/2)`:
substitute y=alpha x in
`z(t)=(2/pi)int_0^2 exp(-tx)sqrt(x(2-x)) dx` and compare the remaining
square-root factors. In quaternion coordinates,
`max_g [Re(ag)-alpha Re(g)]=|a-alpha I|`. Therefore

\[
 p_\beta(ag)\le\alpha^{-3/2}
 e^{\beta\chi_\alpha(\rho)}p_{\alpha\beta}(g).
 \tag{L5.2}
\]

This is valid for every a of angle at most rho, so also for the adaptive
a_e(U) inside each Gauss integral; gauge conjugation preserves that angle.
Multiplying over S and integrating the unchanged gauge variables gives

\[
 K_G(\Phi(U),V)\le C_\Phi K_G^{S,\alpha\beta}(U,V),\qquad
 C_\Phi=\alpha^{-3b/2}e^{\beta\sum_e\chi_\alpha(\rho_e)}.
\]

The operator with the latter kinetic factors and the **original** magnetic
multiplier satisfies `0<=A^(S,alpha beta)<=A` by coefficient monotonicity.
Using `f=A A^-1 f`, the factors `M(Phi(U))` cancel exactly in(L5.1),
and positive kernel domination yields

\[
 \boxed{\|\mathcal U_\Phi E_\theta\|
 \le {1\over\theta}\inf_{0<\alpha<1}
 \alpha^{-3b/2}e^{\beta\sum_e\chi_\alpha(\rho_e)}.}
 \tag{L5.3}
\]

There is no Jacobian because no integration variable was changed. The
exterior-dependent coefficients are not differentiated. This is an
operator bound with the actual source and actual Perron normalization.

## A modulus that vanishes with the motion

Choose measurable shortest logarithms and
`a_e,t(U)=exp(t log a_e(U))`. Differentiate in t, not in U. For the
differentiated edge, L4 followed by(L5.2) at beta/2 versus beta/4 gives

`|grad p_beta(a_e,t g)| <= (4/sqrt(e))sqrt(beta) 2^(3/2)
 exp(beta rho_e^2/4) p_(beta/4)(g)`.

For each other moved edge, (L5.2) at alpha=1/4 gives
`p_beta(a_j,t g)<=8 exp(beta rho_j^2/6)p_(beta/4)(g)`.
Summing the differentiated edges and integrating t gives the pointwise
absolute kernel-difference bound with constant
`8^b sqrt(2/e) sqrt(beta)(sum rho_e) exp[(beta/4)sum rho_e^2]`.
The same positive-operator and inverse-range argument proves

\[
 \boxed{\|(\mathcal U_\Phi-I)E_\theta\|
 \le {8^b\sqrt{2/e}\over\theta}\sqrt\beta
 \left(\sum_e\rho_e\right)
 e^{(\beta/4)\sum_e\rho_e^2}.}
 \tag{L5.4}
\]

This permits genuinely adaptive gauge-covariant motions on a fixed finite
link set when `sqrt(beta) sum rho_e ->0`. No derivative bound on the
adaptive frame is required. The constants and domain are explicit; no
claim of dimension-free large-block transport is made.

## Remaining physical cost

To use the **bare** source `f o Phi`, restore the factor
`M(Phi(U))/M(U)` in(L5.1) and pay its actual norm or moment. The four-face
incidence only gives the crude pointwise bound
`|log(M(Phi(U))/M(U))|<=2 beta sum rho_e`, which can be much larger.
Neither(L5.3) nor(L5.4) removes this real action price or controls the
signed exchange posterior. A pure gauge map is exactly harmless for
physical sources and M; arbitrary gauge alignment between replicas is
not licensed as a physical dynamics estimate.
