# PM3 return — actual Haar-star source matching with an all-background cubic remainder

Status: PROVED-DRAFT finite Wilson integration theorem; cutoff consequence conditional on specified small marked staple perturbations. No claim of a complete Wilson RG or an infrared gap.

## Source distilled

DLMF 10.32.15 (Neumann product integral), 10.29.1–2 (I_n recurrences); Baricz (2010), doi:10.1017/S000497271000002X, Turan positivity. This proof needs only the integral and recurrences and rederives the needed inequality below. Public November manuscript sections 7,22,63,64 supply the methodological discipline of exact common normalization, fixed mark load, complete support and forced labels. Its analytic packet hypotheses are not assumed for our global topological mark.

## PM3.1 — uniform S3 tilted-Haar covariance

Write a link u as a unit quaternion, h in R4, probability Haar du, and

  Z(h)=integral exp(h.u)du=2 I1(r)/r, r=|h|, Z(0)=1;
  f(h)=log Z(h), A(r)=I2(r)/I1(r).

For r>0 the covariance C(h)=Hess f(h) has radial eigenvalue A'(r) and three transverse eigenvalues A(r)/r. At 0, C=I4/4.

By DLMF 10.32.15,

  I2(r)^2-I1(r)I3(r)=(4/pi) integral_0^(pi/2) I4(2r cos theta) sin(theta)^2 dtheta >=0.

The recurrence gives I1-I3=4I2/r and A'=1-A^2-3A/r. Consequently

  0<=A'<=A/r=(1-I3/I1)/4<=1/4.

Also 0<=A<1, since A=E_h[u.h/r] and the nondegenerate law lives on S3. Thus

  0 <= C(h) <= min(1/4,1/r) I4

with the 1/r bound omitted at r=0. This is pointwise in every h, including exact staple cancellation h=0; no large-field exclusion appears.

## PM3.2 — exact second-order matching, no ignored scalar

For any delta in R4 put

  Q2(h,delta)=f(h)+grad f(h).delta+1/2 delta^T C(h) delta.

Then

  |f(h+delta)-Q2(h,delta)| <= |delta|^3/12.                 (PM3.a)

If r*=inf_(0<=t<=1)|h+t delta|>0, the improved bound is

  |remainder| <= min(1/12,1/(3 r*)) |delta|^3.             (PM3.b)

Proof: along the segment, the third derivative of f is the third centered moment of Y=delta.u. Since |Y-EY|<=2|delta| and Var Y<=|delta|^2/4 (or |delta|^2/r*), the absolute third derivative is at most |delta|^3/2 (or 2|delta|^3/r*). Taylor's integral remainder has total coefficient 1/6. This proves both constants. All first and second cumulants are retained exactly as functions of the actual frozen skeleton.

## PM3.3 — legitimate finite Wilson star family and endpoint sources

Work on a nondegenerate Wilson lattice (for example every periodic side at least three), so an elementary plaquette has four distinct links. Take any selected free links E* such that no Wilson plaquette contains two of them (the existing STAR1 choice is one admissible instance). Freeze ALL other links as Q. Every Wilson face involving a selected link is linear in its quaternion; hence the exact common unmarked conditional density is

  W(Q) product_(e in E*) exp(h_e(Q).u_e) du_e.

Static coclosed center signs can be absorbed into the staples. This is the original Wilson action, not a surrogate measure. Consider two specified perturbations of these staples delta_(s,e)(Q), s=0,1, and exact endpoint/source factors H_s(Q)>=0 measurable in the retained links. Retained-only action changes may be included in H_s. Then exact integration gives

  z_s(Q)=W(Q) H_s(Q) product_e Z(h_e(Q)+delta_(s,e)(Q)).

The second-order matched weight is

  z_s^{[2]}(Q)=W(Q) H_s(Q) exp(sum_e Q2(h_e(Q),delta_(s,e)(Q))).

In particular W product Z(h_e) is a common function of Q and remains inside both integrals; the linear and quadratic pieces also remain. Applying (PM3.a),

  |log(z_s/z_s^[2])| <= epsilon_s(Q):= (1/12) sum_e |delta_(s,e)(Q)|^3.

No smoothness assumption on Q or lower bound on |h_e(Q)| is needed.

If epsilon_s(Q)<=epsilon uniformly on the actual skeleton support, positivity gives

  |log(Z_1/Z_0)-log(Z_1^[2]/Z_0^[2])|<=2 epsilon,
  A(z)>=exp(-2 epsilon) A(z^[2]),

for A(z)=2 integral sqrt(z0 z1)/(Z0+Z1), with the same integration law. Thus the cubic leftover is a paid error, while class balance of the retained second-order weights is the remaining dynamical problem. For real zero sources the inequalities extend by restriction or monotone limits.

## PM3.4 — four-dimensional physical scaling and explicit UV sum

If the number of eliminated links M(a)<=Cvol Vphys a^-4 and the actual perturbations satisfy the curvature-sized bound

  sup_Q,e,s |delta_(s,e)(Q)|<=K beta(a) a^2,

then

  epsilon(a)<=Cvol Vphys K^3 beta(a)^3 a^2/12 ->0

along beta(a)=O(log(1/a)). This is an all-background consequence of the stated perturbation norm, not a proof that the global repaired center mark has this form.

For a_j=ell 2^-j and beta_j<=B0+B1*j,

  sum_(j>=0) epsilon_j <= Cvol Vphys K^3 ell^2/12 *
  [4B0^3/3+4B0^2 B1/3+20B0 B1^2/9+44B1^3/27].

The tail j>=J is the same expression with ell replaced by a_J and B0 by B0+B1 J; it tends to zero. This is a conditional summability ledger for any sequence of steps for which the exact structural premise has been independently verified. It does not declare successive exact decimations to have the same Wilson-star form.

## Adversarial gates

1. An ordinary link/holonomy deformation often has delta h=O(beta a), giving only epsilon=O(beta^3/a), which diverges. Our physical bound cannot be used for it. Even a globally small fundamental angle does not prove curvature-sized staple perturbations on every rough Q.
2. A repair map, good-set indicator, or endpoint source depending jointly on eliminated links generally destroys product factorization. For a single star with any fixed positive extra density, the generic support bound still yields absolute third cumulant <=2|delta|^3, hence remainder<=|delta|^3/3; it does not retain the 1/12 Haar-family constant. For many jointly weighted stars no additive sum follows without a new cumulant/connectedness estimate.
3. The one-step theorem is also available for U(1) with different constants. It pays a UV relative-source error and is not the non-Abelian infrared mechanism. The missing non-Abelian input remains in the second-order retained weights and in representing the actual topological mark by eligible curvature-scale perturbations.
4. The exact zero-field covariance is I4/4; the quadratic response is nonzero. Discarding it as another common scalar would falsify the comparison and lose the beta/stiffness information.
5. No Lean replay, no independent external audit, no Monte Carlo assertion is made. Analytic proof and the accompanying deterministic checker are separate evidence levels.
