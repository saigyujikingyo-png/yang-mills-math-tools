# G3: weighted quotient curvature, orbital cancellation and the missing center anchor

Status: PROVED-DRAFT for the geometric identities and finite controls;
CONDITIONAL for the actual tilted-law estimate. No physical gate is closed.
Primary sources newly retrieved after G3-TRIGGER.md: Lott,
[arXiv:math/0211065v2](https://arxiv.org/pdf/math/0211065), (3.9)--(3.11)
and the compact-group example following Theorem 2; Bauerschmidt--Bodineau--
Dagallier, [arXiv:2307.07619](https://arxiv.org/pdf/2307.07619), §2.4,
Proposition 2.5 and Theorem 2.8. The entropy normalization and exact quotient
control below are direct derivations; the Euclidean theorem is not applied
to a singular gauge quotient without its hypotheses.

## G3.1 The complete regular-stratum identity

Let a compact group act isometrically on a Riemannian manifold M. On a
principal regular stratum, let pi:M_reg -> Q be the Riemannian submersion,
v be its orbit volume, and W a smooth invariant function. Write X for a
horizontal lift and use O'Neill's norms over orthonormal horizontal and
vertical bases. The pushforward has density exp(-W) v against quotient
Riemannian volume. Lott's identity is

  (Ric_Q + Hess_Q(W-log v))(Xbar,Xbar)
  = (Ric_M + Hess_M W)(X,X) + 2||A_X||^2 + ||T_X||^2.       (GQ1)

Here the group action makes all terms invariant along the homogeneous
fiber. Its fiber transport preserves the invariant fiber measure up to
a constant, so the negative fiber-variance term in Lott (3.9) vanishes.
Without that hypothesis (or without a homogeneous isometric action),
(3.11) cannot simply be substituted for (3.9).

Consequently, a negative Hess(-log v) eigenvalue must be combined with the
FULL quotient Ricci tensor. It cannot be subtracted once more from the
right-hand O'Neill excess. Neon's reported finite-difference Hessian numbers,
for which no executable artifact was provided, do not by themselves refute
the weighted Bakry--Emery route. A negative Wilson-action Hessian of order
beta is a different possible obstruction; (GQ1) does not prove weak-coupling
positivity, uniform curvature, or a mass gap.

## G3.2 Exact countercontrol to the separate-Hessian inference

Take M=GL^+(3,R) with the Euclidean matrix metric and G=SO(3), acting by
left multiplication. The action is free. At M=r I, r>0, take the horizontal
vector H=diag(1,-1,0), of squared norm 2. The inertia matrix of the orbit is

  J(M)=tr(M M^T) I - M M^T,
  v(M)=constant * sqrt(det J(M)).

The straight line r I+t H is horizontal, so it projects to a quotient
geodesic. At r=1, J=2I, J'=-2H and
J''=2 tr(H^2) I-2H^2. Thus

  Hess_Q(-log v)(H,H)
    = -1/2 tr[J^-1 J''-(J^-1 J')^2] = -1.

Horizontal fields M -> M S, for symmetric S, have bracket M[S,T]. Hence
at I, A_H K=[H,K]/2. An orthonormal symmetric matrix basis gives
||A_H||^2=3/2. An orthonormal skew basis and its normal accelerations give
||T_H||^2=1/2. O'Neill's sectional formula for the flat ambient space gives
Ric_Q(H,H)=3||A_H||^2=9/2. By scaling, at every r I:

  Hess_Q(-log v)(H,H) = -1/r^2,
  Ric_Q(H,H) = 9/(2 r^2),
  (Ric_Q-Hess_Q log v)(H,H) = 7/(2 r^2)
                                = 2||A_H||^2+||T_H||^2 > 0.   (GQ2)

Thus the orbit-volume Hessian can be arbitrarily negative while the
complete weighted curvature is positive and arbitrarily large. This is
an exact regular quotient countercontrol, not a Wilson-model realization.

## G3.3 An upstairs formulation avoids an invented singular boundary

Now let M be compact, connected and without boundary, such as SU(2)^E,
and let W and R be smooth invariant functions. Put
mu_t proportional to exp(-W+tR) dvol_M, 0<=t<=1. The generator
L_t=Delta-grad(W-tR).grad preserves invariant smooth functions. Assume
on the regular stratum, of full measure, that

  (Ric_Q+Hess_Q(W-tR-log v))(Xbar,Xbar) >= kappa_t ||X||^2,
  kappa_t > 0.                                               (GQ3)

For a smooth basic function F=f composed with pi, the upstairs Hessian
splits exactly as

  ||Hess_M F||^2 = ||Hess_Q f||^2
                    + 2||A_grad F||^2 + ||T_grad F||^2.

Combining with (GQ1) gives Gamma_2,t(F)>=kappa_t Gamma_t(F)
a.e. on M. Integration is performed on the original smooth compact M,
not by assuming a zero boundary term at a singular quotient stratum.
The invariant spectral subspace is preserved by L_t; the usual integrated
Bochner/eigenfunction argument therefore yields

  Var_mu_t(F) <= kappa_t^-1 E_mu_t ||grad F||^2                (GQ4)

for invariant F. This proves a restricted Poincare bound under (GQ3).
No condition is asserted for nonsmooth decoder labels, discontinuous
excision maps, or domain changes. Those require a paid smoothing/domain
argument or a different entropy estimate.

## G3.4 The exact tilt entropy and a same-condition sign-residual price

For the above connected tilted law, the log-partition second derivative
is Var_mu_t(R), and therefore exactly

  D(mu_0 || mu_1)
    = log E_mu_0 exp(R)-E_mu_0 R
    = integral_0^1 (1-t) Var_mu_t(R) dt
    <= integral_0^1 (1-t) kappa_t^-1 E_mu_t ||grad R||^2 dt.   (GQ5)

To apply this to the actual marked LF1/CI1 interface, retain the actual
endpoints A,B, skeleton eta, static background and all discrete labels.
Suppose positive comparison sector weights have normalized interior laws
hat_mu_s and complete logarithmic residuals r_s, including any
sign-dependent prefactors. A proved measure transport identifying
hat_mu_1 with hat_mu_0 allows r_1 to be pulled back to the same space.
Let

  mu_0 proportional to exp(r_0) hat_mu_0,
  d = pulled-back r_1-r_0,
  mu_t proportional to exp(t d) mu_0.

Then the difference of the two integrated log residuals is EXACTLY

  R_1-R_0 = log E_mu_0 exp(d).

Under (GQ3) for this same tilted law and for smooth invariant d,

  |R_1-R_0| <= |E_mu_0 d|
        + integral_0^1 (1-t) kappa_t^-1 E_mu_t ||grad d||^2 dt. (GQ6)

This is a possible explicit CI1 price. The first term is an indispensable
normalization anchor, not a dispensable constant. CI2 then charges one
half of the whole right side to the balanced-bit entropy budget. The
minimum across layers stays inside the actual skeleton expectation,
and the external law remains the actual thermal-row law. If the
comparison-sector transport itself changes the law, its Radon--Nikodym
factor belongs in d. If it does not exist, (GQ6) is not available.

## G3.5 Center-constant counterexample and the outstanding input

Take two identical connected Gaussian interior spaces, with sector
weights 1 and exp(c). Each sector has exactly the same positive curvature,
and the aligned residual d=c has zero gradient. Yet the actual sign is
biased and the fair-reference sign entropy is log cosh(c/2), unbounded
as |c| grows. In (GQ6), the missing cost is precisely |E d|=|c|.
For the exact finite sign control weights 1 and 9, fair-reference KL is
log(5/3)>0 despite the identically zero within-sector gradient.

Thus neither positive within-sector curvature nor the mere removal of
an erroneous curvature no-go supplies non-Abelian center balance. The
new return to P1-MARKED-ENTROPY-LEDGER is a CORRECT complete residual price
with its mean anchor exposed. The actual conditional kappa_t, the mean
anchor, the gradient cost, the genuine transport and the separate thermal
heat trace remain OPEN. U(1) is not excluded by this general identity;
any SU(2) conclusion still needs a demonstrated group-specific input.
