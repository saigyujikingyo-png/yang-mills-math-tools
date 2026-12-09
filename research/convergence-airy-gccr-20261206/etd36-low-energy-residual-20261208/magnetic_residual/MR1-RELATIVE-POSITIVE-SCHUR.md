# MR1 — sharp Schur completion from an actual positive relative remainder

**PROVED-DRAFT.** Same finite original SU(2) Wilson transfer, fixed static
magnetic background, physical Gauss space, all electric sectors. No
refinement-uniform dynamical estimate is supplied. The positive middle-cut
construction and its relative error are inherited from ETD34-PHYSICAL-SIGNED20
R1; the generic block inertia identity is inherited from ETD34 PT4.

## 1. The new quantity and why it has no magnetic supremum

Let L=A^N, N=2q+1, and let F=A^q A_J A^q be the inherited finite-rank
positive middle-cut operator. Its exact full magnetic half blocks remain.
With the previously paid scalar kappa=1-epsilon>0,

    0 <= F <= L                       (operator order),
    kappa L(x,y) <= F(x,y) <= L(x,y)  (pointwise kernels).

These are separately proved statements; one does not imply the other.
Write Lambda=||L||=lambda_0(A)^N, f0=||F||, and E=L-F. Pointwise domination
and positivity of the full original kernel give

    ||E|| <= epsilon Lambda,
    kappa Lambda <= f0 <= Lambda.

Consequently one may certify

    0 <= E <= tau I,  tau=epsilon f0/kappa,

or replace f0 in tau by any rigorous upper bound. This contains no B_max,
inverse tiny class mass, or A^2 magnetic moment. It is still a global
relative-error price, not a proof that actual low dynamics contracts.

Let P be the orthogonal projection onto range F, Q=I-P. Remove any
exactly null feature directions before forming P. Put

    F0=F|_(P H), U=P E P, C=Q E P, D=Q E Q.

Then L=[[F0+U,C*],[C,D]], and 0<=U<=tau P. The measured quantity U is
the actual low compression of the omitted positive transfer, not an
independently sampled covariance.

## 2. Sharp completion theorem

For x>tau,

    C*(x-D)^(-1) C <= U(tau P-U)( (x-tau)P+U )^(-1),        (1)

and hence

    F_actual(x) <= F0 + g_x(U),
    g_x(U)=x U((x-tau)P+U)^(-1).                           (2)

No commutation of F0 and U is assumed. The rational functions of U
commute with U itself, which suffices.

Proof. The convex scalar function t -> (x-t)^(-1) lies below its chord
on [0,tau]. Functional calculus followed by the unital compression yields

    P(x-E)^(-1)P <= x^(-1)P + U/[x(x-tau)].                 (3)

The left side is [xP-U-C*(x-D)^(-1)C]^(-1), by the exact Schur identity.
Both sides of (3) are strictly positive. Inverting reverses their order,
so

    C*(x-D)^(-1)C
      <= xP-U-x(x-tau)((x-tau)P+U)^(-1)
       = U(tau P-U)((x-tau)P+U)^(-1).

This proves (1); adding U gives (2). If tau=0, E=0 and the assertion
reduces directly to F0. The proof works with an infinite high space.

The bound is sharp given U and 0<=E<=tau I. On P H plus a copy of it,
take

    E=[[U, sqrt(U(tau-U))],
       [sqrt(U(tau-U)), tau-U]].

Its square is tau E; thus E/tau is a projection. Every inequality in
(1) is equality for this dilation. Extra zero directions are harmless.
This sharpness is an operator control, not a claim that all extremizers
are original Wilson transfers.

Compared with using only E^2<=tau E, (1) keeps the subtraction U^2 and
the denominator x-tau+U. The earlier rough majorant tau U/(x-tau)
can be much larger. U=0 forces the exact coupling C=0.

## 3. Complete physical inertia certificate

The exact block identity counts every eigenvalue of L above x by the
positive index of F_actual(x)-xP. Therefore if

    ind_+(F0+g_x(U)-xP) <= 1,

and an actual neutral Rayleigh trial in P H gives l>x, then

    lambda_nonvac(A)^N / lambda_0(A)^N <= x/l < 1.          (4)

All nontrivial electric sectors must have zero positive index; the
neutral sector may have at most one. F and P commute with the true
center actions, so this test can be done sector by sector. The exact
vacuum is neutral even though range F need not contain it exactly.

One may use a certified upper U_plus>=U with U_plus>=0: g_x is operator
monotone on [0,infinity), since g_x(U)=xP-x(x-tau)[(x-tau)P+U]^(-1).
Thus g_x(U)<=g_x(U_plus). DO NOT spectrally clip U_plus at tau and claim
it is still above U: that is not justified when the matrices do not
commute. This robustness observation is part of MR1, not a second event.

## 4. Actual feature Gram, one extra propagation

Write F=V V*, with the inherited finite magnetic/half-block feature map
V. On its independent coefficient space G=V*V>0, and W=V G^(-1/2) is an
isometry onto P H. In these coordinates

    F0=G,
    U=G^(-1/2)(V* L V)G^(-1/2)-G.                        (5)

The finite matrix V* L V uses one extra full original propagation between
the actual features. Formula (5) does not replace it by products of
separate feature averages. G and V* L V can be enclosed by the exact
continuous Haar polynomial machinery, but their dimensions and source
Gram conditioning remain visible. The nonnegative U can alternatively
be integrated through the positive omitted-cut kernel to avoid a
subtraction of close independently approximated matrices; that exposes
the next concrete obstacle.

## 5. Primary proof mechanism and novelty boundary

Hansen, Pecaric and Peric, *Jensen's operator inequality and its
converses*, arXiv:math/0606590v3 (19 Dec 2006), Section3 Theorem2 and
the complete proof on PDF page4, equations(7) and the preceding affine
chord construction: https://arxiv.org/pdf/math/0606590v3 . The full
chord/positive-map/operator-monotonicity proof was read after the MR1
trigger. The paper's general operator inequality is not new here.

The return is its sharp noncommuting residual completion for the actual
positive relative Wilson middle cut, with true normalization, finite
feature Gram, all-sector inertia and legal positive kernel restrictions.
Raw hard Peter–Weyl truncation need not obey the needed pointwise
relative envelope. A simultaneous magnetic polynomial replacement
also does not automatically preserve F<=L in form order; do not use
that different approximation here without a separate repair.

Existing legal pinned domains are covered only when the inherited
positive continuous remainder and the same relative kernel comparison
survive restriction. No arbitrary L2 point evaluation is used.
