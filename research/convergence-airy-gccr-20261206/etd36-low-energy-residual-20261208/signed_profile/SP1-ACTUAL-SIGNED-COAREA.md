# SP1 — Actual signed coarea, with support escape retained

Status: PROVED-DRAFT. Base 59566bd0a01a4edcf7ea95d2c4be81c0e2a95921.
This is an actual-law interface, not an estimate of its Wilson input.

## Contract

Let pi be the true retained probability marginal. Let W_+(dx,dy),
W_-(dx,dy) be symmetric nonnegative measures whose sum has marginal pi.
They are the two character classes of the actual positive physical center
lift (or the explicitly paid common cap law). Define the real selfadjoint
contraction T by

    <f,Tg> = integral f(x)g(y) [W_+ - W_-](dx,dy).

For the physical application T is PSD, being unitarily the corresponding
positive transfer sector. Its complete-source gap is lambda=1-||T||.
If instead T is an arbitrary signed conditional operator, use the positive
operator B=T*T and its actual composed positive reference D=Q*Q, where
the actual unsigned conditional Q dominates |T|. Use W_+=(D+B)/2 and
W_-=(D-B)/2 as joint measures; |B|<=D and D has marginal pi. The Jordan
parts of B alone may have smaller total marginal and are not the stated
probability contract.
No marginal, hidden class weight, or physical source is replaced.

For measurable S and tau:S->{+1,-1}, put

    C(S,tau) = (W_++W_-)(S,S^c)
       + sum_{sigma=+1,-1} integral_{S x S}
             1_{tau(x) != sigma tau(y)} W_sigma(dx,dy).

The first term is actual escape from the support. The second keeps
frustration on the support. Both integrals use ordered pairs; this fixes
all factors of two. Define h=inf C(S,tau)/pi(S) over pi(S)>0.

Then

    h^2/2 <= lambda <= 2h.                              (SP1.1)

The result holds for all complex L2 sources, by splitting real and
imaginary parts. Center-section changes multiply T by a sign conjugacy
and transform tau; C and h are invariant. The positive-marginal contract
is essential; an unnormalized spin-network adjacency is not this kernel.

## Complete proof for a probability integral kernel

The exact form is

    E(f)=<f,(I-T)f>
       =1/2 sum_sigma integral (f(x)-sigma f(y))^2 dW_sigma.

Take a real f. For t>=0 set S_t={f^2>t}, tau_t=sgn f on S_t.
Tonelli gives integral_0^infty pi(S_t)dt=||f||_2^2.
For a=|f(x)|, b=|f(y)| the layer integral of the boundary term is
1/2 |a^2-b^2|. The layer integral of the internal mismatch is
1_{sgn f(x) != sigma sgn f(y)} min(a^2,b^2).
Thus, edge by edge, their sum is bounded by

    1/2 |f(x)-sigma f(y)| (|f(x)|+|f(y)|).

For equal transported signs this is equality. For unequal signs the
left side is (a^2+b^2)/2, bounded by (a+b)^2/2. Cauchy-Schwarz and the
probability marginals imply

    integral C(S_t,tau_t)dt
      <= sqrt(E(f)) [1/2 integral (|f(x)|+|f(y)|)^2 d(W_++W_-)]^(1/2)
      <= sqrt(2 E(f)) ||f||_2.

Since C(S_t,tau_t)>=h pi(S_t), this proves the lower bound.
Truncation proves the statement for every unbounded L2 source.
Conversely use f=tau 1_S. Its energy is exactly

    E(tau 1_S)=boundary + 2 mismatch <= 2 C(S,tau).

Take the infimum and use PSD of T to identify the bottom of I-T with
1-||T||. Without PSD the conclusion controls the top eigenvalue, not
the magnitude of a possible negative bottom eigenvalue.

## Relation to the inherited signed-power reserve

This does not reprove or count ETD35 CD1. CD1 controls a multiplication
reserve from the actual absolute row of an already signed power. SP1
instead retains escape from every possible source support, and so needs
no prior neutral Poincare gap and no essential infimum of a local row
loss. The input h is an actual nonperturbative set/phase profile still
to be estimated. It is not supplied by a large average negative-cycle
probability. For a replica power B^k, apply SP1 to that actual kernel:

    ||T|| <= (1-h_k^2/2)^(1/(2k)).

The power index need not be physical Euclidean time. For the actual
center quotient of P_N it is already a physical-time sector; neutral
centering remains a separate obligation.

## Primary mechanism read

Lange, Liu, Peyerimhoff, Post, arXiv:1502.06299v3 (14 Aug 2015),
Definitions3.4–3.5, Lemmas4.3–4.4 and proof of Theorem4.1, PDF pp.5–10.
Read the complete threshold/coarea and Cauchy-Schwarz proof. The paper
proves finite graph and manifold results; the probability-kernel,
soft-sign, physical center/cap application and all-source normalization
above are written out directly rather than asserted by analogy.
The real two-character case gives the constant displayed here.

https://arxiv.org/pdf/1502.06299

The first versioned arXiv URL and a Durham URL did not open; the
unversioned PDF identifies itself as v3 and supplied the complete proof.
SciSpace was discovery only. Local/remote text searches found no prior
Cheeger statement in inspected repository files; the GitHub code search
was flagged incomplete and is not evidence of exhaustive novelty.
ETD34 R2 already cited this same paper for section switching, explicitly
without importing a Cheeger hypothesis. Its actual physical admission
and switching covariance are inherited here, not new parts of SP1.

## Remaining obstacle

The actual Perron kernel is not explicitly available. A computed positive
cap/polynomial approximation may change both signs after Fourier summing
and retained marginals. An additive bound on a signed numerator alone
does not compare h. SP2 must retain the original positive lifted edge
measure before normalization.
