# Scoped review of the second concurrent commutator channel

Date: 2026-12-08. Pinned author commit:
`a7f40c598a07e87b6ae8cca5f1bada058b23df69`, verified as FETCH_HEAD before reading.
Reviewed by `git show`:

- `research/convergence-airy-gccr-20261206/etd28-signed-quotient-20261208/COMMUTATOR-CHANNEL.md`;
- `research/convergence-airy-gccr-20261206/ETD28-QUOTIENT-DETECTOR-COMMUTATOR-CHANNEL.md`.

The author's files were not edited. This is a same-model internal analytical
cross-review and adds **zero ETD cycles**. The focus is C1--C9 and the top-level
scope of that channel; this is not an audit of every other new theorem in the
top-level packet or a replay of its numerical archive.

## Verdict

**PASS for the stated independent probability-Haar SU(2) reference channel and
the conditional residual-comparison theorem.** The sharp two-commutator
constant 1/3, repeated bound `3^(-k)`, and residual-price formula are correct.
Neither document identifies the independent reference channel with the
original interacting Wilson conditional law. Both preserve that embedding and
its relative weights as OPEN.

## C1: density, common normalization and posterior

For independent probability-Haar P,Q, the scalar component of their commutator
is `c=1-2RV`, with `R=|Im P|^2` of density
`(2/pi)sqrt(R/(1-R))` and an independent uniform V on [0,1]. The product-density
calculation therefore gives

\[
 f_c(c)=1-\arccos(c)/\pi,
 \qquad f_c(c)+f_c(-c)=1.
\]

This density is with respect to **dc**, not Haar measure on the group. With
equal bare label prior and weight `exp(t s c)`, changing to corrected trace
`x=sc` yields the pooled density `t exp(tx)/(2 sinh t)` and posterior
`E[s|x]=2 arcsin(x)/pi`, as stated. Integration by parts uses
`f_c'(c)=1/(pi sqrt(1-c^2))` and gives exactly

\[
 K_+=(e^t-I_0(t))/t,\quad K_-=(I_0(t)-e^{-t})/t.
\]

The zero limits, leading small-t coefficient `b_1=t/4+O(t^3)`, large-t
`1-sqrt(2/(pi t))+O(t^(-3/2))`, and the ratio asymptotic are correct. The
stationary binary-flip mass `2 min(p_+,p_-)` is also the right maximum at a
fixed corrected trace. Equal minimum classical action does not equate these
Haar masses.

## C2: group density and the exact 1/3 constant

For an n-dimensional irreducible unitary representation, Schur averaging
first over P and then Q gives

\[
 E\rho([P,Q])=I/n^2,
 \qquad E\chi_n(C_g)=n^{1-2g}.
\]

Independence of the 2g input variables is used here. It is not enough to know
their separate Haar marginals. The commutator product law is conjugation
invariant; Peter--Weyl uniqueness identifies its character expansion.
For g>=2, `|chi_n|<=n` gives the stated uniform absolute convergence and
integral-test tail `N^(3-2g)/(2g-3)`. Positivity comes from the actual word
measure, not the signs of individual characters.

The standard sine series on `[0,2pi]` gives
`sum sin(n theta)/n^3=theta(pi-theta)(2pi-theta)/12`. Substituting
`chi_n=sin(n theta)/sin theta` and replacing theta by `pi-theta` for -U
yields exactly

\[
 \frac{p_2(U)-p_2(-U)}{p_2(U)+p_2(-U)}
 =\frac{\pi-2\theta}{3\pi}.
\]

The endpoint limits are `pi^2/6` and `pi^2/12`. The pointwise bound 1/3 is
sharp at the center; for ordinary integrable terminal weights its supremum
can be approached by concentrating on shrinking center neighborhoods.

Multiplying the pointwise inequality by a common nonnegative W and integrating
preserves the bound. W may be noncentral and large, but it must be the **same
function of the corrected terminal element** in both sectors. Two unrelated
sector-dependent weights would not satisfy the conclusion.

The primary source was independently opened during this review: Magee--Puder,
arXiv:1902.04873v2, Theorem 1.1 (printed p.2) and the proof discussion at the
start of Section 2 (printed p.6),
https://arxiv.org/pdf/1902.04873 . It explicitly requires distinct independent
Haar inputs and gives the compact-group moment formula. No broader independent
audit of that paper's converse theorem is claimed or needed here.

## C3: convolution parity and residual price

With parity defined by translation by the central element -I, mixed even/odd
convolutions vanish. Odd convolved with odd remains **center-odd**; it does
not become even as a pointwise product would. Indeed an external center
translation changes either factor's sign, while a change of the integration
variable proves vanishing of the mixed terms. Hence

\[
 (f*g)^+=f^+*g^+,\qquad (f*g)^-=f^-*g^-.
\]

The pointwise domination `|p_2^-|<=(1/3)p_2^+` and positivity of convolution
therefore imply `|p_(2k)^-|<=3^(-k)p_(2k)^+`. This is a rigorous finite-number
continuous-group convolution result, not a finite-group or numerical-grid
approximation. Its count k is not a physical time.

For the displayed genuine embedding, put
`a=p_(2k)(U)r_0(z,U)` and `b=p_(2k)(-U)r_1(z,U)`. Then

\[
 |\log(a/b)|\le2\operatorname{arctanh}(3^{-k})+\Delta.
\]

Taking the hyperbolic tangent of half this bound gives C9 pointwise. Integration
uses the positive pooled weight `W_z(U)(a+b)` and preserves the same bound.
The residual r_m must include any class-dependent scalar normalization; it
cannot be separately normalized away.

**Precision guard for an exceptional set:** take it on the common comparison
coordinates `(z,U)`, where the paired likelihood-ratio condition is evaluated,
and define epsilon using its pushforward from the actual pooled density
`W_z(U)(a+b)/(Z_0+Z_1)`. Then the displayed
`epsilon+(1-epsilon)tanh(...)` bound is correct. An arbitrary class-dependent
event, or a reference-Haar exceptional probability, is not automatically this
quantity. This is the natural precise interpretation of the author's statement.

## C4 and original-Wilson scope

The correlated failure is exact because `[Q,P]=[P,Q]^{-1}`. Each pair is
individually product Haar, but their commutator product is I. The common
corrected-terminal weight gives sector masses `exp(t)` and `exp(-t)`, hence
`tanh(t)`. This directly blocks inference from pair marginals or a count of
loops to the independent convolution estimate. In U(1), even genuinely
independent commutators are I, so the reference mechanism does distinguish a
non-Abelian group effect.

The top-level text explicitly states that the Wilson change of variables,
actual residual ratio, admissible sources, physical spectrum and continuum
matching have not been proved. Its last section also states that the
two-commutator bound does not automatically realize the concurrent actual
Doob kernel. These qualifications are adequate. No identification with an
actual Wilson transition, and no physical gap conclusion, follows from this
review.

## Verification boundary

This reviewer independently recomputed the analytic normalization, sine-series
constant, convolution parity, comparison directions and correlated failure.
No new numerical suite was necessary to resolve a remaining algebraic issue;
the author's quadrature counts are not counted as a local replay. The primary
source check and cross-review contribute zero new research-cycle events.
