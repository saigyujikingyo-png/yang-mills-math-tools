# H2 — Small odd Haar norm does not control arbitrary terminal weights

Status: **PROVED-DRAFT**. Actual Wilson probability and source coverage remain
open. This cycle is triggered by the failed attempt to transfer H1.2 to the
source-uniform center-ratio conclusion of ETD28 C7.

## Retrieval and distinction of orbit types

Alex Wright, *Sums of adjoint orbits and L2-singular dichotomy for SU(m)*,
Theorems 1.1–1.2 and the
conjugacy-class support discussion on printed pp. 1–2, was read from the
author-hosted full PDF. It distinguishes a singular orbit measure from an
absolutely continuous convolution, and distinguishes L2 regularity from
bounded density. We use that distinction to inspect exact supports before
applying any norm comparison; the elementary SU(2) support calculation below
is ours.

SciSpace also returned papers about `SU(2)/SO(2)` **double-coset** measures.
Those are different from the full SU(2) conjugacy-class measures used here;
their smoothness thresholds are not imported.

## One anchored commutator: exact mutually singular center laws

Let `a=Re Q`, and use the notation of H1. For every output C,

\[
\operatorname{Re}(CQ)=a.                                  \tag{H2.1}
\]

Conversely the output has the invariant probability measure on this translated
conjugacy class. Its center translate lies in
`Re(CQ)=-a`. If a is nonzero these closed supports are disjoint, so

\[
\operatorname{TV}(\mu_Q,(-1)_*\mu_Q)=1.                   \tag{H2.2}
\]

The failure persists with smooth strictly positive common terminal weights.
Set `W_h(C)=exp(h Re(CQ))`, for real h. The two class integrals are exactly
`exp(ha)` and `exp(-ha)`, hence

\[
b_h=\tanh(ha).                                            \tag{H2.3}
\]

For every fixed nonzero a the supremum over h is one, even though the odd
Haar-L2 norm in H1 is |a|. The source is invariant under simultaneous
conjugation of the retained Q and output C. The counterexample is therefore
not cured by asking only for gauge-invariant terminal dependence.

For exactly a=0 the two supports coincide and H1.4 applies. This is a genuine
singular discontinuity in the all-source comparison, not an error in the
continuous dependence of each fixed representation coefficient.

## Two independent conjugators: absolute continuity alone still fails

Let Q1,Q2 be fixed noncentral elements with `a_j=cos theta_j`,
`s_j=sin theta_j>0`, and take P1,P2 independent Haar. If sigma_j denotes
invariant probability measure on the conjugacy class of Q_j, then

\[
\operatorname{Law}([P_1,Q_1][P_2,Q_2])
=(\sigma_1*\sigma_2)*\delta_G,
\qquad G=Q_1^{-1}Q_2^{-1}.                                \tag{H2.4}
\]

Conjugacy measures commute with every measure under convolution, which pays
the rearrangement. Write `U=VG`. The scalar x=Re V has uniform density on

\[
I=[a_1a_2-s_1s_2,\ a_1a_2+s_1s_2],                       \tag{H2.5}
\]

because the dot product of two independent uniform axes on S2 is uniform on
[-1,1]. Probability Haar on SU(2) has trace-coordinate density
`(2/pi)sqrt(1-x^2)`. Thus the actual group density is

\[
f(V)=\frac{\pi}{4s_1s_2\sqrt{1-x^2}}\,\mathbf1_I(x).
                                                               \tag{H2.6}
\]

It is Haar-L2, consistently with Wright's result. If `a_1a_2 !=0`, the interval
I and its negative have an exclusive interval of positive length. A continuous
nonnegative terminal bump supported in that interval has one class mass
positive and the other zero. Adding a positive constant and letting that
constant decrease gives strictly positive continuous common weights whose
bias approaches one. Consequently two independent conditional conjugators
do not give a robust all-source replacement for the ETD28 theorem either.

For example `a_1=a_2=1/10` gives I=[-0.98,1], with an unmatched cap
(0.98,1]. Exactly one zero trace makes I symmetric; it does not solve the
near-zero stability problem. This exposes H3's concrete task: obtain a
pointwise positive even density and a uniform odd envelope after enough
genuine convolutions, paying the full representation tail.
