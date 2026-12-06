# Cycle 4 / TW: exact full-twist filter and amplitude–class correlation

2026-12-06. Baseline `52a56fa0f82c8cab32da432da231fa4862b282c2`.
Finite original-Wilson conditional algebra, with new finite controls.
REVIEWED: independent directed review by `five_cycle_frame`, with scope in
`TWIST-WALSH-REVIEW.md`. No physical-scale class balance or continuum gap
is inferred.

## Cycle ticket: construct, attack, repair

**Construct.** Extend CB-Z2.3's dense-label adapter to an exact all-coupling
description of the full six-twist channel. Retain its noise coefficients
instead of replacing the twist by its closed-sign class.

**Attack.** Uniform SO(3) sign-class marginals alone do not imply balanced
twist weights: the noise kernel depends on the actual plaquette amplitudes,
and these may correlate with the class. An explicit strictly positive finite
countercontrol below has uniform classes but nonzero projected imbalance.

**Repair.** Keep seven amplitude-weighted character moments (four in the
numerator, three nonconstant denominator terms), and pay the actual bad-set
and H-conditioning mass. The algebra is exact at every finite coupling.
The repaired physical input is signed class balance conditional on amplitudes,
or direct control of these weighted moments under the actual common law.

## TW1. Freeze the original law, including all six twists

On a finite cellular four-torus with all periods at least two, let
`G=F2^6`, ordered as `(01,02,03,12,13,23)`. Parallel positive links at
period two are distinct. Let `T tau` be a fixed representative of the
corresponding plaquette cocycle. Write `D sigma` for the coboundary of
center link bits. For SO(3) links q choose measurable SU(2) lifts and set

    h_p(q) = (1/2) Tr product_(boundary p) lift(q_e),
    J_p(q) = beta |h_p(q)| >= 0,
    (-1)^z_p(q) |h_p(q)| = h_p(q).

At zero h use a fixed measurable convention. The conditional center partition
is exactly

\[
 Z_q(\tau)=2^{-|E|}\sum_\sigma
 \exp\!\left\{\sum_p J_p(q)(-1)^{(D\sigma+z(q)+T\tau)_p}\right\}.
 \tag{TW1}
\]

All common center-blind action terms are kept in a positive exterior
measure `nu(dq)`. The **full common** q law is

\[
 \mu(dq)\ \propto\ \nu(dq)\,2^{-6}\sum_{\tau\in G}Z_q(\tau).
 \tag{TW2}
\]

The original three-temporal-plus-one-magnetic comparison is recovered
by conditioning the joint full law on

    H = span{01,02,03,23},       nu_* = 23,

not by independently renormalizing different q backgrounds. Here `nu_*`
denotes a character index, not the exterior measure. Let `mathcal G` be
the event that z is a closed 2-cochain. On this event,

    z = D sigma0 + T zeta(q),      zeta(q) in G.

The class is lift invariant. No geometric interpolation identifying it
with a continuum Stiefel–Whitney class is needed. A center-bit change in
TW1 gives

\[
 Z_q(\tau)=Z^+_{J(q)}(\tau+\zeta(q)).
 \tag{TW3}
\]

Thus, conditionally on q in the good set,

\[
 \Pr(\tau\mid q)=K_{J(q)}(\tau+\zeta(q)),\qquad
 K_J(u)=\frac{Z^+_J(u)}{\sum_v Z^+_J(v)}.
 \tag{TW4}
\]

This is an additive-noise channel **conditional on q**. Its noise is not
independent of the label after averaging q.

## TW2. A positive Fourier coefficient formula at every coupling

Set `t_p=tanh J_p`. For s in the dual group (identified with G), define

\[
 A_s(J)=\sum_{\substack{\eta\subset P:\D^T\eta=0\\T^T\eta=s}}
             \prod_{p\in\eta}t_p,
 \qquad a_s(J)=A_s(J)/A_0(J).
 \tag{TW5}
\]

Then

\[
 Z^+_J(u)=\Big(\prod_p\cosh J_p\Big)
            \sum_s A_s(J)(-1)^{s\cdot u},
 \qquad
 K_J(u)=2^{-6}\sum_s a_s(J)(-1)^{s\cdot u}.
 \tag{TW6}
\]

In particular, `a_0=1` and `0<=a_s<=1`. For every finite J, K is strictly
positive. A_s is a sum of nonnegative current weights, and A_0>=1.

**Proof.** Expand each plaquette exponential as
`cosh J_p [1+t_p (-1)^(D sigma+T u)_p]`. Uniform summation of sigma
keeps precisely `D^T eta=0`. Group the retained currents by `T^T eta`.
Summing all twists keeps s=0, proving the normalization in TW6.
The nonnegativity of a_s comes from TW5; the upper bound comes from its
being the expectation of a ±1 character under the positive probability K.
No positivity of the frustrated annealed Wilson law's Fourier coefficients
has been assumed. ∎

## TW3. Exactly four numerator characters and three denominator corrections

Let `L=H^perp={0,12,13,12+13}`, of size 4. For q in the good set set

\[
 d(q)=\sum_{s\in L}a_s(J(q))(-1)^{s\cdot\zeta(q)},\qquad
 n(q)=\sum_{s\in\nu_*+L}a_s(J(q))(-1)^{s\cdot\zeta(q)}.
 \tag{TW7}
\]

The character formula for `1_H` gives the **pointwise** identities

\[
 d(q)=4\Pr(\tau\in H\mid q),\qquad
 n(q)=4\mathbb E[(-1)^{\tau_{23}}\mathbf1_H(\tau)\mid q].
 \tag{TW8}
\]

Hence `d(q)>0`, `|n(q)|<=d(q)<=4`. If the good event has probability one,
the original projected imbalance is exactly

\[
 \boxed{b=\frac{\mathbb E_\mu n(q)}{\mathbb E_\mu d(q)}.}
 \tag{TW9}
\]

The denominator has the constant contribution a_0=1 and three additional
moments; the numerator has four nonconstant moments. These are the seven
relevant weighted characters for this one projected magnetic comparison.
Other observables/sectors need their own character sets; this is not a
certificate for the complete physical spectrum.

## TW4. Bad-set robustness with the actual conditioning price

Let `delta=mu(mathcal G^c)` and define **unnormalized good contributions**

    D_g=E_mu[1_good d(q)],        N_g=E_mu[1_good n(q)].

Then the original H-conditioned imbalance obeys

\[
 \boxed{|b|\le\frac{|N_g|+4\delta}{D_g+4\delta}.}
 \tag{TW10}
\]

At finite Wilson coupling the denominator is positive. More generally
use this statement whenever the conditioned comparison is defined.

**Proof.** Put `A=D_g/4`, `B=N_g/4`. The bad-set H mass a lies in
`[0,delta]`, and its signed mass y satisfies `|y|<=a`. Thus
`b=(B+y)/(A+a)`. Since `|B|<=A`, the upper bound
`(|B|+a)/(A+a)` is increasing in a. Substitute a=delta. ∎

This bound is optimal in the general class of probability data specified
only by A, B and delta: the bad mass may all lie in H with the maximizing
sign. This sharpness statement is not an equality example for a finite-coupling
Wilson kernel, whose conditional twist probabilities are all strictly positive.
It neither discards the bad region
nor replaces its conditional probability by delta. If certified
`|N_g|<=u` and `D_g>=v>=0` are available, a convenient consequence is
`|b|<=min(1,(u+4 delta)/(v+4 delta))` when its denominator is positive.
The retained denominator is essential when H is rare.

## TW5. Why unweighted topological balance is insufficient

Even when every nontrivial unweighted class character vanishes, one has
on the conditional good q law

\[
 E[a_s\chi_s(\zeta)]
 =E[a_s]E[\chi_s(\zeta)]
   +\operatorname{Cov}(a_s,\chi_s(\zeta)).
 \tag{TW11}
\]

The covariance need not vanish. Equivalently, the required quantity is

    E_J[a_s(J) E(chi_s(zeta) | J, good)],

with the actual amplitude/label joint law. The full twist sum in TW2
removes an explicit class offset from the center partition, but does
not turn that joint law into a product.

**Exact finite countercontrol.** On the cellular `(2,2,2,2)` torus retain
only the six coordinate 2-tori through the origin, four faces each.
The 24-face boundary matrix has rank 18. Its closed-current space is
the six-dimensional span of these tori and their homology classes are
independent. For an analytic check of the rank, within any selected coordinate
plane, the edges with the other in-plane coordinate equal to one belong to no
other selected plane. The closed-chain equations at these edges force its
four face coefficients to be equal. Each whole coordinate torus is closed,
and the six independent choices give kernel dimension six and rank 24-6=18.
Consequently

    K_J(u)=product_(i=1..6) [1+r_i (-1)^u_i]/2,
    r_i=product_(p in torus i) tanh J_p.

Let zeta be uniform on all 64 labels. For the 23 torus use `t_p=1/2`
if zeta_23=0 and `t_p=1/3` if zeta_23=1; keep all other torus parameters
fixed and strictly between zero and one. The label marginals are
exactly uniform and every conditional twist probability is positive.
Nevertheless the other twist coordinates remain uniform while

\[
 b_H=\frac12\left(\frac1{16}-\frac1{81}\right)
     =\frac{65}{2592}>0.
 \tag{TW12}
\]

This uses honest finite binary gauge conditional kernels on actual
four-dimensional cells. The deliberately chosen amplitude/label joint
distribution is a countercontrol to an inference about marginals; it is
**not** asserted to be the SU(2) Haar-induced distribution. The separate
exact control with a balanced good distribution of mass 9/10 and a bad
point mass of 1/10 inside H attains TW10 at `b=4/13` in the general
probability-data class, not in the finite-coupling Wilson class.

## TW6. Dilute, dense and intermediate uses of the same identity

The identity needs neither a high- nor a low-temperature expansion
convergence theorem: its current sums are finite.

- Dilute side: small a_s on the four numerator characters directly
  suppresses N_g, with denominator and bad mass retained.
- Dense side: replacing a_s by 1 is justified by explicit errors. Put
  `D_geom=4 mu(good and zeta in H)` and
  `N_geom=4 E[1_good chi_nu(zeta) 1_(zeta in H)]`. Then

      |D_g-D_geom| <= sum_(s in L\{0}) E[1_good (1-a_s)],
      |N_g-N_geom| <= sum_(s in nu+L) E[1_good (1-a_s)].

  These involve only seven selected characters instead of bounding
  all 63 nonzero twist errors. Insert them in TW10 with a positive
  certified denominator. No actual dense-regime probability is claimed.
- Intermediate side: retain a_s and estimate the seven signed,
  amplitude-weighted moments themselves. The uniform-class shortcut
  has been refuted by TW12.

This yields a finite computable interpolation between the unsigned
center-kernel regime and the dense geometric-label regime. Its genuinely
unpaid non-Abelian input remains the actual q distribution, including
closed-sign/bad-set probabilities, amplitude–class correlations, and
physical-scale matching. The same binary algebra also works for an
Abelian center decomposition; it does not prove that U(1) enters any
of these useful regimes.

## Source use and verification boundary

The frozen-law starting point is the concurrent `CB-Z2-ETD05.md`, especially
section 4. The present finite character calculation and robust conditioning
bound are derived directly. The existing OpenAI joint-integration/relative
normalization card motivates keeping amplitude and class under one law;
no two-dimensional source theorem is imported as a Wilson estimate.
This note does not use the recent external characteristic-two percolation
theorem. Its finite checks use exact rational arithmetic and finite GF(2)
linear algebra; no physical Wilson sampling is performed.
