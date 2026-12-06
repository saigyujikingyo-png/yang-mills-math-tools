# Independent scoped review of NR10

Reviewer: parity-entropy subagent, separate from the root NR10 derivation.
Date: 2026-12-06.
Reviewed files:
- neon10-root-work/NR10-ACTUAL-DEFECT-PROBABILITY.md
- neon10-root-work/nr10_defect_checks.py

**Decision:** PASS for the stated finite classical trial, conditional
Wilson lower bound, finite-beta volume avoidance bound, and probability
countercontrols. The author's stated continuum limitation is essential
and correct. This is one review of NR10, not a new ETD cycle.

No claim of external Fable review, Lean certification, independent
reproduction of Neon's MC/optimization, or proof of a continuous mass gap
is made. The cited external source attribution and density provenance
were not reread in this review; the review covers the self-contained
mathematics and exact script.

## 1. Four-link action trial — PASS

For periods at least three, the four links of a chosen oriented face
belong to 24 link/plaquette incidences. The chosen plaquette contributes
four incidences. Each of the remaining 20 incidences belongs to a
different plaquette, carrying just one modified edge. Thus the claimed
action
\[
1-\cos(4\theta)+20(1-\cos\theta)
\]
is exact. A sufficiently small positive displacement from
\(\theta=\pi/8\) gives one negative plaquette and leaves the other 20
positive. That negative face is incident to \(2(4-2)=4\) distinct
three-cubes, producing the elementary dual closed loop.

Consequently,
\[
\inf S/\beta\le1+20(1-\cos(\pi/8))
\]
is valid as an infimum. At the limiting angle the selected trace is
zero, so it is correctly not called an attained negative-sign event.

The rational half-angle parametrization is a unit quaternion exactly.
The script checks the sign of its fourth power and the rational action
inequality without trigonometric rounding, on actual 3^4, 4^4 and 6^4
periodic cell complexes. This is a feasible upper bound; it does not
prove optimality or certify the reported L-BFGS value 2.2261.

## 2. Twelve edges, 54 incident plaquettes — PASS

A spatial elementary cube has 12 positive links. Every edge belongs to
six plaquettes in four dimensions, giving 72 incidences. Six faces
inside the cube have four cube edges each, accounting for 24 incidences.
Every external touching plaquette has exactly one cube edge when all
periods are at least three. Therefore there are 48 such faces, and
\[
6+48=54
\]
distinct plaquettes touching the variable link set.

This count was also independently enumerated without calling the
author's geometry routine on anisotropic periods (3,4,5,6) and
(5,3,4,3). Both yielded multiplicity histogram
\(\{1:48,\;4:6\}\). The exclusion of period two matters because periodic
identifications can alter distinct-cell incidence bookkeeping.

## 3. Conditional exponent and local event — PASS

After fixing all other links and twist labels, the only link-dependent
part of the conditional Wilson exponent consists of these 54
plaquette terms, with coefficients of absolute value at most beta.
Its oscillation is at most 108 beta. If normalized product Haar is
\(dH\), then for every conditional exterior configuration,
\[
\frac{d\mu_c}{dH}
=\frac{e^{V}}{\int e^V\,dH}
\ge e^{\inf V-\sup V}\ge e^{-108\beta}.
\]
No minimizer comparison, expansion around a saddle, or prefactor
asymptotic is used.

For the robust target \(q=(4/5,0,0,3/5)\), the fourth power has real part
\(-527/625\). The other cube-face traces are \(4/5\) four times and \(1\)
once. Each four-link plaquette changes in SU(2) geodesic distance by at
most the sum of the four link distances. The real part of a unit
quaternion is 1-Lipschitz for this geodesic distance. Thus twelve link
balls of radius \(r=1/16\) preserve all six face signs: their possible
trace changes are at most \(4r=1/4\), below every listed margin.

The normalized S^3 ball mass is
\[
v(r)=\frac2\pi\int_0^r\sin^2t\,dt.
\]
Using \(\sin t\ge t/2\) for \(0\le t\le1\) and \(\pi<4\) gives
\(v(r)\ge r^3/24=1/98304\). Multiplying twelve ball probabilities and
the conditional density lower bound proves
\[
\mu(M_c=1\mid U_{c^c},\mathrm{labels})
\ge 98304^{-12}e^{-108\beta}.
\]

This remains true under positive mixtures of the original Wilson twist
laws, since each posterior conditional component has the same bound.
For a restored Wilson bridge, all twelve links must be free internal
links; endpoints and all other factors must belong to the conditioned
exterior. The statement must not be transferred to a hard-conditioned
good set or a generic coarse action. NR10 correctly retains these
restrictions.

## 4. Disjoint cubes and avoidance — PASS

The proposed family has disjoint link supports: at each time coordinate
take spatial cube origins spaced by two. The count is
\[
M=N_0\prod_{i=1}^3\lfloor N_i/2\rfloor.
\]
The event that a previously exposed cube has no sign monopole is
measurable outside the next cube's twelve links. Conditional expectation
onto this smaller sigma-field preserves the lower bound on the next
defect probability. Therefore
\[
\Pr\left(\bigcap_{i=1}^M\{M_{c_i}=0\}\right)
\le(1-p_\beta)^M.
\]
The global no-monopole event is a subset of this event, proving the
claimed avoidance upper bound. Interactions between different cube
neighborhoods do not invalidate the tower argument; defect independence,
FKG, and Poisson approximation are unnecessary.

At fixed finite beta on a finite torus, an open neighborhood of the
all-identity configuration has all plaquette traces positive and
positive Wilson probability. Hence the exact global no-monopole
probability is strictly positive there, even if a finite simulation
reports zero occurrences.

## 5. Continuous refinement limitation — PASS, essential

Under the stipulated one-loop relation,
\[
\log M=(12\pi^2/11+o(1))\beta+O(1).
\]
Hence
\[
\log(Mp_\beta)
=(12\pi^2/11-108+o(1))\beta+O(1)\to-\infty.
\]
The proved avoidance upper bound consequently approaches 1, not 0.
It establishes neither survival nor collapse of the no-monopole event
on that scaling trajectory. The exact feasible classical action upper
bound cannot replace the missing conditional activity estimate with a
smaller exponent.

The common-measure qualification is especially important: the finite
energy result controls a full genuine conditional Wilson law. A claimed
unconditional monopole density or a classical trial does not provide the
same information under a source-weighted or thermal law.

## 6. Moment and sampling countercontrols — PASS within scope

In the two-component Bernoulli mixture,
\[
\mathbb EN=n/4+1/(2n)\to\infty,\qquad
\Pr(N=0)\to1/2.
\]
The law has full support. It is positively associated: conditional
covariances of increasing functions are nonnegative under the product
law, and their conditional means are increasing functions of the scalar
mixing parameter, yielding a nonnegative second covariance term.
This explicitly defeats the implication from divergent first moment
to vanishing avoidance probability, even in an associated model.
It is correctly not labeled a Wilson counterexample.

The zero-of-30 one-sided binomial endpoint
\(1-0.05^{1/30}\) is correct only for genuinely independent observations.
No such independence or effective sample size is supplied for Neon's
chains. The density discrepancy arithmetic gives 25.7 of the published
error units, but cannot be promoted to a cross-study significance test
without matching geometry, definitions and the other uncertainty.

## 7. Reproduction

The author's script was copied into this review directory and run
unaltered; it produced EXACT-FINITE-CONTROLS-PASS. Its original and replay
SHA-256 hashes match in NR10-REPLAY-RECORD.json. The replay output is
NR10-CHECKS.json in this review directory; no parent repository files
were modified.

The script uses assertions, but explicitly refuses optimized Python
mode. This fail-closed guard was checked with python -O and rejected
execution as intended. All mathematical acceptance checks use exact
rational arithmetic; floating quantities are display-only.

**No required repair found.** Retain the finite scope and conditional
scaling language in any integration. Do not use this review to upgrade
the unproved continuum defect activity, Neon's asymptotic Poisson claim,
or a physical spectral gate.
