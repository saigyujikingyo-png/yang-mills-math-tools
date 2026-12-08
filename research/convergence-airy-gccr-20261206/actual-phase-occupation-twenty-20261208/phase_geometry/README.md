# Phase geometry — five linked actual-law returns

Main gate: `P1-ACTUAL-PHASE-CYCLE-ROW-OCCUPATION`.
Baseline: `10e058e3b34d2b09ab4b1ede226e79eb94182a45`.
Status: **five PROVED-DRAFT research returns; typical-exterior gate OPEN**.

The main new finding is that a fixed four-cycle occupation test can miss a
large signed conditional gap even in an exactly solvable, genuinely
continuous, full-action four-dimensional Wilson conditional. Increasing
the cycle length logarithmically with transverse size repairs the test.

## What is actual and what is still open

Retain M separated open direction-2 link lines of w edges each. The frozen
exterior is assigned so that all four interior transverse staples cancel;
at the two endpoints, the four transverse staples sum to minus the outside
temporal staple. Every original affected plaquette is retained. The true
conditional density is exactly

\[
 Z^{-1}\exp\left\{\beta\sum_{j=1}^M\sum_{t=0}^{w-1}
                     u_{j,t}\cdot u_{j,t+1}\right\}.
\]

Its local endpoint lift parity is genuine. It has **not** been identified
with the repository's global magnetic class m. The exact conditioning value
is engineered. An open neighborhood has positive, explicitly paid actual
mass, but its invariant side-plaquette energy cost proves it rare.

## The fixed-cycle obstruction and its repair

Let a2=I2(beta)/I1(beta), and use the single global center quotient of the
M endpoint variables. The actual signed channel obeys

\[
 1-\|T\|^2=1-a_2^{2w},\quad
 d\le(1-a_2^{4w})^{M/2},\quad
 \kappa_4\le(1-a_2^{8w})^{M/2}.
\]

The gap stays positive while the usual four-cycle row loss disappears
exponentially in M. There are no exceptional rows hiding the effect:
these exact conditional rows are homogeneous.

For two true k-step bridges with common endpoints, the new normalized
2k-cycle has the actual D-edge marginal at every edge. Its phase occupation
obeys

\[
 I-B\succeq M_{d+\kappa_{2k}/(2k^2)},\qquad
 \overline\kappa_{2k}\ge
 \tfrac12(1-2k\overline d-\overline J_k),\quad
 J_k(y)=\int\frac{B^k(y,z)^2}{D^k(y,z)}d\pi(z).
\]

The mean bound becomes rowwise in the actual homogeneous construction.
Keeping the complete representation tail gives a concrete k=O(log M)
with kappa_(2k)>1/3 and row loss at least 1/(6k²), whenever the explicit
finite condition in PG4.10 holds.

For example, the analytic bounds evaluated at beta=32, w=8, M=1024 give:

| Quantity | Value |
|---|---:|
| Actual conditional signed gap | 0.53317498 |
| Upper bound on d | 2.21e-55 |
| Upper bound on kappa4 | 1.52e-11 |
| Chosen half-cycle length k | 16 |
| Lower bound on kappa32 | 0.49202340 |
| Conservative certified row loss | 1/1536 |

These are evaluations of proved finite formulas, not Gibbs measurements.

## Stable actual occupation and the remaining price

For a complete conditional log-weight perturbation of oscillation Omega,
with both actual marginals recomputed, PG5 proves

\[
 \kappa_{2k,P}(y)\ge e^{-12k\Omega}\kappa_{2k,0}(y)
          -4k e^{3\Omega}(e^{3\Omega}-1).
\]

Thus Omega<=1/(400k) preserves kappa>=1/4 and row loss>=1/(8k²).
All original sides and caps fit into the explicit budget
Omega<=2 beta M(14w+18) epsilon+Omega_src.

Late intake at shared head 99cebc229306e1f5a07271cb5bf92b742d050fc4
revealed concurrent ETD33 root R5's complete actual four-cycle stability
proof. Its k=2 mechanism is credited as overlapping work and counts zero
as a separate novelty. PG5's return is the growing-k stability budget
and its concrete four-dimensional neighborhood admission and rarity price.

The exact conditional good set therefore thickens to a positive actual
exterior event. It also forces at least 4M(w-1)(1-3epsilon) total deficit
on its interior side faces. The inherited source-free mean-energy input
gives actual joint probability at most C*/[beta(1-3epsilon)]. The newly
supplied, restricted ETD30B moment bound gives the stronger PG5.13; its
dyadic, uniform-coordinate-prior and source-free restrictions are retained.

The next task is to prove useful occupation for ordinary actual exteriors,
including growing cycle lengths. The constructed good event is too rare to
settle that task, and no mass-gap conclusion is claimed.

The center quotient, product-law blind spot and longer-cycle repair also
have a continuous U(1) rotor formulation with its full Fourier tail.
They are not intrinsically non-Abelian confinement mechanisms. This is
a mechanism-level control; no U(1) constants or U(1) numerical runs are
claimed here. All reported continuous checks use SU(2).

## Files and evidence

- `REPORT.md`: all five proofs and explicit scope.
- `TRIGGERS.md`: obstacles recorded before the relevant retrievals.
- `SOURCES.md`: primary proof locations, distillations and retrieval limits.
- `EVENTS.json`: five counted returns; checks and reviews count zero.
- `checks.py`, `checks.json`, `checks.log`: reproducible exact and numerical
  controls, run with `python checks.py` in this directory.
- `REVIEW-SP1-SP2.md`: zero-count separately tasked same-team review.

The checker passed 6,796 assertions. It enumerated 79,872 original 4D
faces across five tori, verified 40 exact quaternion full-action examples
including both caps, and enumerated 21,951 rational cycle states. It also
checked 12 complete positive joint-law reweightings and six continuous
SU(2) convolution quadratures, with maximum absolute discrepancy
2.22e-15. Continuous quadratures are floating-point diagnostics; the full
representation tails are separately bounded analytically. No interacting
Wilson Gibbs sampling, interval certificate, Lean proof, or outside
independent verification is included.
