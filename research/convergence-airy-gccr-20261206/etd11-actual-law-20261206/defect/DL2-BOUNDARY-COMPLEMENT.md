# DL2 — An exact original-Wilson exterior reverses the cube-charge event

Date 2026-12-06. Baseline 77edb4232bcd94bec19a7022147ae99233cd4fc2.
Status PROVED-DRAFT; rational quaternion checker accompanies this file.

## Trigger, retrieval, and return to the same gate

DL1 supplies a uniform LOWER conditional charge probability, including on
two-dimensional probe arrays. A local-repair strategy still needs UPPER
cluster or source-relative defect estimates. A small unconditional defect
density does not supply a small conditional probability under every
exterior. DL2-TRIGGER.json records that obstruction before fresh retrieval.

SciSpace extracted the comparison scope of Bricmont–Lebowitz–Pfister,
*On the equivalence of boundary conditions* (1979). The primary author-hosted
PDF was then read, pp.575–576, definition (10) and theorem/proof (12):
boundary-energy comparisons carry factors exp(±2 beta C), not a bound
uniform in beta. The theorem concerns the SAME event under two boundary
laws. Our example goes further: the conditional density stays identical
while the exterior-dependent topological event changes to its complement.
The following construction is proved directly, not attributed to that paper.

## 1. Coordinates and the two exterior configurations

Use a periodic four-dimensional cubical lattice, each period at least 3.
Coordinates are (x,y,z,w); the cube c has base (0,0,0,0) and directions
x,y,z. Its two free links are

  e = ((0,0,0,0), x),   f = ((0,1,0,0), x).

The flat exterior E0 sets every other link equal to I. The second exterior
E1 differs only at

  g0 = ((0,0,1,0), y),   U_g0 = q^{-1},
  g1 = ((1,0,1,0), y),   U_g1 = q,
  q = (-3/5, 4/5, 0, 0) in unit quaternion coordinates.

Neither g0 nor g1 belongs to any plaquette containing e or f. For example,
the shared xy face is at z=0; xz faces containing a free x link contain
x and z links only; and xw faces contain x and w links only. The second
xy face at each free edge is also at z=0. The incidence checker enumerates
the full periodic lattice, rather than relying on a drawing.

Thus both exteriors give EXACTLY the same normalized two-link density:

  H(u,v)=5u_0+5v_0+u·v,      dmu_beta proportional to exp(beta H) du dv.

Each free link has six incident plaquettes; they share one, so all eleven
affected plaquettes have been retained. Exterior-only action terms cancel
from the normalized two-link conditional law.

## 2. Exact cube-sign reversal

At E0 the six cube-face half-traces are, in orientation-independent order,

  u·v, u_0, v_0, 1, 1, 1.

At E1 the three varying traces remain unchanged, while the fixed faces
have half-traces

  -3/5, -3/5, -7/25.

Indeed the top xy face has quaternion q squared (or its inverse), whose
real part is 2(9/25)-1=-7/25; the two yz faces have real part -3/5.
Their product is strictly negative. Hence, outside the zero-trace null set,

  {M_c=1 at E1} = complement of {M_c=1 at E0}.

Consequently, for every beta >= 0, the actual original-Wilson conditionals
satisfy the exact identity

  P_E1(M_c=1) = 1 - P_E0(M_c=1).                  (DL2.1)

By DL1's flat-exterior calculation,

  lim_(beta->infty) -beta^{-1} log P_E0(M_c=1) = 11-5sqrt(2).

Therefore P_E1(M_c=1) tends to one. There cannot be an exterior-uniform
upper bound epsilon_beta tending to zero for raw cube-charge probabilities.
In fact the two-link conditional density alone, even known EXACTLY, does
not determine which parity is rare: the fixed complementary faces matter.

## 3. Positive-measure and scope checks

The example is not invalidated by the exact exterior having Haar measure
zero. At E1 the unique maximum of H is u=v=I and its cube charge is strict:
all six traces are bounded away from zero. Uniqueness plus compactness
gives a positive score gap outside a neighborhood of this maximum. The
same concentration into the charged neighborhood persists for an open
set of nearby exteriors. Each such exterior neighborhood has positive
Wilson probability at every finite beta. This establishes the failure of
an essential-supremum conditional sparsity claim as well as a pointwise one.

No lower bound on the thermal probability of these exteriors is claimed.
Their Wilson weight can be exponentially suppressed; that is exactly the
outer-background cost a valid repair or marked-source argument must pay.
The construction uses an Abelian subgroup of SU(2), so it is a diagnostic
against an unjustified conditional estimate, not a confinement mechanism.

## 4. What this changes in P1-MARKED-RENORMALIZED-RESPONSE

A prospective repair proof may not replace the actual joint background /
defect law by a Bernoulli upper envelope justified only by a small marginal
density or by the magnitude of the two-link conditional field. Either it
must retain the outer-background likelihood, or it must estimate repair
costs directly under the actual Wilson law. DL3 takes the latter route:
it asks whether even a beta|w_p|-weighted microscopic repair can have a
uniform total expected cost near a fixed physical two-dimensional probe.

The main physical class-balance, marked-response, and mass-gap gates remain
OPEN. No conclusion about absence of a useful local decoder follows from
the failure of an arbitrary-exterior upper bound.
