# Independent child-agent scoped review of SC1

Reviewer: /root/scale_local_gaussian. Reviewed artifact: scale-compact-work/SC1-RETURN.md as available 2026-12-07. This is a separate child-agent algebraic review, not Fable, a named external mathematician, Lean replay, or a review of the whole source literature. No new ETD cycle is counted for this review.

## Decision

**PASS for the stated quartic-tube lower bound and finite one-vertex Wilson ratio upper bound, with the document's explicit scope retained.** The result does not determine the small-physical-volume continuum asymptotic, and must not be promoted to that claim.

## Checks

1. For r>=1, the tube obeys ||X||²<=4r²+3r^-2<=7r². Each of three x1-cross-xj terms is <=1. For j,k>=2, the two cross terms involving n are perpendicular to n and have total norm <=2; bj cross bk is parallel to n with norm <=r^-2. Hence the three remaining squares are <=4+r^-4, and Q<=18. This orthogonal decomposition justifies the constant; a crude triangle square would give a worse number.
2. The polar Jacobian for x1 and the three longitudinal/transverse product fibers yield 4pi r² dr *(r/2)^3*(pi/r²)^3=(pi^4/2)dr/r. Fibers are determined by x1/r, so no extra overcount or Jacobian is needed. Integration to R/sqrt7 yields exactly the stated logarithm. The X=sqrt(g)Y substitution contributes g^6 in 12 dimensions and changes Q/g² to Q(Y).
3. The quaternion commutator trace identity and normalized positive-hemisphere Haar density give the stated finite Wilson lower bound. The scaling X=(2beta)^-1/4 Y contributes (2beta)^-3.
4. Anticommuting unit SU2 quaternions must both be purely imaginary and perpendicular. Their common centralizer is the center; U0,U1 independently take +/-1. The ordered perpendicular pair is an SO3 frame. Thus the twisted zero set has exactly four 3-dimensional compact components.
5. Adjoint transport splits the Hessian into three real connection complexes with d-vectors of squared norm 4,4,8. In each, |d|²I-dd^T has one zero and three positive eigenvalues. The three zero directions are exactly tangent to the gauge orbit. Compactness plus this uniform positive normal Hessian gives a local Gaussian upper integral O(beta^-9/2); the complement is exponentially bounded. This supplies the claimed twisted upper bound without assuming a formal saddle expansion is exact.
6. Dividing by the periodic lower bound gives O(beta^-3/2/log beta). Under beta=4/g², division by g³ then tends to zero. This is enough to refute a universal nonzero g³ prefactor based only on regular-stratum dimension counting in this micro-model. It is not an exact asymptotic.
7. The quartic Hamiltonian unitary scaling q=g^(2/3)y gives H(g)=g^(2/3)H(1) after dilation. Its use as a thermal-versus-ground-state guard is valid; the existence of the physical Yang–Mills ground-state approximation and its coupling uniformity are not inferred.

## Scope condition to preserve in publication

Retain all of: finite single-vertex commutator model; no even-lattice reflection-positive gate; ratio upper bound, not exact asymptotic; no simultaneous a->0 physical-volume limit; no independent verification of the imported source papers beyond the precise portions the originating agent read.
