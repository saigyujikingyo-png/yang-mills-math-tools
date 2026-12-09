# Scoped same-team review of root SM4 and SM5

Reviewer: joint_block agent, 2026-12-08. This is an independently tasked
same-team mathematical review, not an external model or formal verifier.
Counts zero ETD cycles.

Read SM4-CORRELATED-DOMINO-MOMENTS.md and
SM5-COMPLETE-LOOP-SOURCE-MOMENTS.md in full. SM1/SM2 moment constants are
inputs in this scoped review; this document does not claim a fresh proof
of those earlier polynomial moment theorems.

## Findings

- The domino simultaneous normalization map contracts in the maximum
  Euclidean metric by at most1/3. Its affine normalization paths stay
  at norm at least |a|-beta>=3beta, so integrating the normalization
  derivative does not cross zero.
- The exact domino remainder is beta(u-u*) dot(v-v*). Its magnitude is
  bounded by beta(delta1+delta2), giving a global maximum at the fixed
  point and the two distinct product radial reference strengths.
- The ratio of radial normalizers is at most the product of
  ((h+beta)/(h-beta))^(3/2). Two factors with h>=3beta give8. The lower
  and upper product references differ, so this comparison is consistent
  with APO20's positive joint-versus-product information obstruction.
- For the true oriented elementary plaquette, the original incidence
  is21 faces: one quartic and20 distinct linear faces. The joint_block
  checker independently verifies this and the original action for all64
  global twist labels. The geometry is not the older20-face parallel-link
  rotor.
- In the quartic term, each mixed Euclidean Hessian block has norm<=beta
  on the product of unit balls. Taylor's integral remainder yields
  beta sum_(i<j)|du_i||du_j|, including all cubic/quartic contributions.
  The subsequent3beta sum delta_i is correct.
- The maximum-metric contraction constant3/(3+sigma) is valid. The
  positive gap h_i-3beta>=sigma beta gives both unique maximum and
  finite normalizer comparison, with C_sigma=((6+sigma)/sigma)^6.
- The displayed normalized L^(2p) bound follows from p<=C q_- and
  p>=C^-1 q_+, plus E_q+|F|^2>=alpha E_q-|F|^2: the power is
  C^(p+1) alpha^(-p), as stated.
- The failure event min|a_i|<(4+sigma)beta is exterior/class measurable.
  For every internal completion it forces the sum of20 external
  corrected deficits to exceed1-sigma. Taking the original expectation
  therefore gives20 C_E/[beta(1-sigma)] without an artificial exterior
  law or link independence. Overlapping-block occupation by Markov also
  remains valid.

No blocking defect was found in these steps at the stated scope. Retain
all qualifications: beta>=1/sigma for the rescaled coefficient comparison,
fixed finite source degrees, the original mean-energy hypotheses, and
actual source/class normalizers after outer averaging. This result does
not provide an Lp bound for an arbitrary pooled class mixture or a bound
on source-weighted bad-exterior Gram mass. It does not prove center balance
or physical signed-message contraction.
