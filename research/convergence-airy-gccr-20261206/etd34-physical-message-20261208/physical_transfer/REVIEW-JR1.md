# Scoped cross-agent audit of JR1

Reviewer: `/root/physical_transfer34`; author: `/root`. Date: 2026-12-08. This is a **same-model cross-agent mathematical review**, not external independent-model verification and not a formal proof assistant check. Scope is `../joint_response/JR1-FULL-CONDITIONAL-NORM.md`; inherited APO20 occupation and the source papers' entire proofs were not re-audited.

## Verdict

No mathematical blocker found in JR1's conditional all-source convergence theorem on 4<=|A|,|B|<=5. One terminology correction was sent to the author: the exponential chart followed by zero extension is an **isometric embedding into L2(R3), unitary onto the subspace supported in the chart ball**, rather than a unitary map onto all of L2(R3). This does not alter singular values other than adding zeros, nor the norm/HS convergence argument.

## Independent checks performed

1. Recomputed both exact marginals from the joint density. Dividing the joint density by sqrt(p_U p_V) cancels the common Z and gives exactly equation (4). Neither marginal denominator is omitted. Thus the conditional kernel under review is the actual operator on the actual probability spaces.
2. Recomputed the exponent of the squared half-density kernel. Substitution of 2(1-u dot F(v))=|u-F(v)|^2 gives both negative square terms in equation (5), including their factors 1/2. With |A+v|,|B+u|>=3, it follows that Psi<=-3r^2/2.
3. Verified the normalization-map derivative bound on the entire convex unit ball. Both maps have Lipschitz constant 1/3 and their composition has constant 1/9 on the complete sphere. The fixed point is unique. Coordinate maximization at a global action maximizer forces that same fixed point.
4. Checked the product-space triangle inequality d<=r+d/3, hence r>=2d/3 and Psi<=-2d^2/3. This controls the full sphere, including antipodal and rare regions; it is stronger than weak or Hellinger convergence of the joint probability.
5. Verified the S3 probability-Haar chart Jacobian beta^(-3/2)/(2 pi^2) times sinc^2. The squared rescaled-kernel Jacobian supplies beta^(-3), cancelling the beta^3 prefactor from the reciprocal Bessel factors. Together with chord length >=2 chart_radius/pi, this yields the Gaussian majorant exponent 8/(3 pi^2), with uniform constants because all staple magnitudes lie in [3,6].
6. Recomputed the tangent quadratic precision Q with diagonal blocks alpha I and gamma I and mixed block -E^T F. Since alpha,gamma>=3 and ||E^T F||<=1, Q>=2I. The local expansion and the global majorant justify convergence of the actual half-density kernel in HS norm, including all high modes.
7. Checked uniformity over the compact parameter set. Quaternionic left multiplication gives continuous orthonormal tangent frames; alternatively frame changes are unitary and do not affect singular values. The common majorant and a compactness subsequence argument supply the claimed uniform HS convergence.
8. Checked that the leading singular value remains one, with actual square-root marginal vectors. Operator-norm convergence consequently controls the second singular value even when rare sources could be normalized to unit L2 norm.
9. Independently diagonalized the Gaussian precision by the SVD of M=E^T F. Its correlations are m_j/sqrt(alpha gamma). Two tangent hyperplanes in R4 share a two-dimensional subspace, so ||M||=1. Products of Gaussian Hermite correlations give largest nonconstant singular value 1/sqrt(alpha gamma). The listed flat, opposed-five-staple and opposed-four-staple limits 1/6, 1/4 and 1/3 follow.

## Limits of the audit and conclusion

The theorem remains a conditional two-link maximal-correlation statement. It does not contract the retained boundary sigma algebra, supply the physical transfer gap, establish source-weighted occupation, or prove a uniform Yang–Mills mass gap. Combining it with the inherited source-free occupation statement is a logically separate step with that statement's hypotheses. Within the stated scope, the denominator-weighted global coercivity is sufficient to close the usual rare-mode gap in a local Laplace argument.

