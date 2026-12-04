# Conditional matrix price — fuse face-fibre labels, STAR, and Net-step

This is a conditional variational tool (standard conditional Gram / inverse-cost duality), not a new Wilson gap. Inputs: [net-time PRICE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cd7ef2164a38262058fd1603d562dbc63474b4f2/research/net-time-2026-12-03/math_tools/handoffs/2026-12-03/net-time/PRICE.md), [prior BINNING](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/26bf8c5d833ce8783c861a80f3457c8ab7ff13fb/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/followup-2352/BINNING.md).

Let S be a finite row of full scores sharing one local central label σ-field H, invariant along each corresponding tangent vector and measurable outside each active update through the allowed old information. Local support stays finite. Let W be the same central physical target row, Y=E[S|X0], and

    K(H)=E[Y^*Y|H], G(H)=E[S^*S|H], M(H)=E[Y^*W|H]=E[S^*W|H].

These are conditional matrices (K≤G). For any bounded H-measurable coefficient matrix X(H), weighted score S X(H) preserves the net-time hypotheses. By stationarity |z^* G1 z|≤z^* G0 z for any fixed joint weighted columns, so the net-time bound on the weighted central image at coarse step b gives cost at most

    E[X^* C_b(H) X],
    C_b(H)=(1−1/(2b))K(H)+(3/(2b))G(H).

This uses J≤3G0/2−K/2 and includes the 1/b cost saving; it is stronger than paying full G(H) in every static bin when K≪G and b large. It does not claim the discarded adjacent-time cross terms vanish; they are bounded, and direct measured signed G1 can improve the result.

The exact variational lower bound is

    W^*(I−P^b)W ≥ E[M(H)^* C_b(H)^† M(H)].

Proof: apply the inverse-cost duality for the weighted score column, or its bilinear Cauchy inequality, to obtain W^*D_bW≥ E[M^*X+X^*M−X^*C_b X] for each X. Pointwise choose X=C_b^†M. Since C_b≥K, the conditional joint Gram of (Y,W) implies range(M)⊆range(K)⊆range(C_b), and M^*C_b^†M≤E[W^*W|H]. Regularize C_b+εI and truncate X to bounded functions, then take the scalar quadratic forms to the limit, so no unproved integrability of the optimal coefficients is required. In finite bins with positive probability this is simply a sum over exact matrix Schur complements. All cross terms between trial rows within each bin remain.

For a finite partition use conditional means or use unnormalized K_C,G_C,M_C (all multiplied by p_C), not a mixture of both conventions:

    L_b^bin = Σ_C M_C^*[(1−1/(2b))K_C+(3/(2b))G_C]^† M_C.

Refinement cannot decrease the certificate (variational space enlarges). Exact continuous conditional price is the supremum over bounded weights. If only 1D scores, optimal weight proportional to m(H)/c_b(H), rather than hand-chosen sign or 1/(det+ε). Conditional labels can distinguish cancellation from real invisibility. On the true Markov time vacuum K_C can be read via two independent opposite arms given central slice; for half-scores with conditional mean Y, K_C=E[1_C(S^-)^*S^+]. Full same-frame S gives G_C. Measure M using legal one-sided reflection/conditional pairing, NOT full score times raw future v_j (zero). A finite heat circle needs its actual dual-slice conditional representation and heat-to-vacuum error, not automatic substitution.

## Boundaries
- This is a single common local bundle/label price. Independently optimal weights for multiple overlapping spatial bundles cannot have their energy gains added without controlling joint cost cross terms. One can put a finite joint bundle under one legal local label and retain full matrices; for volume-wide sums use existing STAR conflict bounds or exact cross-price.
- To certify numerical data, choose bounded X in independent training and validate the whole quadratic variational lower bound with simultaneous intervals; do not feed a noisy inverse as if exact. Optimize in the target Gram support with W^*W, not the old raw wave norm.
- If actual M(H)=0 a.e., no label refinement can produce response from this bundle. Need other tangent directions (MULTI-FIBRE.md) or physical source matching. If M is nonzero but price remains small in late states, do not confuse rank with a uniform gap.
- Two independent fair signs h,Y with S=Y, W=hY, labels h, produce unweighted zero and weighted nonzero. For a time-independent-iid-in-time example with Y,S centered and conditional cost K=1,G=100,M=1, b=100, this conservative priced certificate is 1/2.495≈0.4008 versus 1/100 using full-score static cost. An iid time transfer kills centered states, so both consistent with unit actual loss. Numbers illustrate cost saving, not Wilson measurements.
