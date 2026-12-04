# Multi-direction fibre construction — from one tangent to several independent tangents

Frozen inputs: [face-fibre FIBRE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3ac1cbca87e090a8d636a2f5831f2f712ff0bc32/research/face-fibre-2026-12-03/math_tools/handoffs/2026-12-03/face-fibre/FIBRE.md), [STAR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1e59238356907f24bf07adcb818929eeb8799218/research/trace-star-2026-12-03/math_tools/handoffs/2026-12-03/trace-star/STAR.md). This is a new local algebraic construction in this handoff, not an asserted first-in-literature result. Motivation: ISP Reach/Split, RH independent rank/coverage, Laughlin relative positive comparison. Does not establish propagation response or a physical mass gap.

## 1. Exact local rank experiment

On a spatial torus of each side at least 8, release mn parallel positive z-links at (i,j,0), 0≤i<m,0≤j<n. Their real dimension is d=3mn. Retain all basic magnetic plaquette half-traces and all other spacetime links as old information. Exactly k=(m+1)n+m(n+1)=2mn+m+n plaquettes (xz or yz) meet released links. Thus the maximal-constraint-rank regular fibre has dimension mn−m−n.

Use positive-x six-edge rectangles with path (+x,+x,+z,−x,−x,−z), at starts (i,j,0). The following exact rank witnesses were computed at a single explicitly generated rational unit quaternion field, with right-invariant tangent coordinates q exp(t e_j). Row order: xz first then yz, x then y, append rectangle rows in the listed order. Column order: active x then y then imaginary quaternion coordinate. Determinant residues in two prime fields:

| patch | old constraints / dimension | tangent dimension | rectangle starts (x,y) | det mod 1000003 / 1000033 |
|---|---:|---:|---|---:|
| 2×3 | 17/18 | 1 | (-2,0) | 598181 / 611314 |
| 3×3 | 24/27 | 3 | (-2,0),(-2,1),(-1,0) | 4511 / 502538 |
| 3×4 | 31/36 | 5 | (-2,0),(-2,1),(-2,2),(-1,0),(-1,1) | 727271 / 107418 |
| 4×4 | 40/48 | 8 | (-2,0),(-2,1),(-2,2),(-1,0),(-1,1),(-1,2),(0,0),(0,1) | 212257 / 952637 |

All coordinates use the original torus convention. Assign q=(1-|r|²,2r)/(1+|r|²) for integer triples r chosen by the deterministic 32-bit recurrence in fibre_rank.py, so these are rational SU(2) points, not arbitrary finite-field group elements. Denominators ≤1201 are invertible in both primes. Nonzero modular determinant proves nonzero rational determinant. Hence full old row rank and independent rectangle restrictions to the nullspace at this point. A real-analytic nonzero determinant is nonzero almost everywhere on the connected finite product of SU(2)'s; under every finite β Wilson local condition law, which is strictly positive relative to Haar, the local full-rank claim holds almost everywhere. Local support embeds in larger tori with sides ≥8; assign the same local field, so rank is not a volume artifact. This is not a pointwise bound on the smallest singular value.

## 2. Exact tangent projection without inverting an almost-singular matrix

Write D for the k×d gradient matrix of the old face values in orthonormal tangent frames, G=DD^*, and define

    A = det(G) I_d − D^* adj(G) D.
    Q_ε = A/(det(G)+ε), ε>0.

For full row rank, A=det(G)Π_ker(D); on deficient rank A=0, because adj(G) vanishes or has image in ker D^*. Therefore Q_ε is smooth, positive, norm ≤1 and DQ_ε=0 everywhere. It converges to the true orthogonal nullspace projection at every regular point as ε↓0. This generalizes the 1D fibre cofactor a a^*/(s+ε) already used upstream (not a novelty in the 1D case). It permits 3,5,8 directions without selecting arbitrary nullvector signs or breaking gauge covariance. Gauge actions preserve the product metric, old face functions are invariant, so this projector transforms covariantly. Derivative costs may grow as ε↓0; ε fixed for each certificate and all score cost measured/charged.

For each selected rectangle R_j take field a_j=Q_ε ∇R_j on the released links, and complete original Wilson score S_j=−ρ^{-1}div_Haar(ρ a_j). Spatial force along a_j is zero; complete divergence and both adjacent temporal forces must be retained. For each old measurable variable H, E[S_j|old]=0 by integration by parts against old face functions and external variables, followed by density/conditional expectation. For central smooth f, E[S_j^* f]=E[<a_j,∇f>].

Let R be the selected row of rectangle functions. Then H=E[S^*R]=E[(∇R)^*Q_ε ∇R] is PSD and strictly positive definite: the local rank witness gives full rank in an open neighborhood and the original Wilson density is positive. This provides an expected full joint-face conditional variance bound

    E[(R−E[R|old])^*(R−E[R|old])] ≥ H^* C^† H,
    C=E[S^*S].

The inequality follows from the joint Gram PSD and score orthogonality. For fixed ε,β, the lower bound can be made volume-independent: H≥e^(−12βs) H_Haar where s is the finite number of central support links in D and R (use conditional Haar density comparison; no time variables required for H); H_Haar>0 by the same open-set argument. C is uniformly bounded above because fields, derivatives, finite staples are bounded on compact local support. Explicit numerical lower eigenvalue not yet computed. This is an expected covariance statement for the fixed finite rectangle family, not uniform conditional covariance for each old label.

In true time vacuum each S has conditional mean zero given other times and support on adjacent time layers. Provided the original net-time conditions hold, its central image Y=E[S|X0] obeys the same coarse inverse price; hence for R itself

    R^*(I−P^b)R ≥ H^* [K+J/b]^† H

as a quadratic form of the rectangle coefficient vector, where K=Y^*Y, J=(G0−G1−G1^*−K)/2 (G0 here means the complete score Gram, not DD^*). This is a fixed local trial-family energy lower bound, not a normalized bound for all physical states or their propagated images. It cannot transfer H to an unrelated W=P^jv.

## 3. Zero-momentum symmetry filter

For equal periodic spatial sides and isotropic state, use translation sums R_ij=|Λ|^(-1/2) Σ_x Tr(rectangle long i, short j at x), i≠j. Sign flips of axes preserve the sum because reversed loops have the same real trace. Permutations of axes act on the six ordered pairs as the regular representation of S3. It contains the trivial and sign representations and two copies of the 2D standard representation (cubic diagonal shear E_g).

For s∈R³, Σs_i=0, form

    F_+(s)=Σ_(i≠j)(s_i+s_j)R_ij,
    F_−(s)=Σ_(i≠j)(s_i−s_j)R_ij.

The coefficient-space norms squared are 2||s||² and 6||s||², with zero mutual coefficient inner product; each copy is equivariant. For s=(1,−1,0) both transform in the symmetry of B_xz−B_yz. By STAR (4) (upstream fixed finite β, sides≥8, distinct simple loops), the six-ring net conditional variance / central score capture lower bound applies to their linear combinations, with coefficient norm independent of volume under the stated 1/√|Λ| normalization. Thus these are two symmetry-eligible, statically nondegenerate rectangle families, unlike a fully symmetric cube sum. Keep both copies' actual dynamic cross Gram. The minus copy may cancel leading continuum field terms (same area but exchanged long/short direction), so its physical normalization/response must be examined; do not presume it couples to the Ward source. The rank witness in §1 is a separate local result, not a proof of the global Ward response.

## 4. Recommended acceptance experiment

Start with 3×3 rather than 4×4: 3 independent tangent directions, 24 face gradients. Use the same target v and physical normalization as Codex; compute all cross response rows for projected positive/negative rectangle copies. Test conditioning by local face labels using ADAPTIVE-PRICE.md, with frozen training and independent verification. Report whether failure is geometric rank, symmetry, conditional cancellation, measurement precision, or inverse cost. Do not expand the block solely to increase raw rank. Actual propagation response at production couplings and all scales remains open. No new Wilson chains were run here.
