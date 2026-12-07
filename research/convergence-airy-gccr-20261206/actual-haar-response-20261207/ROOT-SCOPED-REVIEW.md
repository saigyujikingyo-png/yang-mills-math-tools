# Root integration and scoped cross-agent review

Date2026-12-07. Three same-session cross-agent reviews and root proof/code inspection; no external expert, Fable, Neon, other laboratory model or Lean kernel review is represented.

## Review matrix

| Author stream | Cold reviewer / evidence | Decision and scope |
| --- | --- | --- |
| AM2–AM3 | actual_source_moments; [review](moments/AM3-COLD-REVIEW.md), independent AM output replay | PASS for original finite Wilson graph, specified invariant source and positive neutral sum. Not physical RG. |
| OM1–OM3 | actual_strip_extension; [review](strip/OM-SCOPED-REVIEW.md) | PASS for original finite open/eleven-face conditionals and common-label Dirichlet product. Root separately reran all four OM outputs. |
| R10 | actual_star_marks; [review](haar/R10-SCOPED-REVIEW.md), two separate byte-identical replays | PASS after constant-m and exactly-one-shared-plaquette clarifications; helper positivity/tail assertions added. |
| SE1–SE3 | root, proofs and complete scripts | PASS for exact strip certificate, reference-envelope obstruction and stated anisotropic frozen-boundary counterexample. |

All seven checker programs / ten output jobs were copied to disposable directories and replayed independently by root: [REPLAY.json](REPLAY.json). Those replays add zero cycles. Finite exhaustive checks corroborate the displayed identities; general graph statements rely on their analytical proofs, not extrapolation from a few boxes.

## Root analytical checks

### AM3 and its distinction from AM2

The sharp half-log Haar ratio follows from monotonicity and convexity of the radial log moment-generating function. At fixed staple radius, the angular maximum is aligned; the aligned contrast is increasing up to the actual five-staple radius5beta. Each even-even winding stack then has A independent bounded contributions. One selected link per face and one marked face per star are distinct incidence requirements; both are proved and checked, including distinct period-two parallel bonds.

The root checked that geometric means remain in W0 and the common outer law is W0 product(2cosh h). Relocation uses retained links, exactly the premise excluded in AM2's private-only collapse. Source invariance and identical nonnegative temporal weights are necessary. The n^4 asymptotic follows from log tanh x=-2e^-2x+O(e^-4x); it is a degeneration of this sufficient bound only.

### OM / R10 source and score

The eleven-face count is6+6−1 and the V-only source is exp(5beta v0). It stays fixed along the local sign interpolation. The root confirms R10's conditional Jensen direction: subtracting a conditionally centered private control leaves E[S|Y] unchanged, whereas regressing onto observed functions bounds projected information from below. Configuration-dependent m would invalidate the upper bound; the corrected draft prohibits it. A deterministic t-dependent choice remains allowed.

The original-generator control need not be centered under the polynomial surrogate. The inequality p_actual<=kappa^-1 p_J applied to its nonnegative residual square is sufficient. In the eleven-face formula, the derivative used to insert u dot v holds external=5beta fixed; it is not the total derivative along the parameter beta. Full-path density ratios and changing-control terms are included; three sample times alone would not certify a length.

The author cold review predates the addition of explicit beta/external/k positivity and tail-domain assertions to the environment helper. These assertions do not alter the certified input values or output. Root's final byte-identical replay uses the final script SHA recorded in REPLAY.json. The review is not silently represented as having inspected a different final SHA.

### SE1 integer matrix enclosure

The2×4 transverse transfer has256 states. Entries are bounded by2^27 so an unscaled nonnegative dot product is at most256(2^27)^2=2^62<2^63. Floors/ceilings and a common rescaling keep lower/upper matrix products enclosing the exact result. The same scaling is used across both temporal labels before ratios are formed. The final rational powers and threshold comparisons are exact integers; displayed decimals are not the acceptance criterion. Three direct rational regression cases are enclosed.

### SE2 all-homology deletion

Every connected component of a closed dual plaquette chain remains closed under the chosen incidence adjacency. Delete **all** components of nonzero homology. The remaining chain belongs to the zero sector, and recording the deleted set gives an injective encoding. This avoids assuming that removal of one arbitrarily selected interface produces the denominator sector. Summing positive polymer weights gives exp(S*)−1; the degree12, rooted-tree48 and nontrivial area lower bounds produce the stated S*. Positivity and the sector decomposition give the lower bound for r_I, not for Wilson b.

### SE3 finite pinning and neutral projection

The matrices Ci,Cj are actual SU2 conjugation transports. On the period-two2×2 cross-section, I±Ci retains the distinct parallel bonds. The map Q swaps coordinates0↔2 and1↔3 **on each quaternion**, preserves Haar and longitudinal dot products, and interchanges the two temporal-label transverse forms. It is not a permutation of lattice sites. Thus the neutral terms are equal before the counterexample ratio is taken.

The transverse defect satisfies8−H>=sum(1−u0²), yielding the bad-event estimate with four independent S3 caps and the explicit normalization lower bound. On the good event the four spins are near one common sign direction, with equal sign probabilities by global inversion. The finite longitudinal error and bad-event union bound then enclose P and W and yield the ratio>.93208.

For the hypothetical quarter-coupling reference, the long-step kernel has couplingJ/4 over four spins. Pairing a state with its global sign flip gives odd/even contrast <=tanh J pointwise. Its product over four longitudinal steps, and a positive sum of the two temporal labels, is <=tanh(J)^4=.1296. This establishes the stated contradiction. It does not prove that the constructed anisotropic frozen boundary is typical under the original isotropic thermal law.

The eigenvalues1,2,3 each of multiplicity4 are those of the normal **quadratic form**; the Hessian is twice that matrix. The draft makes this distinction.

## Promotion decision

The finite mathematical claims may be indexed as REVIEWED with the above same-team scope, their arithmetic acceptances as EXACT-FINITE-CERTIFICATE, and their new proofs as PROVED-DRAFT. No physical gate is promoted. No production MC, new Lean build, external source-package revalidation or private-model invocation occurred. Source reopens, code replay and this integration count as zero new ETD cycles.

## Concurrent ETD14 review added before publication

Three further same-team analytical reviews inspect the incoming R1–R6 proof text, separately from the three reviews of this packet's own work. [CMH](haar/ETD14-CMH-REVIEW.md), [decoder](strip/ETD14-ELIM-REVIEW.md) and [bare observation](moments/ETD14-BARE-REVIEW.md) scopes and corrections are combined in [CONCURRENT-ETD14-INTEGRATION.md](CONCURRENT-ETD14-INTEGRATION.md). The decoder needs all64 classes and the stated zero-trace convention. The unrestricted hidden-R/source affinity implication is refuted by a positive binary countercontrol and repaired by source restrictions/conditional reference retention. No incoming ZIP/script replay is claimed.

The CMH reviewer independently checked the immediate R10-JOINT mean/information inequality and its integrated Minkowski bound; this consequence, and all incoming review work, add zero new cycles. The incoming marked-scalar/renormalized-collective primary gate remains OPEN and is preserved in the live state.
