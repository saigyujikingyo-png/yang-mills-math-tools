# Independent review of the root CM01 certificate-rarity proof

Reviewer: wire-screening subagent. Reviewed after completing WS1–WS3, not counted as a fourth WS cycle. File reviewed: `../etd10-common-measure-work/CM01-ACTUAL-ALIGNMENT-RARITY.md`, project date 2026-12-06.

## Verdict

**Pass as a finite original-Wilson probability bound for the specified tree/axis alignment certificate.** No fatal gap found in CM-A through CM10 or the displayed refinement estimate. The scope exclusions in the root draft are essential: this is not an upper bound on the probability of true contraction, and it applies to a free/internal slice of the restored actual positive Wilson mixture.

## Exact scope of the positive-mixture restoration

The reviewed probability law is the actual positive even Wilson path law, or its bridge with fixed endpoint slices. Each slab's center-projector average is restored as a **positive mixture over twist bits and private links**. Conditional on those bits and all other links, the remaining free link has the original signed-plaquette Wilson law. The uniform one-link ceiling then survives marginalization and disintegration with the unchanged positive mixture weights.

The conclusion applies **only to free/internal slices**. Fixed endpoint slices are excluded: after their values are prescribed their conditional law is a point mass, so the density-ceiling and Haar-volume argument cannot be applied to them. A periodic even path has no prescribed endpoint slice. General source tilts, blocked effective actions, or signed projector mixtures require an additional actual-law comparison and are outside this review's approval.

## Independent checks

1. **Conditional law:** all periods at least two ensure every oriented plaquette contains four distinct physical positive-link variables. A free link occurs in six plaquettes, so its conditional quaternion field has length at most $6\beta$. Twist signs only reverse staple directions. The same fact was independently derived in WS2, before reading CM01.

2. **Even projector mixture:** ETD07 GF3 represents each $K_+$ using a positive average over local center bits and restored private links. Holding these bits and all other links fixed yields the original signed-plaquette Wilson density. The density ceiling is uniform in these values, so forgetting bits/private links preserves the ceiling. It would not survive an arbitrary additional source tilt without a new bound; CM01 explicitly excludes that use.

3. **Density ceiling:** normalized S3 cap measure is $2\int_0^\theta\sin^2t\,dt/\pi$; the elementary bound by $\theta^3/(6\pi)$ is valid for $0\le\theta\le1$. On the cap the exponential cost is at most $e^{-1/2}$. The rounding $6\pi\sqrt e<32$ is safe. Thus $32(1+6\beta)^{3/2}$ is an upper density bound, even though deliberately coarse.

4. **Several chords:** the density of a link conditional on only a subset of the others is a conditional mixture of its full one-link density. It therefore obeys the same ceiling. Iterated disintegration then gives the product density ceiling without asserting conditional independence of chords. Conditioning tree links first is legal.

5. **Gauge and Haar reference:** for a fixed tree and its fixed link values, every chord gauge transform is a fixed left/right Haar translation. Product Haar of the chord reference is preserved. Averaging over the actual tree-link values occurs only after the uniform conditional estimate; no tree gauge turns the interacting law into Haar.

6. **Tube volume:** for either sign, $d_e^2$ is projection onto a fixed real two-plane of a Haar S3 point, hence uniform on $[0,1]$. The reference-product simplex integral is $2^K L^{2K}/(2K)!$. This is equality for $L\le1$, and an upper bound for arbitrary $L$ by domain enlargement.

7. **Adaptive axis:** each $d_e(n)$ is one-Lipschitz in chordal distance. An axis net of radius $L/K$ incurs a factor no larger than $\lceil16K^2/L^2\rceil$, with radius restricted to at most one. The cap-packing calculation uses the exact sphere cap area $\pi r^2$. Replacing $L$ by $2L$ in the simplex accounts correctly for the factor $8^K$.

8. **Adaptive tree:** a rooted spanning tree is encoded by one parent port for each non-root vertex. Degree at most six gives $6^{V-1}$. Period-two parallel edges are distinct ports. Restricting trees to avoid target wraps can only decrease this union count; adaptive choice is covered by the finite union.

9. **Independent rational CM10 replay:** computed with `fractions.Fraction`, not the root executable: $\lceil16\cdot257^2/(11/46)^2\rceil=18480620$, and the displayed rational bound lies strictly between $10^{-316}$ and $10^{-315}$. In particular it is below $10^{-300}$. The input replacements $L>\operatorname{atanh}(1/2)/(23/10)$ and $\sqrt{74/5}<77/20$ go in the correct directions.

10. **Refinement:** with $L=h/\beta$, the density factor costs $+(3/2)K\log\beta$, the tube radius contributes $-2K\log\beta$, the factorial contributes $-2K\log K+O(K)$, and the tree count only adds $O(K)$. The net contributes logarithmic terms. This matches CM11.

## Suggested editorial precision

Keep the phrase “probability of this sufficient certificate” next to every numerical rarity claim. The actual kernel may contract without satisfying the certificate. Preserve the free/internal slice restriction and original positive Wilson mixture condition when citing CM9. None of these are requested mathematical changes; they are already present in the reviewed draft.

The reviewer did not rerun the complete upstream ETD07 source proof. Its explicit GF1/GF2/GF3 definitions and actual-mixture identities were read and matched to the CM01 use. The review validates this conditional derivation, not a four-dimensional mass-gap conclusion.
