# TD5 — intrinsic SO(3) displacement and the center-lift audit

Status: **PROVED-DRAFT** under the explicit actual joint-tail input below. This is a metric extension of the inherited ETD11 R10 cohomology witness, not a claim to rediscover its adaptive-support obstruction. New scope: arbitrary diffuse changes, arbitrary independent SU(2) lifts, and arbitrary endpoint site-gauge alignment.

## 1. Intrinsic comparison

For U,V define

    C_proj(U,V)=inf_{site gauges g,h} Σ_e
      min{d((g·U)_e,(h·V)_e), d((g·U)_e,−(h·V)_e)}².

The metric is the quotient of the unit S3 metric by ±1, so it is half the usual SO(3) rotation-angle metric. C_proj is a genuine pseudometric-squared cost on site-gauge orbits of SO(3) link fields. It forgets every individual center lift. Site gauge groups are compact; the finite-dimensional minimum exists. No differentiability of the minimizer or optimized map is used.

Changing a link lift V_e→(−1)^{λ_e}V_e must also change its central background cochain η_V→η_V(−1)^{δλ}. This preserves every corrected Wilson plaquette and leaves the magnetic cohomology class unchanged. The remaining difference α between the two corrected background cochains is closed, with nonzero target h23 when the endpoint target labels differ. We do not silently identify target classes.

## 2. A deterministic metric/cohomology lemma

Set θ0=π/4, δ0=1−cos θ0, γ=(π−2θ0)/4=π/8. Let B(U) be the set of original faces with corrected angle at least θ0. Define the bad-surface event

    E4(U): some connected closed dual cellular Z2 2-cycle C with nonzero
           target 23 component has |C∩B(U)|≥|C|/4.

Here a closed dual cellular Z2 2-cycle may have branching or nonmanifold support; a manifold-only interpretation is not intended. Connectivity is through shared dual edges.

If the endpoint target bits differ and neither endpoint lies in E4, then

    C_proj(U,V) ≥ γ² M/12 = π² M/768,  M=N0 N1.              (TD5.1)

Proof. Fix arbitrary endpoint site gauges and the individually minimizing edge lifts. Let L be the links whose resulting S3 separation is at least γ. Their incident faces have cardinality at most 6|L|. For a face p with α_p=1 and outside B(U)∪B(V), the endpoint bare plaquette holonomies are within θ0 of opposite central points. Their distance exceeds π−2θ0. If all four boundary links lie outside L, telescoping bounds that distance by 4γ, a contradiction. Thus

    supp α ⊂ star(L) ∪ B(U) ∪ B(V).

Dual connected components of α are individually closed: all faces meeting a fixed dual edge lie in one component, and their total incidence is even. At least one component C has nonzero target h23. Its projection onto the dual 01 torus has odd degree, so each of the N0 N1 target dual faces has an odd number of preimage faces of that orientation. Hence A=|C|≥M.

If the comparison cost were <γ²M/12, then |L|<M/12 and |star(L)|<M/2≤A/2. More than A/2 faces of C would belong to B(U)∪B(V), forcing at least A/4 to belong to one endpoint bad set. That endpoint lies in E4, contradiction. This is uniform over gauges and lifts, so taking their minimum proves (TD5.1). ∎

This proof uses the target systole M, rather than the minimum over all six homology directions. It remains valid if other twist bits also change, provided the target difference is nonzero and each background remains a closed cocycle.

## 3. An independently supplied actual exceptional probability

Assume the original joint corrected-face tail

    μ(F⊂B)≤p^{|F|}                                         (T)

for every specified set F of distinct original faces. In the restricted R2 regime of TD4 this holds with

    p=min{1, exp[(L−tβδ0)/K]},  K=1536, t=1/32.

No independence is assumed. The dual-plaquette adjacency graph has degree at most 20: four edges per plaquette, at most five other incident plaquettes per edge. A rooted connected A-face set has at most 400^(A−1) choices, by selecting a deterministic rooted spanning tree and encoding its depth-first walk of length 2(A−1). This deliberately conservative count avoids importing the older numerical contour constant.

For a specified surface, union over its subsets of at least A/4 bad faces and use (T): probability ≤2^A p^(A/4). There are 6V possible roots. Therefore, if q=800 p^(1/4)<1,

    μ(E4)≤ ε4:=min{1, (6V/400) q^M/(1−q)}.                 (TD5.2)

If q≥1 use ε4=1. The original law is the source-free uniform-coordinate-prior, dyadic isotropic law of R2. The estimate is not an audit or unqualified extension of every historical ETD11 tail statement.

Every accepted target-reversing Γ with both marginals ≤μ and mass a consequently satisfies

    ∫ C_proj dΓ ≥ (π²M/768) (a−2ε4)_+.                    (TD5.3)

Indeed both endpoints avoid E4 on Γ-mass at least a−2ε4. Under logarithmic-coupling physical refinement, the leading decay in ε4 is exp[−tδ0 βM/(4K)+O(M+log V)], and ε4→0. The constants are conservative but explicit.

For a source ρ=wμ, either a pointwise density price w≤R gives ρ(E4)≤R ε4, or a finite entropy H gives

    ρ(E4)≤min{1,(H+log2)/log(1/ε4)}

when 0<ε4<1. The latter follows from binary relative entropy, H≥ρ(E4)log(1/ε4)−log2. Replace ε4 by the paid source bound in (TD5.3). The common source/class protocol remains as in TD4.

## 4. What the audit does and does not establish

The area-order floor now survives all center-lift and site-gauge coordinates, so it is not raw-gauge mismatch. It concerns motion in the full fine SO(3) link record, which is known to retain magnetic class information. It does not show non-Abelian confinement or a physical gap. The canonical annular logarithm of TD3 has NOT been proved uniform over these independently movable center representatives; only the explicit area floor is promoted to this intrinsic quotient.

Primary mechanisms actually read: Alexandru–Haymaker hep-lat/0108004v1 §2 describes the link-lift/coboundary bookkeeping; its printed partition expression is not imported as a complete all-twist constraint theorem. Dennis–Kitaev–Landahl–Preskill quant-ph/0110143v1 §V, especially equations (54)–(56), gives the topological-witness plus counting mechanism. The four-dimensional target projection, metric threshold and conservative graph count above are proved here, using R2's actual correlated tail rather than their independent-noise model.
