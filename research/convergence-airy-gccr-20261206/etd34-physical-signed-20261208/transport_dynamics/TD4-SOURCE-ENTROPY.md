# TD4 — one actual source-entropy budget preserves annular motion

Status: **PROVED-DRAFT** in the explicit restricted ETD30B R2 scope. Original source-free isotropic four-dimensional Wilson baseline μ: periods powers of two at least four; uniform prior on a coordinate subgroup of twists; untwisted sector included. For a nonzero target-flipping coupling, h23 must be an active bit of that coordinate subgroup; otherwise the theorem is vacuous. Take its proved constants

    K=1536, t=1/32, L=log M_(β,V),
    E_μ exp[(tβ/K) Σ_{p∈F}δ_p] ≤ exp[L |F|/K]                (M)

for every set F of distinct original faces. The constant L is bounded on the stated R2 refinement regime but is numerically large. No older stronger RP constants are substituted.

Let ρ=w μ be an actual normalized source law, w=|h|²/E_μ|h|², with finite nonzero denominator and H=D(ρ||μ)<∞. For the physical source application h is the same function of original links/other labels in both target classes. The result also makes sense for any probability tilt, but that mathematical extension does not admit target-label sources into a prescribed physical source space.

For each original rectangle of A faces, Gibbs' variational inequality applied to (M) gives

    E_ρ Σ_D δ_p ≤ [K H+A L]/(tβ).                            (TD4.1)

Proof: for X=(tβ/K)Σ_Dδ, positivity of D(ρ||e^X μ/E_μe^X) implies E_ρX≤H+log E_μe^X. There is one H for the entire patch, not a separate copy for every face. All original interactions and source/class normalizers remain in ρ.

The rectangle inequality in TD3 now yields

    E_ρ θ_D² ≤ (π²/2) A [K H+A L]/(tβ).                     (TD4.2)

For any target-reversing accepted subcoupling Γ with both marginals ≤ρ and mass a, the same disjoint-loop argument therefore proves

    ∫ C_geo dΓ ≥ π² M Σ_{r=0}^R
       [sqrt(a)−sqrt( 2 A_r(KH+A_rL)/(tβ) )]_+²/l_r.        (TD4.3)

In particular, if

    A_R(KH+A_R L) ≤ a tβ/8,                                (TD4.4)

then the logarithmic bound (TD3.3) holds unchanged. A convenient sufficient choice is

    A_R ≤ min{ a tβ/(16 K H), sqrt(a tβ/(16L)) },            (TD4.5)

where a zero denominator is interpreted as +∞. Period fitting is still required.

If a≥a0>0, L is uniformly bounded, and H=o(sqrt β), then R can remain a sufficiently small fixed multiple of β^(1/4). Thus the actual source-weighted motion cost remains at least c M log β. Using a separate one-face entropy price would instead give the avoidable radius loss [β/(1+H)]^(1/4).

## A concrete admitted source class

APO20 SP5 already proves, for the complete unpinned gauge-invariant Wilson law and a fixed finite scalar source span with graph chords C and quaternion degree bounds L_e,

    w≤R_C=Π_{e∈C} [d_(L_e)/c_(L_e)] (1+6β)^(2L_e).

Consequently

    H≤log R_C
      =Σ_{e∈C}log[d_(L_e)/c_(L_e)]+2Σ_{e∈C}L_e log(1+6β).

For a fixed number of independent source cycles of fixed degree, this is O(log β), even if the loop perimeter grows. It satisfies TD4.4 with R comparable to β^(1/4). This pays the source extension for that concrete actual source family; the source may meet every deformation link because we are not differentiating it or dropping it from a conditional kernel.

For growing cycle rank/degree, (TD4.5) states the exact remaining budget. No dense physical neutral/electric source coverage, nonlinear message-space bound, or arbitrary raw-pinned source estimate is inferred from SP5. Nor does an entropy budget on sources prove a center-sensitive phase reserve.

Primary source mechanism: Atar–Chowdhary–Dupuis, arXiv:1310.6391v1, equation (1.1), and its finite entropy/exponential-integral duality. The displayed proof is self-contained. No Rényi-rate theorem, reference-independent product model, or unproved original-Wilson input is imported.
