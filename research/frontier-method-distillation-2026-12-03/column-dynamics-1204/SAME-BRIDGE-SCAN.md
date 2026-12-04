# COL-07 — Same-bridge color scan: relative numerical certificate without assuming sampler invariance

2026-12-04. Directly joins [COL-04](COLOR-TUBE.md) and [COL-06](COLUMN-INTEGRATION.md) to the newly released [same-bridge](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1b1687ba1865c6ad342e87192634b3ed10502d40/research/same-bridge-2026-12-04/math_tools/handoffs/2026-12-04/same-bridge/README.md) (03:46:27 UTC). The upstream work gives finite-box same-source complete time-bridge relative variance estimates: ordinary time vacuum .8697286 / .9999999999999, original 288-layer two-wall circle .6654663 / .99799998 at s=64 for the 4³/6³ two-time tables. All use the old heat trace/source Gram working event, nominal failure .045264, not a new certified uniform physical response; independent spatial event .037575. This note does not independently rerun those data. Use the fixed same source and full Gram.

## 1. Exact target scan and the actual physical price

Take the full finite time tube and its outside information U, Q_*=E[.|U] on the true path. Q_c=E[.|F_c] fixes U and all variables except one conflict color throughout the chosen tube. For any probability vector p let K=Σ_c p_c Q_c. K is a positive self-adjoint contraction, fixes Q_*, and Q_*K=KQ_*=Q_*; no mixing rate assumed.

On central slice embedding J define T_m=J*(I−K^m)J. For an integer m>=1,
    0≤T_m≤V_*:=J*(I−Q_*)J,
    T_m≤m T_1.
Proof: K^m−Q_*≥0 since K fixes Q_* and is positive on its orthogonal complement; 1−t^m≤m(1−t) on [0,1]. In particular,
    <w,T_(2m)w> = <w,V_*w> − ||(K^m−Q_*)Jw||².
This explicitly tests how much of the actual complete time-bridge innovation is recovered by legal successive color updates; not a hand-selected loop projection.

For the true ordinary finite-space vacuum, COL-04 gives D2≥cβ T_1 with cβ=sech²β. Consequently
    D_b≥ k_(b/2)((cβ/m) T_m) ≥ k_(b/2)(cβ/m) T_m,   b≥2,
where k_r(t)=rt/[1+(r−1)t]. This uses the compressed actual central operator T_m, not an equality between compression of K powers and powers of a compression.

For a specified target family, if V_*≥η A on that same family (A actual mother Gram) and T_m≥γ V_* on it, then D_b≥η γ k_(b/2)(cβ/m) A. If m≤C b cβ, then k_(b/2)(cβ/m)≥1/(1+2C), so the physical loss has a positive lower if η,γ are uniform. For two-adjacent-slice tubes, use COL-05's c_*=max(c_exp,c_poly) instead, with its OWN V_* and scan. Never use the same-bridge ±64 input for the shorter two-slice tube without a new proof.

At fixed β/finite tube, positivity of the real conditional density implies fixed space of K with all p_c>0 is range Q_* (conditional Fubini). Thus T_m increases strongly to V_*. This is a finite-cutoff result, no uniform m. The missing intercolor mixing/collective coverage is now exactly the number of valid whole-color sweeps required to recover a uniform fraction of the complete bridge variance, relative to b cβ (or b c_* on the short tube). A sampler convergence theorem is used only through the proved physical comparison, never substituted for it.

## 2. A nonnegative form for relative numerical validation

Let X be a stationary *full path* drawn from the actual original vacuum law, X^(m) the result of m exact K steps (each picks a color and redraws its whole active tube conditional on exterior). Then
    <w,T_m w> = (1/2) E |w(X0)−w(X0^(m))|².
This uses stationarity and reversibility of the exact K^m. For a row target W retain the full Hermitian difference Gram. If W is a conditional future mean, its difference can be evaluated by two independent original future worlds per endpoint state, preserving the original complete wall labels and exact target; the expectation is the nonnegative square even though an unbiased estimator can be indefinite.

Now suppose each implemented full-window color conditional law has a pointwise relative bound exp(−ε)≤d hatQ_c(x,·)/dQ_c(x,·)≤exp(ε) on its actual free variables, uniformly in all relevant exterior fields. Keep the exact same color probabilities. Start with the same true outer X. The law of the complete approximate m-step trajectory (including chosen colors) is then within exp(±mε) of the exact trajectory law, by multiplying the conditional Radon–Nikodym ratios (no assumption that approximate updates preserve the original Gibbs law). Marginalization to endpoints and integration of the nonnegative squared difference give
    exp(−mε) T_m ≤ hat T_m ≤ exp(mε) T_m
in Loewner form on central targets, where hat T_m denotes the quadratic form measured by the approximate trajectory square. It is NOT asserted to equal I−hatK^m or to be a positive self-adjoint Markov operator in original π. In particular
    T_m ≥ exp(−mε) hat T_m.
This relative budget holds even for extremely small denominators and arbitrary L² targets. It is separate from the error of approximating w itself, finite outer sample coverage, thermal-vacuum transfer and any errors in evaluating conditional future worlds.

For the implementation, use COL-06's full-window positive polynomial law with TRUE tube endpoints (all active time variables sampled, e.g. by sequential conditional integration of one-dimensional messages). Choose K_cut to make the uniform conditional density error ε/m-scale. The degree grows only logarithmically in the target inverse error and step/volume counts, not a proof of small total computational time. Do NOT use the arbitrary-endpoint truncation estimate for a central marginal as though it controlled the entire updated path needed for subsequent scans. That estimate is valid for the single central marginal test only. Whole-color scans require full conditional trajectories of the specified finite tube. No actual such sampler implemented or run in this turn.

## 3. Specific experiment and interpretation

A. On current 4³/6³×288 same-bridge two-time target, begin with actual tube [-64,64] and its true outside, retain remote wall X144. Finite-circle conditional law and target w are not the true vacuum P; use the upstream two-wall comparison and separate vacuum identification. Compute direct color innovations T_1 and T_m for a short frozen list of m (e.g.1,2,4,8), compare to same-geometry V_*. In this finite-circle measurement one may test the color capture fraction; do not apply ordinary vacuum D_b until the same-target transfer is paid.

B. Independently test the third-shear-gate frozen third time combination and whole three-time Gram; the prior same-bridge lower covers only two time columns. A new three-column full bridge lower or independent true loss test is required. Use the same source coefficients and denominator, not the older two-time values.

C. If T_1 has useful fraction, prioritize actual physical scaling and broader source coverage. If T_1 small but T_m grows, the intercolor aggregation is measurable and the required sweep count gives a concrete cost. If neither is observed with adequate uncertainty, investigate actual near-invariant collective variables or source concentration; not a gaplessness theorem. On a finite box T_m→V_* proves eventual recovery but says nothing about b cβ scale.

The combined real theorem reduces a costly collective dictionary problem to an explicit comparison of two true conditional variance forms under a tractable 1D column update. The uniform nonperturbative input remains a bound on m or actual color spectral mass and matched late-state bridge variance. No new Wilson data, no Lean, no claim of worldwide novelty.
