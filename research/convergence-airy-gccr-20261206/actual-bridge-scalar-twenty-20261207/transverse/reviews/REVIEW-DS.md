# Zero-count cold review of DS1 / DS3 / DS4 / DS5

Reviewer: `/root/transverse_source_round`, a separate active task in the same team. This is **not** an external Fable, Anthropic, Gemini or Lean audit. It adds **zero ETD cycles**. Review base: `3a0d90b410aa1aaace9a0d27b4ded1c3bf09dc07`; exact inspected source hashes are in `DS-INPUT-HASHES.json`.

## Verdict

**PASS within the displayed finite/source-correct scope.** No mathematical blocker found in DS1, DS3, DS4 or the final DS5 rational certificate. The target physical class scalar and continuum gap remain OPEN as the original files state.

## DS1 — score, source and discrete prior

Independently checked the product-Haar divergence calculation:
`∫[Xf + f Xlog w_m]w_m = ∫X(fw_m)=0` for smooth positive `w_m`.
The source derivative must be inside `Xlog w_m`; it is explicitly retained. The half-normalization in DS1's diffusion versus DS4's unhalved generator is harmless: both have the same zero-mean identity, and DS5 consistently uses the latter.

For arbitrary class prior θ, all label-resolved continuous identities remain true after multiplication by θ or1−θ. Gram positivity is convex and cannot fix that prior. This claim is correctly about the restricted constraint system, not nonuniqueness of the actual Wilson measure. The RP statement explicitly requires a common sectorwise cone and does not invent RP for arbitrary twists. Nonpositive/singular sources are excluded from the logarithmic formula and require the separately stated weak/boundary treatment.

Minor navigation correction only: DS1's finite-control paragraph says `checks.py`; the actual checker is `ds_checks.py`.

## DS3 — private integration and harmonic overlap

Recomputed at fixed R under the actual pooled private law `s/K`:
`H_R−H = ∫K[(E p)^2 subtraction from E p²] = ∫K Var(p|R)`.
All priors, outside class factors and sources are inside the unnormalized K_m. Therefore `a_m^R=H_R/Z_m` and both expectations gain the same factor; neither sector mass is changed.

The bound `H_R/Z <= π0π1` has the correct direction and gives
`b² <= 1−4H_R/Z`. The scalar-multiple control `K1=cK0` genuinely has identical normalized exterior shapes with arbitrary class bias. Thus the module does not silently infer class balance from marginal mixing or from a free exterior measure.

## DS4 — relative residual and endpoint restrictions

Integrating `|h−c−Lf|<=δh` yields `|a−c|<=δa`, hence exactly
`c/(1+δ)<=a<=c/(1−δ)` forδ<1. This is a relative-to-**a** interval; replacing it by `c(1±δ)` would be wrong, and the proof/checker do not make that substitution. DS2's monotone ratio map is consistent with this orientation.

The test function is smooth on the compact link manifold, and the exact source score is kept. Marginalization requires the marginal score, as explicitly warned. Hard indicators and chart boundaries cannot be handled by simply reusing the smooth generator; the text correctly excludes that shortcut. The auxiliary generator is not identified with physical Euclidean transfer time.

## DS5 — actual six-face factor and finite rational certificate

The conditional exponents6x and4x are consistent with six aligned Wilson staples and one sign flip. The unchanged five-face factor is present in both the density and the score. Global compensating cocycle faces remain in C_m; the certified quantity is explicitly the private six-face factor ratio.

For `ρ_h=(1−x²)^(1/2)e^(hx)`, independently differentiating
`[(1−x²)ρ_h f′]′/ρ_h` gives precisely
`(1−x²)f″ + [h(1−x²)−3x]f′`. The boundary flux is proportional to
`(1−x²)^(3/2)e^(hx)f′`, hence vanishes for the polynomial candidates at both endpoints. No endpoint defect is hidden.

The logistic residual identity is correct for sector0 `(h,sign)=(6,+1)` and sector1 `(4,−1)`. The absolute exponential remainder uses the first omitted term2^33/33! and ratio at most2/34. Exact Bernstein coefficients on the closed dyadic cells bound both the polynomial residual and g. Multiplying the Taylor remainder by a certified absolute bound for g proves the full non-polynomial residual. Positivity of the true logistic denominator is exact; no sampled positivity or floating-point fit is relied on.

Copied the final checker and candidate into this review's own directory and replayed them there, avoiding any edit to the author's output. Result: **171 exact assertions PASS**. The two relative residual bounds are approximately3.57805e−13 and3.91053e−13, but the acceptance tests use their exact fractions. The exact positive-series partition interval is contained in the Poisson interval, including the displayed broad outward bounds
`0.61466230202218 < b_private < 0.61466230202266`.

The auxiliary candidate generator was not trusted or needed for verification. The candidate and proof/checker hashes are preserved. Float decimal strings inside JSON are displays; the explicit final outward decimal endpoints are separately compared to exact rationals by the checker.

## Integration consequence

DS3 can use TW1/TW2's exact Bessel separators as actual private integrals, but must retain the source conditional expectation and C_m. TW5 adds a concrete regression control: a genuine internal source vanishing at a critical saddle changes the relative power fromβ^(3/4) toβ^(5/4). DS4's pointwise residual mechanism could certify such a weighted integral, but neither source cancellation nor a source-uniform Gaussian determinant may be assumed.

No extension from the six-face conditional certificate to original-law typical exteriors, the global magnetic scalar, fixed-physical-time contraction or a continuum mass gap has been reviewed as proved.
