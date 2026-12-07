# Cold review of SC4–SC5 — all deterministic prefix splits

Reviewer: `/root/noncentral_handle_round`, a separate task in the same team. Date: 2026-12-07. **Zero ETD cycles.** This is not an external Fable audit.

## Verdict and inspected snapshot

**PASS within the stated inherited-prefix and original-source contracts.** In particular, SC5's uniform conclusion for every deterministic per-face middle time \(0<s_p\le t_0\), including zero endpoint times and a singular residual endpoint, is supported by the proof. I found no hidden residual-density bound, missing conditional partition denominator, or incorrect productization.

Inspected:

- `SC4-UNEQUAL-CLOCK-LIKELIHOOD.md`;
- `SC5-ALL-SPLIT-UNSIGNED-NOGO.md`;
- the current `check_survival.py`;
- SC1 and SC2 for the posterior, heat-kernel conventions and inherited constants.

Exact hashes and replay results are in `review-sc45-current-checks.json`. All five inspected files remained unchanged during this review. The existing SC1–SC3 review remains separately scoped. This extension does not reclassify review as research cycles.

The inherited prefix inequality, the center-projector/source-relocation eligibility, and the original positive source's integrability are inputs. I checked how they are used, not their initial construction. The conclusion concerns the **unsigned RC3 certificate for this prefix family**, not a lower bound on the signed physical scalar or the physical mass gap.

## 1. SC4's likelihood identity and constants

For a fixed corrected original plaquette q, the middle posterior is

\[
\frac{H_s(V)F_r(V^{-1}q)}{f^G_\beta(q)}dV.
\]

Multiplying by \(e^{-\ell_s(V)/2}\), where \(\ell_s=\log(H_s(V)/H_s(-V))\), gives exactly the integral of \(\sqrt{H_s(V)H_s(-V)}F_r(V^{-1}q)\) over the **same** denominator. It is not the affinity of two separately normalized posteriors. The notes preserve this distinction.

Splitting the sphere into hemispheres and applying Cauchy–Schwarz gives \(\mathcal A_s\le2\sqrt{\Pr_{H_s}(\theta\ge\pi/2)}\). Combining it with the already checked SC2 tail yields the coefficient

\[
2\sqrt2(2/\pi)^{1/4}e^{s/4}s^{-1/4}e^{-\pi^2/(16s)}.
\]

Multiplication by the heat-diagonal envelope gives the displayed factor \(2(2\pi)^{1/4}\), with \(e^{r/2+s/4}\le e^{t_0/2}\). The monotonicity in s and the bound \(r\ge\eta t_0\) then yield \(128\eta^{-3/2}\beta^{7/4}\). Replacing \(\beta^{7/4}\) by \(\beta^2\), and \(\pi^2-2\) by7, justifies \(512\eta^{-3/2}\beta^2e^{-7\beta}\). It is correctly treated as useful only where the subsequent R-bound is below1.

The product of likelihood moments is taken only after fixing all original links, source/exterior data and both endpoint center labels. Averaging the resulting uniform product estimate over the correlated original law is legal. Neither the original plaquettes nor the stacks are made independent.

## 2. SC5's singular residual endpoint

Let \(\eta_r=H_r*\rho_\beta\) be a positive finite measure, allowing \(r=0\), and push it forward by \(R\mapsto qR^{-1}\). The map has the right noncommutative order: when \(\eta_r\) has density \(F_r\), the pushed measure has density \(F_r(V^{-1}q)\). At r=0, no density is needed.

The mass of this pushed measure is still at most1. Therefore

\[
\Pr_q(dV)=\frac{H_s(V)\eta_{r,q}(dV)}{f^G_\beta(q)}
\]

is normalized by the original positive convolution. The half-likelihood moment is the integral of the heat geometric mean against that measure. Bounding its integrand pointwise and charging only the measure's mass proves SC5.2 directly.

This repair avoids the divergent \(H_r(I)\) from SC4. It does not merely hide a supremum norm of a singular residual inside new notation. The prefix denominator lower bound \((1-\delta_\beta)e^{-2\beta}\) remains explicit and is valid uniformly in q under the inherited prefix input.

Zero endpoint times are also legitimate at this level. Endpoint factors can be finite measures; the positive continuous middle heat kernel produces a finite positive bridge pairing. Center-even and center-odd finite measures have the required signed/positive Radon–Nikodym factors, and the finite center-orbit summation remains valid. There is no requirement that the endpoint measures admit Haar densities. The theorem correctly retains \(s>0\); it does not use an undefined logarithmic heat ratio at s=0.

## 3. Pointwise heat geometric mean and uniform maximum

For antipodal arguments V and −V, one is at spherical distance at leastπ/2. Radial monotonicity and the diagonal maximum give

\[
\sqrt{H_s(V)H_s(-V)}\le\sqrt{H_s(I)H_s(\pi/2)}.
\]

I independently recomputed the image bounds atπ/2. Relative to the leading image, the ±n coefficient ratios are bounded by5n and their exponent gaps by at least2cn, with \(c=\pi^2/(2s)\). For \(s\le1/16\), \(c\ge72\), so the total nonleading absolute contribution is at most \(10z/(1-z)^2<1\), \(z<1/145\). This gives the displayed equator coefficient \(\pi\sqrt{\pi/2}\), and after taking the geometric mean with the diagonal, the coefficient is exactly \(\pi/\sqrt2\).

The derivative

\[
\frac12-\frac{3}{2s}+\frac{\pi^2}{16s^2}
\]

is positive throughout the allowed interval; after multiplying by s², \(9/16-3/32>0\) is a valid uniform lower bound. Thus the worst middle time is t0, including when residual time is zero.

At \(t_0=1/(16\beta)\), the unsimplified moment bound is

\[
\frac{64(\pi/\sqrt2)e^{1/(32\beta)}}{1-\delta_\beta}
\beta^{3/2}e^{-(\pi^2-2)\beta}.
\]

The stated rational guards safely relax this to \(200\beta^2e^{-7\beta}\). Since this expression decreases for β≥1 and \(e^7>1000\), it is strictly below1/5. There is no lost factor from Haar normalization or from the two hemispheres; the SC5 argument uses the pointwise bound directly.

## 4. Conditional products, quotient and survival law

The uniform per-face bound can be multiplied under the exact original-variable/endpoint-label conditioning, including atomic residuals, because the auxiliary construction is a product over selected faces under precisely that conditioning. Nonuniform deterministic allocations do not affect this factorization: each face still has total prefix time t0 and its own original normalizer.

For a stack, \(1-|\tanh(L/2)|\le2e^{-L/2}\) holds for both signs of L. Although L itself depends on a lift, \(|\tanh(L/2)|\) is invariant under the stack center-section changes. The inequality is proved on the actual full bridge and then pushed to the quotient, so no section-dependent event is silently assigned quotient probability.

The union/product bound gives \(Z_K\ge1-2\sum_jm_\beta^{M_j}\). For survival tilting, prior survival factors are bounded by1, and their normalizer is at least1−R. Combining this with the Markov bound on \(1-|r_j|\) proves the denominator and factors in SC5.6. It is not an ordinary-marginal replacement of the survival law.

The finite examples are arithmetically correct: all16 stacks on4⁴ have16 faces each, giving R<32/5¹⁶; with time extent8 and the other extents4, each stack has32 faces. At fixed positive physical side lengths, \(M_j=\Theta(a^{-2})\), K=O(a⁻²), so the bound tends to zero uniformly over these deterministic splits as soon as β≥1 eventually. The separate prefix-error statement still uses its stipulated tuning; the stronger unsigned-lock estimate itself does not need a fresh RG theorem.

## 5. Replays and independent atomic controls

I inspected the expanded checker before replay. It now includes SC4 conditional fractional moments and source-weighted latent mixtures, and SC5 atomic residual measures and rational constants, alongside the earlier tests. A byte-identical copy was run in an isolated temporary directory so no author file was modified. **171/171 assertions passed.**

I additionally made **120 independent exact Q8 assertions** using positive atomic residual measures, including noncentral atom locations: the noncommutative pushforward V=qR⁻¹, normalization, the equality of the posterior half-likelihood moment with the integrated heat geometric mean, its mass-only pointwise bound, and conditional products for two/three faces. These are algebraic controls, not substitutes for the analytically checked S³ image estimate.

No repair is requested. The all-deterministic-prefix-split claim is justified in its displayed scope. It does not automatically cover configuration-adaptive clocks, auxiliary-dependent new sources, a different coarse law, or the signed physical target; those exclusions are necessary and are stated in the note.
