# Cold review of SC1–SC3 — scoped PASS

Reviewer: `/root/noncentral_handle_round`, separate task in the same team. Date: 2026-12-07. This is **zero additional ETD cycles** and is not an external Fable review.

Reviewed snapshot: the three proof notes and the then-current `check_survival.py` in `survival-five-round/`. Exact input hashes are recorded in `review-sc-current-checks.json`; all four files remained unchanged during review. **SC4 and SC5 were unfinished and are not reviewed or promoted by this report.**

## Verdict

**PASS within the displayed finite-prefix, source and selective-stack contracts.** I found no missing normalization factor, quotient error, illegal odd trial function, or reversed physical-scaling exponent in SC1–SC3. The no-go is correctly limited to the displayed bare auxiliary bridge estimates. It is not a lower bound on the signed physical bias and not a statement about the physical transfer operator.

The inherited positive-prefix inequality and the ETD18 source/relocation contract are explicit inputs. This review checks their use; it does not independently re-prove their original construction or global source eligibility.

## SC1: actual middle posterior and source conditioning

The noncommutative order in the change of variables is correct. With V=y⁻¹x, one has y=xV⁻¹, while xy⁻¹ is conjugate to V. Centrality of H_s therefore handles the middle factor. Integrating x in H_u(x)(H_v*ρ)(xV⁻¹q), then using inversion symmetry of H_u, gives (H_{u+v}*ρ)(V⁻¹q). The denominator remains f^G_β(q), and subsequent integration in V gives exactly that denominator.

The envelope also has the correct direction. The residual mass is at most one, so the residual convolution is bounded above by the heat diagonal. Meanwhile f^G_β(q)≥(1−δ_β)e^(−β)/Z4(β)≥(1−δ_β)e^(−2β). Their quotient is precisely the e^(2β)/(1−δ_β) price in SC1.3.

A source depending on original links and labels is constant in this conditional integral, and can therefore be arbitrary within the inherited positive-source contract. The argument does not apply without an extra normalization to a newly introduced auxiliary-variable source. The notes say this explicitly. Conditioning on both endpoint center labels before factoring face auxiliaries is essential and is retained; no physical plaquette independence is inferred.

## SC2: heat normalization, all-image bounds, quotient and survival laws

I independently checked the S³ convention. Starting from the normalized character series

\[
H_t(\theta)=\sum_{d\ge1}d\,e^{-(d^2-1)t/2}\frac{\sin(d\theta)}{\sin\theta},
\]

circle Poisson summation and differentiation produce the coefficient √(π/2)e^(t/2)t^(−3/2) in SC2.1. Thus the displayed formula corresponds to probability Haar and generator Δ/2; there is no missing factor2 or sphere-volume factor.

At θ=0 the nonzero image derivatives have factors 1−(2πk)²/t, negative for t≤1, proving the stated diagonal upper bound. For the tail, multiplying by radial probability Haar (2/π)sin²θ dθ, using sinθ≤1, and enlarging the disjoint image intervals to |x|≥ε yields exactly 2√(2/π)e^(t/2)t^(−1/2)e^(−ε²/(2t)).

At s=1/(48β), t0−s=1/(24β), the envelope prefactor is 1152√2 β² e^(1/(32β))/(1−δ_β). The exponent at ε=π/3 is (8π²/3−2)β. The rational guards imply the relaxed 2000β²e^(−22β) bound for β≥1. The two image-tail estimates in the ratio bound are also valid: at π/3 the paired coefficient bound14n and exponent gap≥(8/3)cn give14z/(1−z)²; at2π/3 the corresponding bounds are8n and(4/3)cn. Their denominator/numerator allowances yield8e^(−π²/(6s)), as written.

The good event is a lift event, but the asserted consequence involving every |r_j| is quotient-invariant and contains its quotient image. Pushing forward the full bridge therefore preserves the probability inequality. The event is not silently evaluated on an arbitrary quotient section.

The survival estimate uses its own denominator Z_{j−1}, which is at least Z_K because all |r_j|≤1. Multiplying the Radon–Nikodym factor by at most1 gives the stated P′p_β/Z_K bound. Hence the proof does not substitute a marginal occupation estimate for a survival-law one.

Under the stipulated tuning β=(11/(3π²)+o(1))log(1/a), the exponents are safely favorable:22·11/(3π²)>4 and72·11/(3π²)>2. Polynomial β factors and the o(1) perturbation are absorbed by the strict margins. The lower bound Z_K→1 is on the **unsigned certificate**, not on the signed target.

## SC3: legal odd decisions, evaluation posterior and scaling

Each anchor decision changes sign under a center flip of its own stack, so the product lies in the required total-parity character subspace. Both endpoint marginals are invariant under stack flips: f and g are separately even and the full bridge is invariant under simultaneous endpoint flips. The decisions are therefore centered and have L² norm1. Heat smoothing makes the equators null, so the arbitrary definition there has no effect.

The endpoint increment is governed by the same posterior envelope after integrating the other two segments. The π/4 version has exponent(3π²/2−2)β>11β. If X′ and V are withinπ/4 of I, triangle inequality places X′V⁻¹ strictly withinπ/2, giving the same recovered center bit at both endpoints. The disagreement union bound and the ensuing maximal-correlation lower bound have the correct factors2 and4.

For the evaluation label, integrating the other variables at fixed X multiplies every label weight by the same H_sg(X). It cancels in the label posterior, leaving f_−/f. Conditional Jensen, or directly the identity for a ±1 decision A, gives E|a_*−A|≤2Kp′_β and the Cauchy–Schwarz lower bound on ||a_*||₂. No independent-label approximation is used.

Finally11·11/(3π²)>2, so Kp′_β→0 for K=O(a^(−2)). This proves only that the generic odd norm and evaluation-side norm cannot themselves supply a fixed contraction in the stated clock regime. A particular signed carrier can still cancel, exactly as the authors retain.

## Replays and independent finite control

The original checker was inspected before execution. Its current scope was SC1 Q8 middle disintegration/source mixture, SC2 rational image guards and finite survival inequalities. I copied the unchanged script to a temporary directory and replayed it there, so the author's outputs were not overwritten. **All91 assertions passed.** The original checker at this snapshot did not claim or perform an SC3 heat-tail certificate.

I additionally tested SC3's elementary posterior and odd-test structure on a separate exact Q8 bridge with nonconstant positive endpoint factors. **25 further rational assertions passed:** normalization381/512, centered unit odd decisions, the center-label posterior, E|a_*−A|=2·label-error, and the Cauchy–Schwarz L² lower bound. This is an algebraic control only; the continuous S³ concentration and null-equator arguments are supplied analytically above.

No requested repair is needed for SC1–SC3 within their stated scope. Any extension to unequal clocks, new coarse kernels, changed sources or physical-time channels needs its own proof and review.
