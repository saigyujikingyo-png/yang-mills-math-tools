# Separate-task cold review of RC1–RC3

Reviewer task: `/root/noncentral_handle_round`, same-team independent derivation and replay. **Zero ETD cycles counted.** This is not external Fable/Neon or a Lean replay.

## Verdict

**PASS within the stated finite/conditional scopes.** No correction required. The actual endpoint-tilted Wilson bridge occupation and all physical P1/P2/P3 inputs remain OPEN.

## RC1 optimized-split obstruction

Re-derived `f''=Var(lambda)>0` from the positive odd-d spectral sum. Fixed-s convexity forces u=v; the remaining derivative is E(t−s)−3/2, increasing in s. Thus the constrained optimum is exactly1 below the unique t_c and the stated interior value above it. Checked the explicit threshold: `36q/(1+9q)≥3/2` iff q≥1/15, with q=e^(−4t). The no-go applies to the specified even-central positive carrier and coordinatewise time splits; it does not cover a changed Wilson carrier, arbitrary covariance or a physical impossibility theorem. The anisotropic statement follows only from the displayed factorized carrier, as expressly noted.

## RC2 actual bridge normalization

Re-derived both marginals `f H_sg/D`, `g H_sf/D`; conjugating the conditional expectation to Haar L² gives exactly `h_s sqrt[f g/(H_sg H_sf)]`. The common D cancels in this normalized operator but the endpoint shapes do not. Center invariance makes nontrivial-character functions mean zero, and Jensen gives the norm≤1. The original b identity retains both signed endpoint factors.

The Gaussian precision inverse gives correlation² `ab/((a+s)(b+s))`. The all-coordinate character costs r^n, while global inversion only costs r; both are correctly distinguished. The old absolute Gaussian collision factor is `(a+b+s)/(2sqrt(ab))` to the n/2 power.

Independently expanded SU2 characters: `(1+cχ3)χ2=(1+c)χ2+cχ4`; `(1+cχ3)χ2²=(1+c)+(1+2c)χ3+cχ5`. Their numerator/variance denominator reproduce RC2.4 and the exact c=1/2,s=2log2 ratio36865/197120>1/8. Strict positivity holds sinceχ3≥−1 andc<1. This is explicitly a calibration with arbitrary even endpoint shapes, not the fixed actual xi+ endpoint.

## RC3 orbit disintegration and survival law

Checked normalization with both endpoint center labels integrated uniformly: their relative label is uniform, and disjoint-stack heat factors give the stated E_j and O_j products. The quotient Haar convention introduces no extra2^K factor. The signed section values and r_j transform together, so the actual expectation is section independent; its absolute bound is quotient measurable.

`r_j=tanh(0.5 sum log(H/H_flip))` correctly retains cancellation within each stack. It is not a product of individual-face absolute biases. Neither source factor is assumed to factorize across stacks. All selective-stack relocation/source hypotheses must remain true; arbitrary sources and adaptive selection of marks are not covered.

The survival measure is exactly weighted by the previous product, so telescoping pays its normalization at each step. A lower bound under the original marginal does not imply the required bound after survival tilting. The common Bernoulli counterexample and its decaying tilted good mass correctly expose that gap. The exceptional-event bound is valid only if subsequent conditional estimates are re-established under Q conditioned on the good event, as stated.

The38-stack numerical calibration follows from likelihood ratio[1/3,3], q≤1/2 and actual survival good mass≥1/2. The additional1/200000 is only an allowed prefix-error budget, not a finite-lattice estimate.

## Replay and evidence limits

Executed the author checker in this separate task. **127 exact rational/algebraic assertions passed; parsed JSON output matched the author CHECKS.json.** The truncated80-digit t_c series remains a numerical diagnostic; none of the all-spin optimizer proofs rely on its decimal. No Wilson MC, actual bridge-occupation measurement, independent upstream literature verification or new Lean kernel run was performed.

## Reviewed file hashes

- `RC1-OPTIMAL-SPLIT.md`: `fd4097a9fbc1f30ceb0fd2c8b789aa4ada8fae907f37b5c267030a9a47a18082`
- `RC2-RELATIVE-BRIDGE.md`: `88a5390a4322e87a76439c307210b7b94891a0a77732a268fd6f95c0bc922afe`
- `RC3-ORBIT-SURVIVAL.md`: `eacfbc8c154d7a01ac7a7b15ad7f67fcb6776e0df02250776e140f8a611ee15d`
- `checks.py`: `ba55864db8b6d3660496fa607cff8a216966dfa6ba0f11b7b84798f11525879b`
- `CHECKS.json`: `4481f82d5da819e056c10f4b4faba88a36641e727fca9174f6d3ea4efd0302ff`
