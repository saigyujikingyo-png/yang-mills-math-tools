# Zero-count scoped intake: ETD19 R17/R18 versus TW5

**Reviewed input:** commit `fa428744e56e42daf8bcb8dbf273ee6b48ad1ffc`, `research/convergence-airy-gccr-20261206/ETD19-RESOLUTION-CONTINUATION.md`, R17 RES-SOURCE and R18 RES-PARAM. The neighboring R11/R14 descriptions were read only to identify their stated angular hypotheses.

**Reviewer:** `/root/transverse_source_round`, separate same-team task. **Count:** zero new ETD cycles. No source archive, other-session code, numerical logs or kernel replay was available for this intake. This is not certification of the full ETD19 packet or of its claimed earlier checks.

## Verdict

**R17: PASS as a conditional local radial/angular comparison.** Its minimum-exponent and equality-log formulas are correct under the displayed fixed-chart comparability hypotheses. Two scope clarifications below should accompany integration.

**R18: PASS as a conditional two-parameter estimate for the reduced toron integral.** The crossover location, powers, logarithm and matching of the two regimes are correct given the stated angular envelope and the outside-chart bound. Its uniformity is in beta and nonnegative kappa for this fixed reduced model, not in a refining Wilson lattice.

## R17 — independent power/log derivation

Assume a fixed positive-measure angular neighborhood of the rank-one stratum, nondegenerate six-dimensional normal directions, and upper/lower source bounds by constant multiples of `r^ell Phi^(q/2)`. Constants and support must be independent of beta. Then the angular weighted integral is comparable to `(1+t)^(-3-q/2)`. This uses normal volume dimension six and normal source order q; it is not implied by source radial order alone.

The remaining radial integral is

`I = integral_0^c r^(11+ell) (1+beta*r^4)^(-3-q/2) dr`.

With `t=beta*r^4`, it becomes

`I = (1/4) beta^(-3-ell/4) integral_0^(beta*c^4) t^(2+ell/4) (1+t)^(-3-q/2) dt`.

The integrand at infinity has power `-1+ell/4-q/2`. Thus:

- `ell < 2q`: the integral has a finite positive limit, giving `beta^(-3-ell/4)`;
- `ell = 2q`: the integral grows as `log beta`, giving `beta^(-3-ell/4) log beta`;
- `ell > 2q`: the upper endpoint contributes `beta^(ell/4-q/2)`, giving `beta^(-3-q/2)`.

This proves exactly R17's displayed local order. A source that excludes the rank-one locus, has extra angular zeros, or has beta-dependent support need not obey that formula. Positivity/comparability on the relevant angular patch is an essential hypothesis; discarded patches and the complement must be separately paid.

**Clarification 1:** in a full fixed lattice after fast-mode integration, this is the retained-toron factor. The common fast factor `beta^(-3M/2)` must still be included in the full partition function. R17 should explicitly say it has been factored out if the displayed formula is used for a full-lattice mass.

**Clarification 2:** the total squared imaginary norm `sum_i |x_i|^2=r^2` satisfies `ell=2,q=0` directly. A single-column quantity `|x_i|^2=r^2|Omega_i|^2` is not uniformly comparable to `r^2` on the whole angular support. It likely has the same order by a separate positive angular-moment argument, but that does not follow just from the stated two-sided comparison. Specify the total norm, or supply that angular argument.

## R18 — independent crossover check

Write `K=1+kappa`. The central radial envelope is

`integral_0^c r^11 exp(-kappa*r^2) (1+beta*r^4)^(-3) dr`.

For `K <= sqrt(beta)`, the scale `beta^(-1/4)` lies below the pinning scale `K^(-1/2)`. The core contributes order `beta^(-3)`. Between these scales the integrand is comparable to `beta^(-3) dr/r`, producing

`beta^(-3) [1 + log(beta^(1/4)/sqrt(K))]`.

A fixed chart radius changes the logarithm by a bounded additive constant, which is absorbed by the displayed `1+` and the comparison constants. The Gaussian tail beyond the pinning scale has order at most `beta^(-3)`.

For `K >= sqrt(beta)`, restrict to `r <= c'/sqrt(K)`. Both `kappa*r^2` and `beta*r^4` are bounded, so that ball gives a lower bound proportional to `K^(-6)`. Dropping the nonnegative action supplies the corresponding Gaussian upper bound in twelve dimensions. The stated outside term `O(beta^(-3) exp(-c^2*kappa))` is uniformly absorbed: in the first regime it is at most the core; in the second, exponential decay in kappa beats `K^(-6)`, with constants depending on the fixed chart. At `K=sqrt(beta)` both formulas equal order `beta^(-3)`.

This pays a moving parameter for a fixed finite-dimensional model. It does not construct an induced pin, establish its sign, prove cutoff-uniform fast-mode errors, or permit exchanging beta and lattice-volume limits. The continuation itself correctly retains these boundaries.

## Comparison with TW5's actual internal source

There is no exponent conflict. R17 has a rank-one angular manifold and a marginal radial annulus; `ell=2,q=0` removes its logarithm while keeping the local beta exponent three.

TW5 instead has an isolated critical maximizer, nine quadratic directions and three quartic directions. Its unweighted critical integral has power `beta^(-9/2-3/4)`. The genuine internal plaquette-energy source vanishes quadratically along the soft directions, adding a factor `beta^(-1/2)`. In the unmarked comparison sector the same source adds `beta^(-1)`. Consequently the relative source-weighted power changes from `beta^(3/4)` to `beta^(5/4)`, while the classical factor remains `exp(-8beta)`.

The shared lesson is precise: a relative normalizer needs the source order on **each** dominant stratum, not just an unweighted singular exponent or a shared coordinate resolution. Neither packet may use one source's exponent as a source-uniform statement. Actual outside class factors `C_m(R)` and physical-scale uniformity remain unpaid.
