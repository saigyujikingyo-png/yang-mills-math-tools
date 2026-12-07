# Concurrent ETD13 integration — independent review and finite reconstruction

The other head published [ETD13-ROUTE-B-COARSE-MARKS.md](../ETD13-ROUTE-B-COARSE-MARKS.md), proof checkpoint `148b5f81645e9b9839af79ca579f92bf7f9ec820`, followed by navigation/state through `c04b5db83c1d8f2bdf0c2735df1235d62ce7164c`. Root fast-forwarded these changes without modification. This review and reconstruction are **not** part of the ten new cycle count.

## Scoped reviews

[Fisher reviewer](fisher/CONCURRENT-ETD13-REVIEW.md): CF1, CMH1/2 and CFR1 pass in their displayed finite common-law scope. [Gaussian reviewer](gaussian/CONCURRENT-CI2-SC3-REVIEW.md): CI2's multigraph transfer and inherited GR1/MT1 implications pass in the stated original-Wilson geometry, with no arbitrary effective-action promotion. No external Fable, Neon or expert review is claimed.

CF1 gives, for actual endpoints `w exp(±X)` with `|X|<=A`,

\[
 \mathscr L_Y^2\le\tfrac12(\mathbb E_+X-\mathbb E_-X)
 \le A\tanh A.
\]

Its sufficient amplitude root is approximately 2.500821750488226. This improves FR1's crude amplitude bound. It is not a sharp critical coupling and is not volume independent when the cut grows. The direct common-mixture bound `A_Y>=sech A` already incorporates the class prior in that symmetric endpoint representation.

### New endpoint adapter to the full-spin envelope

Suppose both endpoints have `kappa w_±<=w_J,±<=w_±`, `kappa>=1-delta`. Normalized TV errors are at most delta. With the **original** insertion X of range at most 2A,

\[
 \boxed{\mathscr L_Y^2\le
 \tfrac12(\mathbb E_{J,+}X-\mathbb E_{J,-}X)+2A\delta.}
\]

This follows by paying at most `2A delta` for each endpoint mean and then the factor one half. It uses no derivative of the approximant and requires only certified endpoint moments. It bounds the full score before projection; if too large, FR3's observed-score integral is the appropriate finer certificate. One must not apply the original exponential-family derivative identity to an arbitrary approximate family.

CMH2's signed XOR expansion retains all multi-mark terms. Its actual net budget D is averaged in the actual augmented law, not in a product surrogate. The exact sample budget `(12/19)^24<1/40000` passes fresh integer checking. This is a useful target for the still-unpaid physical coarse RG output.

CFR1 and R10 are independently derived forms of the same compensation identity: `exp(C_y)=C_beta(y)`. CFR1 also represents `C_y` as a triangular-kernel integral of private conditional variance. These are not two independent physical estimates. Neither proves that the needed cancellation occurs in the actual Wilson source law.

## CI2 independently reconstructed, with geometry retained

The other head's archive bytes were not in the inspected tracked repository. Their hashes alone did not permit replay. We therefore wrote a new implementation from the manuscript, [ci2_reconstruct.py](gaussian/ci2_reconstruct.py), with [its log](gaussian/CI2-INDEPENDENT-RECONSTRUCTION.jsonl). It independently enumerates 1024 direct `2^3` spin terms and matches all four twist traces. Period-two parallel bonds are separate: there are eight transverse positive-direction bonds, not four.

For `N0=N1=2` and `N2=N3=n`, exact integers/Fractions and a rational exponential upper bound reproduce:

| bare J | n | reference r upper, decimal display | rigorous b upper, decimal display |
| --- | --- | --- | --- |
| 0.3 | 6 | 0.13544942976411042 | 6.175371456393334e-6 |
| 0.5 | 16 | 0.4940082378393121 | 1.2581923985996995e-5 |
| 0.75 | 46 | 0.7939420170157169 | 2.456315617504595e-5 |
| 1 | 130 | 0.9208288765269075 | 2.2042502537318342e-5 |

Each comparison to `1/40000` is exact, not a floating comparison. The previous even n fails this sufficient reference bound; that does not prove the actual Wilson ratio fails. Root then replayed this **new** implementation in a separate directory, as recorded in [REPLAY.json](REPLAY.json).

These are genuine finite anisotropic Wilson-to-reference certificates within the inherited kernel assumptions. They do not establish a four-dimensionally isotropic coarse threshold, a volume-uniform neutral-sector gap, physical RG entry or decompactification. The fixed short cross section is the reason they can coexist with the pure-Z2 thermodynamic obstruction.

## Next common target

The shared open gate is `P1-COARSE-MARKED-IR-BUDGET`, linked to `P1-COARSE-FORCED-LABEL-OVERLAP`. Supply either actual source-preserving original-score moments/conditional integrals plus priors, or actual CMH2 coefficient and good-event budgets, on a fixed physical coarse geometry with all mixed terms. The finite formulas are now reviewable; their actual physical input is still missing. P2/P3 remain separate.
