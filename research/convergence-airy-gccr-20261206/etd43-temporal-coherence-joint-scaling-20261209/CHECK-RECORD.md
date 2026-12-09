# Executed checks, frozen replay and limits

Date: 2026-12-09. The four frozen original checker files were copied to four
fresh temporary directories and executed by replay.py. Every process exited
zero, every final stderr was empty, and every produced JSON was byte-identical
to its stored baseline. Original source and baseline bytes were unchanged.
Exact source/output hashes, runtime and per-program elapsed times are in
[REPLAY.json](REPLAY.json); fresh stdout/stderr and result bytes are in
replay_logs/ and replay_outputs/. This is same-environment reproduction,
not independent analytic verification.

## Actual coverage

| Program | Executed coverage | Evidentiary status |
|---|---|---|
| check_time_block.py | 50 independent continuous Haar integrals; 16 time-moment cases; 48 band/time cases on the actual filled square character compression | Floating finite-cutoff diagnostic; no infinite-tail interval certificate |
| joint_cold/checks.py | Exact rational scores, chi-square moments and tail-sum identities; 7 radial affinity triples; 20 CDF inverse/derivative cases; 24 Haar character integrals; 576 Bessel inequalities; 15 complete-tail heat comparisons; 4 simultaneous-geometry evaluations | Exact finite polynomial algebra plus 70-digit floating quadrature; analytic infinite tails proved separately, decimal evaluation not outward-rounded |
| nonabelian_ir/checks.py | 326 finite geometry/parameter configurations, including covariant curvature matrices, actual plaquette finite differences, continuous subordination/winding integrals, constant-link identities, 100 compact tube configurations, 40 Haar caps, 30 actual kinetic small balls and 50 incremented tubes; exact rational powers | Original finite-lattice geometry and continuous-integral diagnostics; harmonic reference not actual nonlinear spectrum |
| temporal_trial/checks.py | 60 exact rational original-variable covariance/normalizer/Wick cases; 9 connected geometries; 92 distinct all-mode mixed probes; 4 finite-beta actual square cases and one cutoff regression; TT1 Laguerre series and two separate continuous-kernel quadratures | Exact algebra and floating finite-cutoff checks; no unbounded-Casimir or joint-limit certificate |

The root actual-square Haar discrepancy was at most 8.326672684688674e-17
in its 50 comparisons. The temporal square cutoff comparison at beta=32
changed tested probe expectations by at most 1.2212453270876722e-15.
These are observed numerical discrepancies, not rigorous integration error bars.
The displayed inequalities themselves are proved in the mathematical files
under their explicitly stated inherited inputs.

## A repaired implementation failure

The temporal checker initially failed in mpmath's generic hypergeometric
Laguerre evaluation at remote quadrature nodes. It was repaired by evaluating
the same finite Laguerre polynomial with its three-term recurrence. The full
program then passed, and its final frozen bytes passed the root replay.
[The temporal record](temporal_trial/CHECK-RECORD.md) preserves this failure
and repair. The claim is that the final frozen runs passed, not that every
development attempt passed.

## Review and negative claims

Root read all new proof arguments. Separate same-team reviews covered T1,
NI1/NI2 and NI4's late temporal price, and incoming R2/R4. No external
independent model was run. No Lean theorem was checked. No interacting
four-dimensional Gibbs configurations or target four-dimensional transfer
spectrum were computed. The incoming parallel ETD43 local archive is absent
from its proof commit and was not replayed.

The figure generation reads only the frozen temporal JSON; it is presentation,
not another checker or ETD event. It distinguishes the proved uniform
all-location formula from sampled locations. Its ordered cold limit is not
the simultaneous physical refinement path.

## Separate late replay of the incoming ETD44 branch

After discovering the PR-only ETD44 branch, the non-Abelian reviewer inspected
all five pinned files and executed its two original checkers in a fresh
temporary directory. Both exited zero with empty stderr; their stdout JSON
was byte-identical to the committed outputs. Evidence is separate in
[incoming_review/replay44/execution.json](incoming_review/replay44/execution.json).
All five materialized files also matched the original Git objects.

Thus six distinct scientific programs were replayed in this collaboration:
four TCJS programs plus two incoming programs. The incoming geometric
checks use their explicitly disclosed diagnostic B=3, not the theorem's
large inherited B. Their general-parameter tube inequalities and complete
source argument remain analytic proofs with inherited conditions.
Neither these cases nor their replay increases the final six-event TCJS count.
The separate phase-response README has no committed checker and was not
numerically replayed.
