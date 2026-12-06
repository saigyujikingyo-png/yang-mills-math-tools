# Ten genuine ETD cycles on the actual common Wilson measure

Date: 2026-12-06. Starting checkpoint:
`15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9`.
Gate: **P1-PHYSICAL-BRIDGE-RATE**. Physical mass gap: **OPEN**.

This packet completes the user's requested **ten** obstacle → public
retrieval/distillation → substantive reattack cycles. There are three
linked three-cycle workstreams and one cross-cutting cycle, not ten
independent literature searches. Independent reviews, numerical replays,
integration and publication are not counted as additional cycles.

## Read first

- [Chinese mathematical handoff](HANDOFF-ZH.md): outcomes, interpretation,
  and the next actual physical input.
- [Ten-event ledger](EVENT-LEDGER.json): actual obstacles, retrieved
  sources, returned results and remaining dependencies.
- [Integration review](INTEGRATION-REVIEW.md): separate reviewers,
  corrections, scope and verification.
- [Public-source guide](PUBLIC-SOURCE-GUIDE.md): new primary reads versus
  previously audited OpenAI/Anthropic/DeepMind method-card reuse.
- [Concurrent ETD08 reconciliation](CONCURRENT-INTEGRATION.md): three
  directed reviews, the exact longitudinal-layer representation, and
  the combined cheapest-layer relative-entropy target.
- [Replay record](REPLAY.json) and [file hashes](SHA256SUMS).

## Results that change the attack

**CM01: the whole-slice tree-frame event is actually rare.** For the
original Wilson positive even path/bridge, a free internal slice, and
the specific one-sided tree-frame certificate of ETD07, optimize over
all allowed trees and axes. At beta=23/10, V_s=128, its probability of
certifying local ratio at most 1/2 is **strictly below 10^-300**.
The proof is a conditional-density ceiling followed by an exact
codimension-two simplex volume and paid tree/axis union bounds. It is
an actual-law upper bound, not another pessimistic lower bound. It does
not say that the actual kernel only contracts on this event.

**BC1–BC3: replace stationary frequency by surviving conductance.**
A positive average loss can coexist with an odd/even ratio tending to
one. Grounded path occupation controls the surviving quadratic form
without assuming an even-sector gap. A positive trial function h may
replace the unknown Perron function only with its explicit residual:

$$
\frac{\|T_-\|}{\lambda_+(T_+)}
\le\min\{1,1-d_h+\varepsilon_h\}.
$$

The finite calibration detects a false bound below 0.591 when the
residual is omitted, against a true rational Rayleigh witness above
0.925. For continuous Wilson configuration space the required transport
is a domination of edge-occupation measures; finite graph paths or
uncertified quadrature cannot replace it.

**RR1–RR3: pay local relative normalizations, not global free energy.**
Conditional event odds give an exact transfer price. Hidden-variable
integration can recreate a coarse bias even when the microscopic
remainder has no explicit coarse dependence. A uniform conditional
comparison or a source-rooted polymer certificate controls the actual
integrated remainder. Under a displayed weighted KP margin,

$$
\operatorname{osc}_x[\log\Xi(ze^r)-\log\Xi(z)]
\le\frac{2\epsilon}{\sigma-\epsilon}M_B.
$$

Only connected clusters touching the updated coarse coordinate enter
M_B. Bad backgrounds still require a likelihood-weighted budget.
No actual Wilson RG construction satisfying these inputs is claimed.

**WS1–WS3: a genuine same-exterior local estimate, with the surviving
normalization obstacle exposed.** Single-use source links obey

$$
q_\omega\le R_4(6\beta)^{\lceil M_1(\omega)/19\rceil},\qquad
R_4(h)=\frac{2h}{3+\sqrt{9+4h^2}}.
$$

The q denominator is the actual exterior normalization, not the sewn
wire partition sum. Repeated-link packets require the full conditional
representation budget; center parity alone does not preserve the
fundamental factor. A positive-sum counterexample prevents converting
absolute q bounds into a relative winding bound without new input.

## Ten-cycle accounting and artifacts

| ID | Concrete obstruction and returned result | Proof | Check |
|---|---|---|---|
| BC1 | Equilibrium mean misses long survivors; exact center-positive counterfamily | [BC1](BRIDGE-CAPACITY.md) | [BC checks](bridge_capacity_checks.json) |
| BC2 | An assumed even gap would be circular; grounded paths with visible conductance | [BC2](BRIDGE-CAPACITY.md) | Same exact control file |
| BC3 | Unknown Perron law; trial-h identity with a paid residual and strict omission counterexample | [BC3](BRIDGE-CAPACITY.md) | Same exact control file |
| RR1 | Common center-blind factor does not annealed-cancel; sharp conditional odds | [RR1](RR-RELATIVE-COARSE-TRANSFER.md) | [RR checks](RR-CHECKS.json) |
| RR2 | Fast integration recreates coarse bias; tilted conditional resolvent | [RR2](RR-RELATIVE-COARSE-TRANSFER.md) | Same exact control file |
| RR3 | All-background fast contraction unavailable; rooted relative cluster price and bad likelihood | [RR3](RR-RELATIVE-COARSE-TRANSFER.md) | Same exact control file |
| WS1 | Sewn scalar product is not Haar; explicit positive PSD no-go | [WS1](WS1-SEWN-HAAR-OBSTRUCTION.md) | [Wire checks](wire_screening_checks.json) |
| WS2 | Selected links interact; true Wilson conditional multihit with conflict price | [WS2](WS2-ACTUAL-WILSON-MULTIHIT.md) | Same exact control file |
| WS3 | Repeated sources and both normalizations; exact representation filter with coherent budget | [WS3](WS3-COHERENT-BUDGET-AND-NORMALIZATION.md) | Same exact control file |
| CM01 | Tiny GF3 lower bound did not prove rarity; optimized actual-law upper bound | [CM01](CM01-ACTUAL-ALIGNMENT-RARITY.md) | [CM checks](CM01-CHECKS.json) |

Sources and trigger logs are retained separately for each chain:
[BC](BRIDGE-SOURCE-LEDGER.md), [BC tickets](ETD-TICKETS.json),
[RR](RR-SOURCES.md), [RR tickets](RR-EVENTS.json),
[WS](SOURCE-LEDGER.md), [WS tickets](TICKETS.json),
[CM](CM01-SOURCES.md), [CM trigger](CM01-TRIGGER.md).

## Reproduce

From this directory, using Python 3 without optimization:

```sh
python bridge_capacity_checks.py
python rr_relative_checks.py --output RR-CHECKS.json
python verify_wire_screening.py
python cm01_checks.py > CM01-CHECKS.json
python concurrent_law_checks.py --output CONCURRENT-ETD08-LAW-CHECKS.json
sha256sum -c SHA256SUMS
```

Acceptance uses integer/Fraction identities, rational intervals and
explicit tails. Decimal displays are not acceptance criteria. The RR
program's 118,256 successful assertions are finite checks, not a count
of theorems. No Monte Carlo simulation, Fable execution, Lean replay or
continuum certificate is reported. Published outputs are deterministic.
The fifth script checks the distinct stationary, thermal-row and reflected
pair laws. Its logarithmic entropy displays are explicitly diagnostic.
It is a reconciliation check, not an additional ETD cycle.

## Next gate

The concurrent LF1 construction now pays one exact fine-Wilson joint
representation. Keeping its actual skeleton and changing just one sign
to a fair bit gives a balanced reference. A proved same-condition layer
error bounded by kappa changes its entropy price by at most kappa/2.
The merged primary target is therefore the actual thermal-row average
of the cheapest-layer price, with a separate heat-trace bound. See
[CI1–CI5 and the invariant-bad-set repair](CONCURRENT-INTEGRATION.md).
Static backgrounds must be kept fixed with uniform bounds, or joined
using an explicitly constructed common operator and its own Perron law.

The complementary direct-form route is to
produce a fixed-physical-scale **actual** even/odd kernel, a positive
gauge-invariant h, and a local continuous-configuration occupation or
form certificate with

$$
\inf_{a,L,\,\text{required backgrounds}}
(d_h-\varepsilon_h)>0,
$$

or a same-exterior signed comparison stronger than the absolute envelope.
RR2/RR3 can pay local coarse/fine changes only after the actual marked
integration, prefactors and joint observable have been identified. WS3
records the separate relative odd/even transport budget. The indicated
center-odd comparison does not cover all center-even slow modes; full
physical spectral coverage, spatial extension and continuum matching
remain independent open obligations.
