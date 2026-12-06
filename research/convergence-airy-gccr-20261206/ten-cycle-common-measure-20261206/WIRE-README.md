# Same-measure wire-screening workstream: three genuine ETD cycles

Baseline `15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9`; date 2026-12-06. No repository modification or publication was performed by this workstream.

| Cycle | Trigger | Return to the same physical gate |
|---|---|---|
| WS1 | Haar orthogonality was being applied to a sewn quadratic form | Exact strictly positive, center-symmetric PSD kernel family makes normalized odd quadratic forms tend to one. PSD alone cannot protect a Haar factor |
| WS2 | Need the extra structure of the actual Wilson exterior, while selected links interact | Exact conditional multihit bound for single-use, plaquette-disjoint source links; a 19-color conflict price yields $q_\omega\le R_4(6\beta)^{\lceil M_1/19\rceil}$ |
| WS3 | Repeated coherent wires and annealed normalization invalidate a direct extension | Exact bounded-odd source countercontrol, representation-weighted conditional filter, and explicit separation of exterior $q$ from normalized sewn probabilities and odd/even ratios |

Read [WS1](WS1-SEWN-HAAR-OBSTRUCTION.md), [WS2](WS2-ACTUAL-WILSON-MULTIHIT.md), [WS3](WS3-COHERENT-BUDGET-AND-NORMALIZATION.md), and [the source ledger](SOURCE-LEDGER.md). [TICKETS.json](TICKETS.json) records the distinct actual obstacles and returns. Run `python verify_wire_screening.py`; [wire_screening_checks.json](wire_screening_checks.json) is its exact acceptance record. It uses standard library only and makes no ensemble simulation claim.

The physically relevant output is a **local same-exterior estimate with a precise remaining gate**: repeated-link coherent budgets and an actual odd/even relative comparison must both be paid. No non-Abelian refinement-uniform screening or physical mass gap has been proved here. The U(1) control remains explicit.

[CM01-INDEPENDENT-REVIEW.md](CM01-INDEPENDENT-REVIEW.md) separately reviews the root agent's tenth cycle. It is not counted among these three cycles.
