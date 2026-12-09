# Executed checks, failures, corrections and scope

Date: 2026-12-09. Analytic status: **PROVED-DRAFT**. All checks are finite evidence for the statements actually specified; no complete four-dimensional spectrum or Gibbs simulation is claimed.

## Main replay command

```bash
python research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/interface_compression/checks.py > research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/interface_compression/check.stdout.json 2> research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/interface_compression/check.stderr.txt
```

Observed final exit: **0**. JSON status: **PASS**. Standard error: **0 bytes**. The script writes the same JSON to `CHECKS.json`; its own SHA-256 is embedded in the report. Python dependencies actually imported: SymPy 1.14.0, NumPy was available but is not needed by the checker, mpmath 1.3.0. Numerical diagnostics use 70 decimal digits.

Final exact assertions: **36,773**. Separately labelled numerical assertions: **159**. A count is an executed assertion, not an independent theorem, original lattice sample, or ETD cycle.

| Area | Exact scope | Not claimed |
|---|---|---|
| IC1 | Rational Bell projectors, partial transpose, cone-distance witness/upper approximation for D=2,3,4,5; original plaquette spin incidence. | A lower bound on c/lambda0 uniform in refinement. |
| IC2 | Sharp signed Bell factorization; eight noncommuting rational coefficient transformations and Schur/row/column LMIs; actual finite tensor norm consequences. | Certified infinite half-block residual for the target lattice. |
| IC3 | Rational noncommuting projectors, operator union inequality, common feature sandwiches and odd-time insertion; explicit failure of constant one and old support preservation. | Simultaneous arbitrary-cut rank. |
| IC4 | Stochastic recoupling and detailed balance, positive Turán series coefficients, tent energies/off-diagonal lower bounds, 12 rational complete-operator ratio evaluations. | A numerical diagonalization with an unpaid high-spin tail, or an actual exterior occupation law. |
| IC5 | 36 original three-torus incidence enumerations, SU(2) fusion/Jensen/shared-edge budgets, actual four-fundamental Gauss noncommutation, exact radical-bound direction regression. | Full4D probability or spectral data. |
| IC6 | Six-fundamental exact Gauss projector (rank five), Casimir/commutation/complement/projector identities, nine exact operator realignment ranks, three original-lattice laminar face-union checks. | Numerical full-lattice tensor contraction or physical-time uniform rank/norm bound. |

The 159 high-precision checks are explicitly tagged `DIAGNOSTIC_` in the JSON. They concern Bessel window inequalities, the entropy sum/tail comparison and Fenchel values. They are not outward-rounded interval certificates. The 12 IC4 displayed slow-mode bounds are exact rational evaluations of an analytic theorem; their printed decimals are for orientation only.

## Observed fixes and replay history

1. The initial main program completed with exit zero. After adding the IC5 radical-direction regression, the pre-IC6 run passed 36,484 exact assertions and 159 numerical diagnostics.
2. Same-team reviewer `physical_time` found a real certification-direction error in the prose after IC5 (6). Since `Phi*` contains minus twice a square root, a **lower** radical bound yields an **upper** conjugate bound and thus a **lower** dual cost. The previous upper-radical wording was wrong. It was corrected, and the exact beta=1, y=1/2 regression explicitly rejects the wrong direction.
3. `signed_transport` checked IC2 and requested compactness of B in the spectral adapter. The hypothesis is now explicit; actual bounded feature sandwiches satisfy it. No inequality changed.
4. `physical_time` clarified that IC5's eta must be the combined crossing-half-multiplier error. The text now states `eta=1-(1-epsilon)^c_cross<=c_cross epsilon` for a common per-face error.
5. Incoming ETD37 forced withdrawal of IC5's event count. IC6 was then derived for a genuine remaining support/rank obstruction, and the checker was extended rather than relabelled. The final IC1–IC6 run passed 36,773 exact plus 159 diagnostic assertions, exit zero and empty stderr.
6. The IC6 exponent formatting and separate local-projector/rank symbols were clarified after review. A first text patch failed to match its target and made no change; a corrected patch applied. These edits did not alter the checker or mathematics.
7. Final prepublication intake `da43e85e6c456b289f5b06a260bd3ed579876578` contains the duplicate ETD38 SC3 laminar theorem. IC6 credit was withdrawn; the final stream count is four. The frozen checker and output bytes remain unchanged: their `late_integration` field describes the earlier `1bdbe96` execution snapshot, not the final event-credit decision. The authoritative final count is in `EVENT-LEDGER.json` and `FINAL-LATE-INTAKE-ETD38.md`. All exact/numerical evidence remains valid, and no new test or event was added to fill the shortfall.

No mathematical tolerance was relaxed. Failed URL reads and a guessed incoming file path are not treated as proof evidence; successful retrieval scopes are in `SOURCES.md`.

## Received and performed reviews

- `signed_transport/REVIEW-IC2.md`: same-team scoped review of complex coefficient indices, row/column factorization, rational LMI and normalization prices. Compactness clarified as above.
- `physical_time/REVIEW-IC4-IC5.md`: same-team reconstruction of the full charged-square proof and charge rank/tail proof; radical correction preserved.
- `physical_time/REVIEW-IC6.md`: same-team complement localization, common support and joint magnetic rank/error review. Root also separately read IC6 and reported no blocking defect.
- This stream's [L2/L4/L5 review](REVIEW-SOURCE-OCCUPATION.md) and [637 exact constant checks](REVIEW-SOURCE-OCCUPATION.json) add zero events.

These are scoped same-team checks, not independent external-model audits, human peer review, or formal proof verification. The final actual signed retained-half-block norm, neutral and all-electric physical matching, spatial extension and continuum gate remain OPEN.
