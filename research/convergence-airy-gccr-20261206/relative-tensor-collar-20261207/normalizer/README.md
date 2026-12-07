# RN1–3: frame-invariant relative normalization and shared holonomy

Baseline cd345b45b030d20de2c8f64762bc9dc0a29a729c. Three new linked ETD returns; all physical gates OPEN.

- [RN1](RN1-ACTUAL-RANKONE.md): actual conditional shape integration can leave a large absolute tensor correction while a removable local relative sign costs exactly zero.
- [RN2](RN2-FRAME-SOURCE.md): cancel common tree masses in a source-correct frame; keep every chord and transformed boundary/source likelihood.
- [RN3](RN3-SHARED-HOLONOMY.md): a full-Haar shared-holonomy model has polynomially enhanced simultaneous center marks, excluding independent-loop multiplication.

[Event ledger](EVENT-LEDGER.json), [primary reads](SOURCES.json), [checks](RN-CHECKS.json).

Reproduce: `OPENBLAS_NUM_THREADS=1 python check_rn.py > RN-CHECKS.json`. Python standard library plus mpmath. Exact Fraction certificates cover all Haar moments with a rigorous Taylor remainder; high-beta quadrature is separately diagnostic. No Monte Carlo, physical probability claim, Lean run, or external-model review.
