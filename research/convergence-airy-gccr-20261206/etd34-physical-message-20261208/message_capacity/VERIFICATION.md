# MC packet execution and audit record

2026-12-08; Python3 with NumPy2.3.5 and SciPy1.17.0. Baseline258468b8b26108fbc62546e775164deda46e52c3. Deterministic random seed340812 is used for selected exact rational or finite coefficient cases; no Wilson Gibbs chain is generated.

## Actual command and result

From the repository root:

```bash
python research/convergence-airy-gccr-20261206/etd34-physical-message-20261208/message_capacity/checks.py
```

The task ran this command with stdout redirected to `checks.log` and stderr to `checks.stderr`. After the explicitly documented QR implementation repair below, the observed exit was0, `checks.json` reported PASS, and stderr was empty. The JSON records the exact executable SHA256 and dependency versions. No theorem or numerical tolerance was weakened between failure and pass.

## Evidence separated by type

| Item | Executed scope | Evidence category |
| --- | --- | --- |
| Thermal compressed multiplication |196 sector/field/degree matrices, degrees0–6, fields0.01–256 | NUMERICAL-DIAGNOSTIC |
| Entire-coefficient exponential moments |588 positive matrices, θ0.2/0.5/0.75 | NUMERICAL-DIAGNOSTIC |
| Quadrature resolution |256 versus512 nodes at largest tested field/degree; mean eigenvalue difference2.38e−12 | NUMERICAL-DIAGNOSTIC |
| Conditional source interference |15 full25×25 generalized eigenvalue checks;180 complex nonfactorized source vectors | NUMERICAL-DIAGNOSTIC |
| Four-dimensional private coloring |7,590 faces on4⁴,4×4×6×4 and5⁴ periodic geometries;8 colors on even lattices; greedy12 on5⁴ within proved19 bound | EXACT-FINITE-INCIDENCE |
| Six-staple action/Gram identity |96 rational unit-quaternion configurations; exact Fraction identity and positivity | EXACT-FINITE-IDENTITY |
| Inherited partition constants |18 independent-expression comparisons; largest absolute discrepancy1.82e−12 | NUMERICAL-DIAGNOSTIC, not a partition-function simulation |
| MC4 original geometry |Six distinct opposite links, one marked target face, all1,536 original faces retained;8 complete-action comparisons | Exact incidence with floating SU2 action; maximum discrepancy1.86e−13 |
| MC4 normalized entropy |18 continuous mixtures; chain-rule discrepancy1.07e−13, tilted class-half discrepancy3.34e−15 | NUMERICAL-DIAGNOSTIC |
| MC5 actual weighted capacity |35 complete angular-sector maximizations, degrees0–6, fields1–256 | NUMERICAL-DIAGNOSTIC |
| Matching growing degree |Four SU2 and four U1 radial calculations; convergence to the same explicit phase rate | NUMERICAL-DIAGNOSTIC |

The continuous matrix cases check arbitrary source coefficients via a full generalized eigenvalue bound in each tested finite parameter case. They do not rigorously enclose the quadrature error or certify untested parameters. The analytic proofs, not the numerical sweep, establish the displayed universal statements.

## Initial failure and repair

The first execution exited1 at the MC1 exponential-moment assertion; its raw traceback is retained as `initial-qr-tail.stderr`. A diagnostic inspection found, for example, an erroneous bound ratio361454.35 at degree1, angular sector0, h64, θ0.75, even though the polynomial Gram condition number was approximately1.22. At h256 the false ratios were much larger.

Cause: the first implementation obtained weighted orthonormal columns from a QR factorization, then multiplied their squared tail rows by `exp(θr)`. In a tail whose true weighted polynomial value is far below machine precision, the QR rows contain absolute roundoff of order machine epsilon. Reweighting those numerical residues exponentially amplifies noise. A well-conditioned finite Gram matrix does not prevent that rowwise failure.

Repair: retain the triangular coefficient transform from QR, re-evaluate the underlying **unweighted polynomial** at the quadrature nodes, and integrate it against the changed positive weight `w exp(−(1−θ)r)`. This evaluates the intended same polynomial quadratic form. After this change every original parameter/tolerance assertion passes. The largest actual MGF-to-bound ratio is0.9996322379861338. The proof, test domain and tolerance were unchanged.

A final source-location check also corrected the Markov paper pointer to **Theorem2.1**, Section2 steps(i)–(iv), equations(2.7)–(2.13), and Corollary3.1. An earlier draft misnamed the theorem number and the count of named proof steps. The corrected passages were reopened and read; this is a provenance correction, not a new event or proof change.

## Internal reviews and limits

Parent `/root` separately checked MC1–MC4's main algebra, source law, partition constants and counterexample scope, and then MC5's actual capacity, centered approximation and matching-order construction. The topology task separately checked six-opposite-link realizability, later cold-derived MC1, and checked MC3.8's64 factor and selected-link geometry, finding no blocker. This task read JR1/JR3 in full and supplied `AUDIT-JR3.md`. These same-team reviews are recorded without claiming external independent review or automatic proof promotion.

The actual fixed-project-prior occurrence of MC4's conditional example is not tested. The actual retained signed-cycle response is not simulated. No Lean kernel, interval arithmetic, full interacting Wilson Gibbs simulation, physical transfer-spectrum estimate, or continuum conclusion is asserted.
