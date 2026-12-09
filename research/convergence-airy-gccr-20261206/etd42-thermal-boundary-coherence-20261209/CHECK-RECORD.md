# Actual checks and their evidentiary limits

## Full continuous theta: exact accepting arithmetic

`boundary_dressed/theta_certificate.py` was run unchanged at beta/R = 4/6,
8/8, 16/12, with the fixed rational seed files. Every case accepts the exact
rational target lambda1/lambda0 < 1/10 after the infinite positive kinetic
tail. Upward decimal bounds are 0.062762388, 0.059440290, 0.058242877.
Each uses 130-bit outward integer intervals, 91-term Bessel and magnetic
series with explicit remainders, exact 6j data and an infinite-operator
deflation bound. There is no floating acceptance or assumed eigenvector.

The separate exact algebra program checks 140 independent probability-Haar
Euler-beta norms, 140 actual differential Casimir identities, 49 complete
characteristic polynomials and 49 independent 6j recoupling blocks.
Seven continuous finite-beta spectral diagnostics and three cutoff/quadrature
refinements are floating evidence only, with maximal retained dimensions
70,210 and 102,510 respectively. They do not sample a four-dimensional Gibbs
measure. The three parameter certificates count one research return, BD3.

## Other exact and diagnostic checks

| Stream | Executed checks | Scope |
|---|---|---|
| BC | 12 complex singlet/marginal identities; 24 correlated charge laws with 240 rank inequalities; 9 exact parity pinches; 24 phase cases and 12 Ritz matrices; 6 original torus geometries with 154 switches/6,370 witness signs; 120 rational quaternion cases | Finite exact algebra and geometry, not proof of the inherited Wilson occupation hypothesis |
| BC controls | 9 continuous SU2 magnetic cells; 3 U1 cells; 5 exact massive squeezed Gaussian cases | Floating cell spectra versus exact Gaussian sums; tiny phase values below the stated precision are not fitted exponents |
| BW1/BW2 | 12 coefficient families; 3,644 exact Jackson Gram entries; 3,644 shifted Fejer entries; 3,072 double-commutator entries; 5 actual continuous SU2 cells /27 bands | Exact finite coefficient checks and floating actual-Haar magnetic diagnostics |
| BW3 | 16 limiting half-line kernel diagnostics at two quadrature orders; independent review 12 symbolic identities and 2 high-precision polar integrals | Confirms analytic constants; no interval cold spectrum |
| BW4 | 77 exact recurrences, 77 independent Haar norms, 77 angular comparisons; 84 continuous angular/band rows; 18 collective-limit diagnostics | Tests the new complete-angular comparison; infinite direct sum and retained bridge theorem are proved analytically |
| IR | 316 exact rational identities/inequalities; 32 full cold mode products; 5 truncated mesoscopic cases with paid analytic-tail formulas; 12 massive controls; 11,011 scalar sinc samples; 8 full rational trials; 12 independent scalar quadratures; 24 polynomial controls | Exact finite algebra plus ordinary floating transcendental evaluation; no finite-beta growing-torus certificate |

Counts above describe what the code actually checks. They are not independent
theorems, independent models, ETD cycles or Wilson configurations. All source
code, fixed inputs, result JSON and stdout/stderr are retained in their stream.

## Frozen replay

The parent copied nine distinct source programs unchanged into isolated new
directories and executed twelve parameter/variant commands. Every final run
exited zero, had empty stderr, and reproduced its expected JSON byte for byte.
The complete source-copy hashes and output comparisons are in REPLAY.json;
individual execution logs are under validation/replay_logs. The replay driver
is validation/replay_frozen.py. Same-environment byte equality is an execution
and provenance check, not independent mathematical verification.

## Corrections preserved rather than hidden

1. The IR truncated large-L diagnostic originally called an unpaid partial
   expression `deflation_upper`. The BC reviewer found that the omitted-mode
   tail must be paid. The final expression includes both overlap and Rayleigh
   product tails; the old expression is retained as a partial diagnostic.
   The IR2 lower-bound direction and IR3/IR5 analytic proofs were unaffected.
2. The BC complex right marginal was originally represented by its transpose.
   This did not change the tested phase invariance, but the final checker now
   uses the original ket-basis marginal `T.T @ conjugate(T)`. The corrected
   final code was replayed anew; its hashes replace the earlier replay in the
   accepted set. Twenty-four phase cases and twelve Ritz matrices are now
   labeled separately.
3. BD's earlier Gaussian seed was replaced by the explicit positive outer-loop
   seed before the final interval runs. This improves the three certificate
   numbers without changing the acceptance theorem. No failed arithmetic
   assertion was loosened to obtain acceptance.
4. IR records its earlier underflow handling and finite-size diagnostic
   tolerance correction in its own CHECKS.md. These remain visible.

No external different-model audit, Lean kernel run, target4D interval spectrum
or full interacting four-dimensional Wilson Gibbs sampling occurred.
