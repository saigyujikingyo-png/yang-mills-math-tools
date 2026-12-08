# ETD30-WORD-FIBER — execution and evidence record

Date: 2026-12-08. The coordinator replayed all eight final mathematical
checkers after the internal analytic reviews and presentation repairs.
The authoritative process metadata is [CHECKS.json](CHECKS.json).

## Actual replay

- Start: `2026-12-08T21:39:46.688011+00:00`.
- Finish: `2026-12-08T21:39:55.829298+00:00`.
- Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Linux x86_64.
- Four independent subprocesses at most; BLAS/OpenMP/MKL threads set to one.
- Eight exit codes zero; eight stderr files empty; all eight source hashes
  unchanged during execution. Runner status **PASS**.

The logs are retained byte for byte in `replay/`. Some programs print
multiple JSON objects or a suite-specific `result` field, so a null
`parsed_status` in CHECKS.json does not mean failure. Exit codes, assertions
and complete original stdout are retained; no inferred or invented run
status is substituted for the process record.

## What the programs actually check

| Program | Exact / finite evidence | Floating / continuous evidence and limits |
|---|---|---|
| `angle_pairing_checks.py` | 12 Chebyshev identities; 60 reflection moments; the rational directional coefficient 1/16 | 75 reflected terminals, 80 character cases, 24 conditional densities, seven coupled moments, seven correlated terminals, 25 directional terminals and 1,200 quaternion identities. Largest listed density residual 1.43e-13. |
| `angle_occupation_checks.py` | 16,191 rational piecewise comparisons; 63 sharp intervals; 513 exceptional-angle symmetry checks | 40 angular terminals, nine sphere normalizers, 16 Fisher terminals, 1,600 transported quaternion identities, 40 conditional-marginal integrals and 12 smooth full-law cases. These are explicit group/sphere laws, not Wilson Gibbs samples. |
| `weighted_word_checks.py` | 48 representation dimensions and exact free-word/character calculations | 120 quadrature comparisons, maximum 4.55e-14; 262,144 independent Haar triples for 24 diagnostic moments, maximum 2.43 standard errors; 1,536 word-fiber identities; 25 terminal controls. Monte Carlo is diagnostic only. |
| `word_continuation_checks.py` | Eight rational source-matrix LDL certificates; nine exact concentrating-source sums through N=256; b1=9/46, b2=625/2252 | Fundamental B/A errors below 4.40e-14/5.60e-15; exact/continuous source-bias difference below 1.20e-14; finite source blocks and a stabilized N=10^6 asymptotic diagnostic. No interval certification of that numerical tail. |
| `word_geometry_checks.py` | 2,048 F2 closure checks; 16 finite torus cases; 6,144 flat plaquettes | 32 private-plane and four private-link action comparisons, 58,368 face evaluations with maximum 9.10e-13; 2,000 quaternion inequalities; five moment integrals and seven auxiliary-handle controls. |
| `seam_kernel_checks.py` | On the 4^4 torus: 192 private links, 480 two-private and 48 four-private faces, all six twist stacks covered; the exact geometry formulas are derived in the proof | 30,720 face/network comparisons; 96 arbitrary-exterior coordinate checks; 1,600 all-label action identities, maximum 9.10e-13; 100 Stokes controls, full-rank word Jacobian, sharp collective action loss 96 and zero-loss control, 50 general-exterior comparisons. Seven fixed-geometry and five refinement rows evaluate proved bounds, not high-dimensional partition functions. |
| `direct_signed_checks.py` | 261 spectral-measure cases, 2,040 envelope inequalities, 1,617 Hermite-majorant points and 2,349 moment-error cases with rational arithmetic | 96 chains / 384 positive lifted kernels and 48 continuous SU(2)/U(1) quadratures. Finite models do not supply actual four-dimensional Wilson moments. |
| `direct_continuation_checks.py` | The uncertain nonorthogonal certificate with integer-certified rational square-root bounds; 1,024 invisible-mode identities; a separate exact rational lower certificate for a smooth positive hidden-mode kernel | 72 matrix chains / 240 nonorthogonal blocks and 140 low-source overlap checks are floating diagnostics. The smooth hidden-mode lower certificate uses an analytic inequality plus exact rational parameters, not a truncated numerical eigensolver. Matrix examples certify those specified finite laws only. |

Counts describe heterogeneous checks and are intentionally not summed into
a misleading single number. An exact finite check corroborates a named
identity; it is not a proof over all geometry/coupling/source parameters.
The general arguments are in the eight mathematical manuscripts.

## Scope of validation

The coordinator and three same-model tasks performed independently assigned
derivations and scoped cross-reviews. The shared Haar-word discovery is
counted once. The angle-density proof, Gram countermodel, integrated-kernel
separation and source-matrix constants received analytic cross-checks.
Corrections and exact scope are recorded in
[CONCURRENT-INTEGRATION.md](CONCURRENT-INTEGRATION.md).

There was no independent external-model or human peer review, Lean kernel
execution, full Wilson Gibbs chain, continuum extrapolation, or independent
reproof of the inherited ETD11 reflection-positive tail. The checks are not
a mathematical certificate for the physical mass gap.

The replay, review, publication and receipt of concurrent packets add **zero**
ETD events. The twenty substantive events are listed separately in
[EVENT-LEDGER.json](EVENT-LEDGER.json).
