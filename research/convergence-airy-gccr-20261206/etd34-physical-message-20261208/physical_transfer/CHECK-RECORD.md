# Check record and evidence boundaries

Final author replay: **2026-12-08 23:18:37–23:18:39 UTC**, exit **0**, parseable JSON status **PASS**, empty stderr. Exact timestamp, command and hashes are in [REPLAY.json](REPLAY.json); complete stdout is [checks.json](checks.json), with the combined run record in [checks.log](checks.log).

`checks.py` SHA256 before and after replay:

`0c116f611e7c508d87df42839ceb01df674cb43d8b9e7ff0ffecc3062e49b06a`

Environment: Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, mpmath 1.3.0. No random sampling is used. A subsequent root replay is separate evidence; it is not claimed here before receipt.

## Exact finite arithmetic

| Check | Count / outcome | Scope |
|---|---:|---|
| S3 normalized monomial recurrence | 355 exact identities | Rational arithmetic |
| Character orthogonality | 256 exact inner products | Full SU2 characters on one holonomy |
| Generated polynomial modes | 270 exact vanishing statements | Degree closure, not full target matrix computation |
| SU2 vertex admissibility | 269 admissible tuples checked | Four-valent fusion control; general inequality proved analytically |
| Non-Abelian bridge | Invariant multiplicity of (1,1,2) equals 1 | Refutes scalar conserved-flow substitution |
| Compression order | Difference inertia (1,1,0) | Refutes A-PAP positive without a special sandwich |
| Physical Z2 Schur control | Inertia (1,6,0), certified q<=1/20 | Cube with 12 edges, 32 gauge-invariant modes, both retained center sectors |

The finite Z2 certificate uses exact Fraction matrices and an exact rational congruence/inertia algorithm. Its scalar high-block bound is paid. Its floating actual ratio 0.00400184317719611 is an extra diagnostic, not the source of the certificate. It is not a certificate for the original SU2 three-dimensional spatial lattice.

## Floating continuous-group and matrix diagnostics

| Check | Count / outcome | Precision boundary |
|---|---:|---|
| Five-neighbor Bessel balancing | 15,620, maximum sampled ratio 1.0000000000000002 | Ordinary floating arithmetic |
| Magnetic cross-ratio cancellation | 256, maximum error 8.92e-16 | Finite control |
| Continuous SU2 plaquette-loop physical matrix | 6 couplings, 60 reference modes | Retains all four kinetic links and original one-plaquette magnetic factor |
| Exact-residual Schur diagnostic | 36 cutoff cases, 30 successful margins | Ordinary floating; no interval promotion |
| Paid polynomial matrix allowance | 36 matrix cases | All polynomial-generated modes included |
| Positive polynomial envelope | 1,212 point values | Maximum normalized excess 2.01e-15 |

Worst relative numerical Loewner residuals were -8.77e-15 for the original magnetic variance control and -1.35e-37 for the polynomial allowance. Negative roundoff at these levels is not counted as a mathematical violation or as a validated interval bound.

The SU2 control graph is a single plaquette loop, not the target growing cubic three-dimensional spatial slice. The displayed positive tail bounds e^beta c_60(beta)^4 range from roughly 7.05e-480 to 3.25e-130. They are evaluated as high-precision numerical strings, not silently rounded to zero, and are not outward-rounded interval enclosures. Ordinary finite-matrix diagonalization is still diagnostic even when an analytic omitted-tail formula is displayed.

## Repairs and failed invocations retained

1. The initial script invocation failed with a Python syntax error from one unmatched closing parenthesis. The extra parenthesis was removed. No mathematical tolerance was changed to obtain the first completed PASS.
2. During the later polynomial extension, one tool invocation used a mistyped nonexistent working directory and failed before any process started. The same script was then run from the correct directory.
3. The first successful numerical report had floating underflow in very small positive tails and rounded tanh values. Reporting was repaired to use mpmath numerical strings for the positive tail and the stable expression 2/(exp(8 beta)+1) for 1-tanh(4 beta). This changes reporting, not the analytic bound.
4. A concrete residual risk in PT5 was addressed by adding 36 actual polynomial matrix-allowance checks and 1,212 pointwise envelope checks. The final replay includes them. This addition is verification of PT5, not an extra ETD event.
5. Root's same-model audit required a computability qualification for executable interval termination. PT5 now states existence for arbitrary positive real coupling and algorithmic termination only for positive computable coupling supplied with certified enclosures.

No test result establishes a refinement-uniform physical gap, no full interacting Wilson Gibbs samples were drawn, and no Lean or external independent-model review was executed.


## PT6 pin-specific final author replay

The new null-set restriction event has its own immutable checker `pin_checks.py`, leaving the earlier `checks.py` replay bytes intact. Final execution started 2026-12-08T23:33:18.891108+00:00 and finished 2026-12-08T23:33:20.043320+00:00: exit 0, JSON PASS, empty stderr True. Script SHA256 before and after: `e5668efcf190d0905e312ba89c6667a756d1ddf0bcc2aad8e45cc8aa3a14ab73`. Complete numerical output and run record are in `pin_checks.json`, `PIN-REPLAY.json` and `pin_checks.log`.

Four exact rational Z2 physical positive-kernel restriction tests passed with difference inertias (32,0,0), (16,0,0), (8,0,0) and (4,0,0). Forty-one character values verify the exact n+1 pin alias. Twelve continuous SU2 four-link-cycle cases check the unbounded pin amplification, 36 fractional-tail comparisons pass, nine geometric H_theta price checks pass, and 17 optimized formulas agree. Twenty-seven evaluations compare sufficient operator-tail prices on the original 4^3 spatial geometry; they do not compute that lattice's low spectrum.

All continuous PT6 evaluations use 70-digit mpmath arithmetic and a displayed geometric analytic series-tail expression, without outward-rounded interval enclosures. The finite Z2 inequalities use Fraction congruence/inertia exactly. No PT6 test tolerance was loosened and its first executed script run passed.

The newly received exact baseline sector-weight proof required a separate evidence correction: PT2 is fully inherited and now counts zero. The genuine PT6 trigger was recorded before its primary-proof retrieval and its new restricted-tail return. The final counted IDs are PT1, PT3, PT4, PT5 and PT6.
