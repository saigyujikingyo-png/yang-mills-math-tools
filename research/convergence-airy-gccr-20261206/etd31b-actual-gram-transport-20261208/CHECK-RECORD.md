# ETD31B executed check record

Date: 2026-12-08. Final aggregate command:

```bash
python run_checks.py
```

The runner fixes `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1` and disables
bytecode output. Python3.12.16, NumPy2.3.5, SciPy1.17.0 were observed. All six
final programs returned exit code0, emitted a directly parseable complete JSON
object with status PASS, and had empty stderr. The exact scripts, results,
stdout/stderr, hashes and observed run durations are in REPLAY.json.

## Scope and representative executed counts

| Program | What was actually checked | Evidence distinction |
| --- | --- | --- |
| local_input/local_checks.py | 107472 original-face incidences on four tori; 100 actual conditional-action identities; 301 Bessel concentrations; 3000 PSD cases; 21 independent Haar quadratures; 2000 quaternion/anchor controls | Integer incidence, ordinary floating algebra and continuous quadrature; maximal normalized quadrature discrepancy1.36e-14 |
| local_input/gram_checks.py | A separate107472-face incidence check for the four-private-link geometry; 400 conditional-action identities; 6000 pointwise response bounds; 5000 affine moment and2000 pair moment cases;1000 conditional first moments | These two incidence counts refer to different private-link geometries on the same tori; not twice as many distinct lattices. Report distinguishes the preliminary shrinking probability bound from the final analytic1/16 |
| row_reserve/checks.py | 60 positive rational kernels and720 power/source cases;600 flow cases;40 balanced lifts;64 capacity programs;2661 exact excess cuts;6 rare traps;4 center-channel controls | Fraction computations separated from floating matrices and linear programs; no Wilson-law occupation inferred from these models |
| relative_capacity/checks.py | 680 exact cut expectations;1360 exact branch states;1000 SO4 identities;720 based paths;3072 original faces;1500 nonlinear edge controls;9 connection spectra;8 Haar quadratures | Exact finite combinatorics separated from ordinary floating algebra/eigensolvers; largest recorded matrix-form discrepancy7.96e-13 |
| quotient_transport/checks.py | 90 rational laws;16 random4^4 proposal/action/gauge checks and12 flat controls;1200 inherited-orientation checks;2000 word-density ratios;80 actual-residual algebra cases;140 word differential points | QT3 is inherited and adds zero cycles. Largest proposal action discrepancy3.38e-14; finite-difference derivative discrepancy1.35e-10 is a floating diagnostic |
| global_adjoint/checks.py | 840 axis partitions;24 rectangular grids/200 boxes;24 exact conditional-exterior mixtures;4 confidence choices;16 connections/48 vector fields including minimizers; explicit slice-zero-mode control | Tests the new coverage/path risks. Loop-telescoping discrepancy1.57e-15; gauge-energy discrepancy2.27e-13 |

The global energy diagnostic uses small OPEN boxes for the deterministic path
lemma; it does not claim they are periodic Wilson lattices satisfying the
probability theorem's minimum-side hypothesis. The rectangular partition and
actual periodic-private-link checks have their own stated domains. Random
quaternions and independent reference draws are algebraic inputs, not Gibbs
samples from the interacting four-dimensional Wilson ensemble.

## Failures and repairs retained

The initial aggregate replay marked the quotient job FAILED because it emitted
five progress lines before its PASS JSON. Exit code was zero and all numerical
assertions had passed, but the complete stdout was not a JSON document. The
initial aggregate report, original quotient stdout and original checker are in
replay_history. The final checker emits only JSON; no assertion or tolerance
was relaxed. The quotient folder retains its original and first post-fix logs
with the interrupted-run provenance explicitly distinguished.

The row chain also records a transient parenthesis SyntaxError during module
construction; it was fixed before the successful complete checker run. No
mathematical counterexample was hidden by either code-format repair. Source
scope and inherited-result deduplication corrections are in REVIEW.md and
quotient_transport/PUBLICATION-CORRECTIONS.md.

## What PASS means

PASS supports the stated finite formulas and implementation checks. The written
analytic arguments carry the all-parameter theorems. There is no interval proof,
Lean execution, external independent-model peer review, full interacting Wilson
Gibbs production, or continuum/spectral matching certificate in this packet.
Concurrent ASR20/ETD30B/ETD31/ETD32 suites were not replayed by this packet.

SHA256SUMS describes the publication snapshot. Re-running preserves input
scripts but updates REPLAY.json durations; elapsed times need not be byte
identical. Platform floating details may differ within the checkers' explicit
tolerances. Exact arithmetic cases do not use such a tolerance.
