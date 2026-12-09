# Executed checks and their limits

Date: 2026-12-09. Every program below was actually executed by its author
and replayed unchanged by the root into a separate directory. The root
replay used `OPENBLAS_NUM_THREADS=1`; all five commands exited zero and
all stderr files were empty. Exact finite arithmetic and floating
continuous-group diagnostics remain distinct.

| Program | Actual checks | Evidence level |
|---|---|---|
| `root/check_kinetic.py` | Exact symbolic cube-sum and Gaussian moments/calibration; 42 sixty-digit Bessel barriers; 210 complete-product examples; 7 continuous one-face Wilson/heat eigensolves, beta16–1024 | Exact algebra plus floating Bessel/spectral diagnostics. Analytic omitted tails were numerically evaluated; no outward rounding or certified beta threshold |
| `propagator_band/check_propagator_band.py` | 3,569 Fraction assertion groups; 2,768 Fejér/shift diagnostics; 36 actual continuous one-face power/filter cases; exact negative minor `-2225/11664` | Exact finite coefficient algebra and floating operator comparisons. No target4D spectrum |
| `local_nongaussian/checks.py --quick` | 6 exact Gaussian-moment coefficients; 8,448 exact original face incidences; 5,950 Newman grid points; 15 radial integrals including zero field; 6 sixty-digit precision-optimized affinities | Original geometry and finite algebra exact; integration and numerical optimization diagnostic. Uniform theorems are proved analytically |
| `closed_cell/check_closed_cube.py` | 1,200 original twelve-link cube configurations with all six face words and local gauge transformations; exact integer-quaternion generator contraction; 4 Sobol Haar bulk checks; 4 sixty-five-digit positive endpoint integrals | Exact generator identity, floating original-geometry and integration checks. Sobol samples are quadrature nodes, not Gibbs samples |
| `closed_cell/check_positive_kinetic.py` | 297 fractional-kernel angle values; 12 continuous Haar convolutions; 8 real/complex one-face physical-source bridge identities | Floating continuous-group diagnostics; not a numerical proof of infinite divisibility, a sampled Hartman–Watson law, or an interval certificate |

The cube geometry's largest observed local-gauge face discrepancy was
`1.5543122344752192e-15`. The bulk Sobol/Ward comparisons have finite
integration error (about 0.9% at worst in the reported cases); they are not
presented as high-precision identities. The exact Ward identity is analytic.
The positive-half-kernel convolution checks had maximum absolute error
`8.970602038971265e-14`; the source-variance identities had maximum error
`6.661338147750939e-16`.

## Frozen root replay

The exact commands, program hashes, initial/replay result hashes, exit
codes and differing entries are in [REPLAY.json](REPLAY.json). Files in
`validation/replay/` contain the unchanged copied programs and complete
fresh outputs; author outputs remain in their original stream directories.

Four of the five result JSON files are byte-identical. KT's replay has
three numerical differences at beta512: one `q_w` value changes by
`1.214306433183765e-16`; its two scaled logarithms change by at most
`2.1591617382910044e-12`. The initial KT solve used default BLAS threading;
the replay fixed one thread. All exact fields and all other values agree,
and all original assertions pass. This is disclosed floating reproducibility
within `1e-10`, **not** a claim of byte-identical KT output or an interval proof.

Each stream's `SHA256SUMS` records its frozen local packet. The round
manifest covers the complete deliverable, including the main report,
root replay, reviews and intake. No numeric result is regenerated merely
to conceal a difference.

## Scope of verification

Same-model separate proof reads are listed in [REVIEW.md](REVIEW.md).
Five numerical replays do not prove uniformity over representations,
volume or physical time. Those conclusions depend on the displayed
analytic arguments and their inherited hypotheses. No external-model
audit, Lean run, full interacting4D Gibbs sampling or target4D interval
spectrum was performed. Incoming ETD42/ETD43/ETD44 programs were not rerun
in this packet and their check counts are not included above.
