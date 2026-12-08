# Executed finite controls

Execution date: 2026-12-08. Command, from this directory:

```sh
python checks.py > checks.log 2>&1
```

Final result: exit code 0, `ALL HOLONOMY CHECKS PASS`.
Python 3.12.16; NumPy 2.3.5; SciPy 1.17.0. Exact rational inputs use seed
301208. The executable SHA-256 is recorded in `CHECKS.json` and `checks.log`.

The first successful run was repeated after correcting the report format:
underflowing series-tail bounds now appear as their finite base-10 logarithms,
and the one-step bias deficit is displayed separately when subtraction rounds
the bias itself to one. The second execution is a reporting rerun, not a new
experiment or ETD cycle.

## What ran

| Control | Extent | Result / maximum absolute discrepancy |
| --- | --- | --- |
| Exact rational quaternion support identity | 80 pairs | All exact equalities |
| Exact rational traceless-anchor center flip | 80 inputs | All exact equalities |
| Exact rational common-gauge commutator covariance | 80 triples | All exact equalities |
| Exact rational Fricke commutator identity | 80 pairs | All exact equalities |
| H1 conditional Schur full matrix quadrature | 4 anchor angles × 4 representation dimensions | `2.17e-15` |
| H1 even representation envelope diagnostic | 151 angle points; dimensions 2,4,...,400 | All finite grid inequalities |
| H2 two-orbit trace-interval character moments | 4 anchor pairs × 32 dimensions | `3.06e-14` |
| H3 four-anchor Fourier/source controls | 4 backgrounds, 4096 modes; 28 terminal weight quadratures | Passed explicit analytic envelopes |
| H3 independent closed cubic versus Fourier formula | Equal-anchor cases, interior grid | `3.68e-8`, below the full omitted-tail budget |
| H4 SU(2) heat fiber versus S2 heat expansion | 5 times × 5 axis positions | `8.89e-16` |
| H5 exact Wilson-axis character moments | 6 couplings × degrees 0,...,16 | `1.14e-13` |
| H5 Wilson U(1) fiber integral | 6 couplings × 5 axis positions | `1.43e-13` |

Counts in different rows are intentionally not added into a claim of
independent probabilistic trials. The exact rational rows are evaluated with
Python `Fraction`; they are finite algebra controls, not a proof assistant.
The continuous rows use deterministic quadrature and double arithmetic,
not interacting Wilson sampling.

## Analytic bounds versus numerical observations

For four anchors with `|Re Q_j|<=0.1` and K=5, H3 proves

```text
even density lower bound = 0.7615543820669628...
odd density upper bound  = 0.07301520253035405...
all-common-source bias   <= 0.09587654440669201...
```

These constants are evaluations of the proved formulas. The largest sampled
pointwise ratio over the four diagnostic backgrounds was about 0.03522;
this smaller number is not used as a theorem. The 4096-mode full tail budget
is at most 0.00024910. The closed cubic comparison provides a second route
to a finite diagnostic and is not substituted for H3's proof.

For finite heat laws, the sharp trace-zero source contrasts at
t=0.05,0.1,0.25,0.5,1 were approximately

```text
0.9998926304, 0.9650236570, 0.4010779871, 0.0549452290, 0.0010063879.
```

The positive degree-64 omitted tail is never declared zero. Its base-10
logarithmic upper bound ranges from about -370.51 to -7450.38, which is why
direct double evaluation would underflow.

For Wilson couplings beta=0.25,1,4,16,64,256, the prescribed chain lengths
were N=9,14,35,118,451,1782. All use the same conservative analytic envelope

```text
orbital density error <= 0.002934462399035287...
four-chain all-common-source bias <= 0.10749292299417035... < 0.108.
```

The actual Bessel partial sums are far smaller for these examples. Their
remaining positive tails are bounded analytically by H5.6 and recorded in
logarithmic form. At beta=64 and 256 the one-step bias rounds to 1 in double
precision, but the report preserves its positive deficits, approximately
`6.42e-27` and `5.30e-110`. The theorem always has bias less than 1 at finite
beta; a rounded value does not prove exact saturation.

## What these controls establish

The executable catches normalization, center-parity, factor-of-four heat-time,
matrix-representation, Bessel-index and tail-budget mistakes in the stated
finite constructions. The all-spin and arbitrary-source conclusions come
from the proofs in H1–H5, not from a finite grid. No diagnostic controls
the occupation of anchors, the actual conditional correlations between
four bands, the integrated side-weight price, or the physical continuum
spectrum. Those costs remain in the H5 embedding contract.
