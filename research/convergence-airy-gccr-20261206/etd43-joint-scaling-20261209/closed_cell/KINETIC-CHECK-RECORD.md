# CC3 / KB1 executed check record

2026-12-09. From the repository root, actually executed:

```bash
OPENBLAS_NUM_THREADS=1 python research/convergence-airy-gccr-20261206/etd43-joint-scaling-20261209/closed_cell/check_positive_kinetic.py > research/convergence-airy-gccr-20261206/etd43-joint-scaling-20261209/closed_cell/kinetic-checks.log 2> research/convergence-airy-gccr-20261206/etd43-joint-scaling-20261209/closed_cell/kinetic-checks.stderr
```

Exit0; stderr empty; status `ALL CHECKS PASS; NUMERICAL-DIAGNOSTIC`.
The JSON has no timestamp. Use `--out /tmp/kinetic-replay.json` to replay
without overwriting the frozen result.

| Check | Actual scope and result |
|---|---|
| Fractional character kernels |297 angle values, beta1,4,16 and alpha1/3,1/2,3/2; all larger than the floating-evaluated analytic character-tail majorant |
| Continuous SU(2) Haar convolution |12 integrals of q_(beta,1/2)*q_(beta,1/2); maximum absolute difference from original Wilson p_beta:8.970602038971265e-14 |
| Actual one-face physical bridge |Four original links, complete class-character formula,70 retained modes and128 radial Haar nodes; beta1,4 |
| Source variance identities |8 real/complex source cases; maximum discrepancy6.661338147750939e-16 |
| Bridge normalization |Maximum discrepancy8.881784197001252e-16 |

The beta4 fundamental coefficient illustrates the essential normalization:

`sqrt(c_1(4)) = 0.81120112633018427384`,

`c_1(8) = 0.81924941035562054258`,

`c_1(2) = 0.43312742672231175832`.

Thus the exact half convolution has not been mislabeled as a Wilson action
at a rescaled coupling. High-precision Bessel sums and continuous quadrature
are diagnostics, not interval enclosures. Hartman's primary ID theorem and
the analytic Fourier argument prove positivity. The test does not sample
the auxiliary clock law or the full four-dimensional Wilson model; it
does not establish a G-window third moment or a physical mass gap.
