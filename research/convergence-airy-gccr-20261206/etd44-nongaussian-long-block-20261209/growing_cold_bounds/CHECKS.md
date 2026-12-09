# Verification record — ETD43-GC

Status: PASS for the scoped checks below. Date: 2026-12-09.

## Frozen command and environment

Working directory: growing_cold_bounds.

    env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check_gc.py --output gc_checks.json > checks.log 2> checks.stderr.log

Python dependencies used: NumPy 2.3.5, SciPy 1.17.0, SymPy 1.14.0. The primary execution exited zero and stderr was empty. The JSON contains no execution timestamp. A parent replay can write to a separate path and compare bytes.

## What was checked

| Check | Scope and count |
|---|---|
| Exact symbolic identities | 26 identities, including the actual first-order heat-kernel/Hermite decomposition, polynomial orthogonality, Gaussian tangent, cumulants, loss coefficients, positive repair minimum and U(1) counterpart. |
| Actual SU(2) cell spectra | 7 couplings: 16, 32, 64, 128, 256, 512, 1024. |
| SU(2) quadrature refinement | 3 additional evaluations at 64, 256, 1024, raising radial quadrature from 512 to 768 nodes. |
| Actual U(1) cell spectra | 4 couplings: 16, 64, 256, 1024; complete circle Fourier kinetics and even Perron sector. |
| Independent continuous magnetic integrals | 84 entry evaluations across the above runs, 6 entries per run. Largest absolute discrepancy \(5.454\times10^{-15}\). These include repeated refinement checks; they are not 84 distinct theorems. |
| Complete sine-kernel expansion | 6 couplings: 16 through 512 by factors of 2; unweighted and \(x^4\)-weighted Hilbert–Schmidt remainder over \(0<x,y<10\), using 96-node Gaussian quadrature. |
| Connected cactus growth | 21 exact product-formula evaluations from the actual finite-\(\beta\) local numerical results, using \(M=\beta,\beta^2,\beta^3\). No independent Wilson sampling is performed. |

The largest pre-renormalization radial norm discrepancy was \(2.976\times10^{-14}\).

## Numerical approach to exact coefficients

The analytic targets are
\[
c_F=0.013453165690104166,\quad
c_R=0.013441507825466171,\quad
\kappa_1=0.2541164994889155.
\]

| \(\beta\) | SU(2) \(\beta^2(1-F_\beta^{\rm G})\) | SU(2) \(\beta\kappa_\beta\) | U(1) \(\beta^2(1-F_\beta^{\rm G})\) | U(1) \(\beta\kappa_\beta\) |
|---:|---:|---:|---:|---:|
| 16 | 0.01545667333 | 0.3016468673 | 0.002980828974 | 0.2879511439 |
| 64 | 0.01390805580 | 0.2647135283 | 0.002757936855 | 0.2618663148 |
| 256 | 0.01356433937 | 0.2566960129 | 0.002707162289 | 0.2560143961 |
| 1024 | 0.01348080428 | 0.2547571610 | 0.002694747313 | 0.2545885666 |

The U(1) fidelity target is \(529/196608=0.0026906331380208333\); its fourth-cumulant target equals the SU(2) one-coordinate target. Every output retains full machine precision in gc_checks.json.

For SU(2), the numerical \(\beta^2\) times the norm error of the normalized first-order polynomial repair decreases from 0.318883 at \(\beta=16\) to 0.297832 at \(\beta=1024\). The kernel diagnostic's \(\beta^2\)-scaled unweighted remainder decreases from 0.213202 to 0.196132; its \(x^4\)-weighted counterpart decreases from 13.546705 to 11.554433 over the six tested couplings. These finite observations support the proved rate; they do not establish it.

## Representation and quadrature tails

The analytic proof retains all representations and all continuous Haar coordinates. The numerical SU(2) check uses sine indices \(1\le k\le R\), with \(R=\lceil8\sqrt\beta\rceil\), and the exact magnetic matrix
\[
e^{-\beta}[I_{|k-l|}(\beta)-I_{k+l}(\beta)].
\]

The U(1) counterpart uses the exact complete cosine-sector matrix, including the zero mode with its distinct normalization. The odd sector is not needed to obtain the positive even Perron vector, but the output labels its reported second ratio “even”; it is not passed off as the full U(1) second ratio.

For SU(2), the high-high omitted block is bounded by \(c_{R+1}^4\); the complete compression error, including off-diagonal omitted blocks, is bounded by \(2c_{R+1}^2+c_{R+1}^4\). The largest floating evaluation of the latter in these runs is \(5.589\times10^{-25}\). These Bessel evaluations are not outward-rounded intervals.

Radial diagnostics integrate to \(\min(14,\pi\sqrt\beta)\); the analytic Gaussian-envelope and original-Haar estimates in REPORT.md pay the omitted tail. The kernel diagnostic is deliberately on a fixed finite window and is not labelled a numerical certificate for the full-space weighted norm.

## Evidence limits and bookkeeping

This is one substantive operator/eigenvector reattack. The exact checks, compact U(1) adversarial control, polynomial repair, metadata refresh, continuous numerical checks and parent replay have zero separate event credit. The earlier prototype had fewer checks; the frozen checker and JSON consistently report 26.

No external independent-model audit, Lean run, full three-dimensional filled-box spectrum, four-dimensional Gibbs simulation, or physical mass-gap certificate is claimed.
