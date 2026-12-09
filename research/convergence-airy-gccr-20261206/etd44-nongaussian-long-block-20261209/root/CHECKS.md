# CG1 verification and scope

The independent executable is check_cg.py. Its deterministic seed is 2026120943.
Run from this directory with `python check_cg.py --out cg_checks.json`.

Exact Fraction arithmetic uses a recursive Gaussian-pairing expectation rather
than evaluating the claimed closed formula. It checks 24 rational positive
6-by-6 covariance matrices with non-diagonal marginals: 48 centered Wick means,
96 cross/diagonal Wick covariances, 48 positive-kurtosis radial-law mean identities,
and 24 PSD variance inequalities. The radial-law test is an explicit mixture of
two isotropic Gaussian densities; it tests algebra, not the Wilson distribution.

The continuous diagnostics independently build the actual SU(2) magnetic character
matrix, solve its finite positive Gram core, reconstruct the configuration-space
Perron vector, and integrate the **entire** theta interval with the exact global
Haar radial coordinate. Six beta values (16,32,64,128,256,512) and two enlarged
representation/quadrature checks pass. Each run also evaluates four two-cell
rotation-invariant Gaussian covariances by exact angular integration. That small
family is a diagnostic and is not a numerical optimization over all covariances.

At beta=512 the scaled radial cumulant is 1.2770031073227983, approaching the proved
coefficient 115 sqrt(2)/128=1.27058249744458. The scaled optimized radial-Gaussian
infidelity is 0.013508545691535938, approaching 2645/196608=0.013453165690104167.
The positive quartic trial has beta^4-scaled infidelity 0.08888815082636023.
These floating values support the symbolic expansion; they do not establish its
uniform constants or asymptotic threshold.

The two representation/quadrature refinements agree within the recorded 3e-9
check tolerance. No complete target-four-dimensional spectrum, interval acceptance,
full Wilson Gibbs sampling, or independent external-model execution is claimed.
The global all-covariance assertion is the analytic CG1 proof, not extrapolation
from the two-cell diagnostic. The complete frozen replay is recorded at ../REPLAY.json.
