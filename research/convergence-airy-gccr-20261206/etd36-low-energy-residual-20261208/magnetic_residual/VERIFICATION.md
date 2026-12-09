# Executed checks and their limits

Final command, from the repository root:

```text
python research/convergence-airy-gccr-20261206/etd36-low-energy-residual-20261208/magnetic_residual/check_magnetic_residual.py
```

Stdout and stderr were redirected to CHECK.stdout.log and CHECK.stderr.log.
The final process was observed to exit0; the final report is PASS and
stderr is empty. Final result inspection clock:2026-12-09 00:21:37 UTC.
The script records its own SHA256 and installed library versions.

## Exact evidence

798 rational assertions cover34 positive-remainder matrix cases,
including saturating sharp dilations and noncommuting retained magnetic
blocks; six first-omitted-link character-expansion cases; all32 pin
subsets of a five-edge Z2 graph, with exact magnetic forest-Gram identity
on its acyclic pin sets; and all eight characters of a normalized positive
finite center-orbit control. Positive semidefiniteness in the rational
checks is tested by every principal minor, not merely random vectors.

2,241 exact binary assertions check27 pin graphs on the4x4x4 spatial
torus: forest compensation, plaquette flatness of every compensated
center cocycle, cycle-versus-winding rank, minimal fiber orbit size,
stabilizer size and the exact group action. These are geometric
identities. The finite Z2 control verifies the operator normalization;
it is not substituted for continuous SU(2) Wilson dynamics.

## Continuous and numerical evidence

673 high-precision assertions use90 or130 decimal-digit arithmetic.
They include180 conditional-tail monotonicity points, the actual positive
first-omitted-link relative envelopes, and positive radial Haar
integrals for the four-edge SU(2) Wilson cycle at beta1,8,32,128.
The diagonal and antipodal four-fold convolution integrals agree with
their independent character sums; the worst center-kernel relative
discrepancy is below1.5e-69. Two-edge exact Haar identities are checked
separately. This is ordinary high-precision arithmetic, not interval
arithmetic or a full interacting Wilson sampler.

104 ordinary floating quadrature assertions cover eight actual
single-plaquette magnetic transfer controls: kinetic beta1,2,4,8 and
magnetic coupling0.5 or2. The exact SU(2) class-Haar measure is represented
at72 and96 Gauss--Chebyshev nodes. The positive Wilson polynomial cut,
actual magnetic factor, relative tau, Schur bound and finite inertia
acceptance are checked. The first four eigenvalues change by at most
1.4e-15 between these resolutions. The omitted character diagonal is
bounded by the displayed positive Bessel-ratio tail formula; its
high-precision values range from1.1e-859 to3.1e-466.

The single-plaquette control has nonconstant actual Wilson magnetic
weight but is not the target4D spatial geometry. Its finite quadrature
eigenvalue calculation is a diagnostic, not the claimed production
method for a huge physical rank. The analytic proofs supply the general
operator statements.

## Preserved development issue

The first full run also exited0, but its positive tail bound serialized
as floating zero by underflow. The initial report and logs remain under
diagnostics/. The final script uses high-precision arithmetic and string
serialization for that bound and asserts strict positivity. No tolerance
was relaxed and no mathematical theorem changed. This repair and the
replay count zero events.

## What was not done

No new Lean or other proof-assistant execution, rigorous interval
acceptance for a target lattice, original4D Gibbs sampler, external
independent model or human referee review was run. Same-model separate
task reviews are recorded explicitly. Neither these checks nor the
finite-cycle obstruction proves or disproves the continuum mass gap.
