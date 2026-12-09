# ETD38 execution and verification scope

The four final programs are copied byte-for-byte into separate temporary
directories by `replay_checks.py`. The runner records the actual command,
environment, exit status, stdout/stderr, generated result hashes, and the
original/copy script hashes before and after execution in REPLAY.json.
The copied programs do not overwrite the authors' original results. Their
isolated outputs are retained under replay/. No incoming packet's program is
included in this replay.

## Executed material

| Program | Exact finite work | Continuous/floating diagnostics and limits |
|---|---|---|
| root/check_root.py | 17,178 rational assertions, including quotient normalization, cap marginals/cross ratios and 12 singlet color contractions | Seven continuous U(1) Wilson convolution cases with analytic Fourier-tail formulas; nine massive Gaussian affinity cases; six SU(2) magnetic commutator cases, 65 decimal digits. No interval spectrum. |
| source_dynamics/checks.py | 180 exact rational principal minors in 12 operator-factorization fixtures; original block incidence and 77,184 spatial-reflection face images | 375,075 scalar Casimir cases, 50 continuous S3 IMS/entropy cases, six continuous SU(2) square models with 24 complete retained-window form checks, 60 partition matching calculations and 1,024 spatial Gram identities. |
| signed_neutral/check.py | 24,576 original four-dimensional plaquette incidences, checking four private links and six original staples per link | Five pure-gauge Fisher cases; eight continuous one-cycle transfer/quadrature cases; 96 ridge differential cases; a continuous four-SU(2) conditional flow/Jacobian control; exact-form scalar interpolation evaluated floating. Not full Wilson Gibbs. |
| spatial_compression/checks.py | 9,050 rational fusion budgets; symbolic Racah, compatible-Casimir and complement identities; actual 14-edge and seven-edge graphs; original 6-cubed hierarchy incidence | Three continuous magnetic residual controls; four full-retained-angular figure-eight diagonalizations; six SU(2) and six U(1) weighted projection controls for SC6. Theta eigenvalues in the output are limiting analytic numbers, not a numerical diagonalization of the full theta transfer. |

SC1's 9,050 fusion checks remain useful inherited-interface checks but add no
new research credit. Symbolic and Fraction fixtures check algebra exactly on
their stated finite domains; they are not formal proofs of the general
operator statements. The spectral theorems are supported by the written
analytic arguments and their explicit infinite-tail bounds.

## Meaningful numerical discrepancies

- Weighted continuous S3 IMS identity: maximum relative discrepancy
  approximately 3.57e-15.
- SD isolated-square quadrature resolution comparison: maximum discrepancy
  approximately 4.22e-15.
- SN physical-square retained spectra across quadrature resolutions: maximum
  change approximately 5.55e-17. Some vacuum-null quadratic-form margins are
  negative at roughly 1e-26 or smaller, recorded as floating roundoff rather
  than certified positive matrices.
- SN ridge differential finite-difference discrepancy: about 8.26e-11; actual
  conditional flow log-Jacobian discrepancy: about 1.55e-10. This fixture
  checks a continuous conditional law, not a sampled four-dimensional vacuum.
- SC weighted SU(2) projection trace identity: maximum relative discrepancy
  about 1.30e-14 through beta=1024. Bessel values, eigensolvers and rounding are
  not interval enclosed. The analytic projection bound is proved separately.

Each checker keeps its own analytic omitted-tail allowance. A positive number
below floating exponent range is labeled positive/below range, with its log
retained; it is not treated as an exact zero. Complete retained angular blocks
are distinguished from the still-omitted infinite representation tail.

## Corrections and execution history

Authors' original JSON/logs are retained separately from the frozen replay.
The spatial stream repeated an earlier successful run to add durable logging
and fix underflow labels, then added the new SC6 checks once that new obstacle
had been attacked. A failed combined text patch during its deduplication was
repaired; no tolerance was loosened to change a mathematical result. The root
runner accepts either an explicit PASS status or the spatial program's
explicit boolean all_checks_passed=true, since its status string describes
scope. This is a schema adaptation, not a weakened numerical criterion.

The crossed reads in REVIEW.md repaired inverse-dimension wording, ordered
versus quotient normalization wording, beta domains, inherited-lemma status
and normalized-threshold scope. Those repairs do not generate new ETD events.

## What this does not certify

No external independent model or human referee reviewed the packet. No Lean
kernel was run. No four-dimensional interacting Wilson Gibbs chain or
refinement sequence was sampled. No interval spectrum on a growing target
lattice was computed. The incoming ETD36-LER interval certificates are not
recounted as this round's tests. Inherited ETD11 tails and the stronger periodic
closing-tree bound were not independently certified here.

All new general mathematical claims remain **PROVED-DRAFT**, all numerical
controls keep their stated **NUMERICAL-DIAGNOSTIC** scope, and the physical
continuum mass gap remains **OPEN**.
