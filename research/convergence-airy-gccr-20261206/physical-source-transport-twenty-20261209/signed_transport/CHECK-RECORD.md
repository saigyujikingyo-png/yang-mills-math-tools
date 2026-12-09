# Execution, repair and scope record

2026-12-09. All edits confined to signed_transport/. No commits or pushes
were made by this subagent.

## Observed commands

The program was actually executed from the shared repository root:

    python research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/signed_transport/check_signed_transport.py > research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/signed_transport/checks.log 2> research/convergence-airy-gccr-20261206/physical-source-transport-twenty-20261209/signed_transport/checks.stderr.log

Attempt 1 exited 1; its raw error is retained in
checks.attempt1.stderr.log. The EX1, EX4 and actual-kernel portions
passed before an overstrong auxiliary SO(3) triangle assertion failed.
The proposed triangle had only one independent holonomy, so its loss
matrix had rank two, retaining a rotation axis. The claim of positive
definiteness was incorrect. This was a test/control-design failure,
not a failure of EX3's variance identities.

The final checker preserves that triangle as a **rank-two regression**
and adds a four-state control with two different loop axes for the
positive-definite case. It does not loosen a tolerance or remove a
counterexample. The corrected second execution exited 0, produced
CHECKS.json, had empty final stderr and observed runtime
2.1111637610010803 seconds. Subsequent runs may differ in timing.

## Arithmetic and probability scopes

SymPy rational matrix identities and principal minors are exact at the
finite test inputs. Eigenvalues from NumPy and singular-value comparisons
are numerical diagnostics. Mpmath quadrature at 60 decimal digits is not
an interval enclosure. The Gaussian proof and continuous Haar formulas
are analytical; these quadratures only test their evaluation.

No sample from the interacting four-dimensional Wilson measure was
generated. The finite Markov and rotor controls use their own exact
stationary laws, and their role is explicit in the proofs. Gaussian
source variance is derived under the actual law of that control, not
transferred to Wilson theory.

## Internal proof review and corrections

The parent agent reported a complete reading of EX1–EX5 and no blocking
defect in the ordered/unordered factor, all-spectrum norm, standard
representation convention, source isometries, CP bridge variance, Gaussian
affinity, or six-weight/rank/singular-value algebra. Its requested
typesetting correction in EX3 and scope clarification for EX5's trace
control were applied. A consistent overall sign in the Haar-space
vacuum wedge of EX1 was also fixed before finalization.

The separate-task IC2 review checked complex coefficient indices, the
row/column factorization, Schur LMI, the entangled-projector calibration
and the two different Perron error costs. It requested an explicit
compactness assumption for B in the spectral adapter. The IC2 author
confirmed that clarification was applied.

These are internal same-model checks. They are not independent external
peer review, and they add zero ETD events. No formal kernel was run.
