# Executed checks — ETD35

Fresh command from this publication directory: python run_checks.py.
The runner sets OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1 and
MKL_NUM_THREADS=1. [REPLAY.json](REPLAY.json) records versions, before/after
script hashes, result/log hashes, exit codes and timings. All five programs
returned exit0, complete passing JSON, empty stderr and equal stdout/result
JSON. No retry or weakened tolerance was needed in the final replay.

| Program | Principal executed scope |
|---|---|
| cycle_dynamics/checks.py | 240 actual-marginal finite joint laws; 1,200 powers; 36 rational kernels/600 exact principal minors; 72 80-digit spectral cases; 12 Haar quadratures; 26,112 original4D incidences; 36 action controls; 126 hemisphere quadratures; 100 section unitaries; 16 Q8 forests/34,848 frame configurations; 400 continuous covariance controls. |
| signed_transport/checks.py | 5,000 toron inputs; 3,840 original4D faces; four complete orbit tensors/480 fresh action checks; 36 Bingham pairs/720 orthogonal competitors; 48 rational models/1,296 exact matrix entries/768 Rayleigh tests; 240 full conditional action checks; 62 U1 controls. |
| physical_sources/checks.py | 6,816 original4D projections, 720 one/two-slice chains, 44 sharp examples, 70,144 exhaustive small2D face sets; 1,048,576 weighted center states across two seam representatives; 32 exact matrix entries; four continuous double-Haar quadratures; 14 SU2/four U1 refinement controls; 18 rational transfers/900 principal minors; 200 floating positive kernels. |
| root/check_adjoint.py | 6,000 moment formulas; 6,000 quaternion/redundant matrices; 12,000 disk-density points; 18 projection normalizations; 2,002 Bessel bounds; 21,936 original4D faces; 1,128 partitions; 12 deterministic open-box comparisons; seven inverse quadratures and 12 analytic truncated-inverse controls. |
| root/check_center.py | 32 rational binary models, 512 assignments, 3,816 consistent augmented states, 448 source principal minors, eight exact reversible kernels; three4D tori/7,680 faces; 48 free-cocycle cases, 400 components, 12 forced witnesses; 6,006 inactivity inequalities and conservative asymptotic controls. |

Example maximum floating discrepancies: orbit tensor action3.20e-14,
ST5 complete conditional action3.27e-13, physical SU2 class quadrature
5.551115123125783e-15, spatial deterministic gauge energy2.27e-13.
PS5 at N32 has physical ratio2.3283e-10 and signed source ratio
0.9999999991. These are diagnostics with the analytic scopes in the proofs.

Fraction/GF2 arithmetic is exact only on the displayed finite models.
Q8 does not replace SU2. Ordinary floating or 80-digit arithmetic is not
outward-rounded interval verification. Universal inequalities and all-spin
tails are proved analytically, not inferred from a finite sample count.
Random quaternions, specified full-action conditionals, exact2D Wilson and
finite positive kernels are not full interacting4D Wilson Gibbs draws.
No such Gibbs run, Lean, interval physical spectrum or external audit
was performed. The broader ETD11 tail was not used to widen new scopes.

