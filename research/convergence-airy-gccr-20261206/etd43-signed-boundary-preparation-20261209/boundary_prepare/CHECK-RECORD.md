# Check record

Executed 2026-12-09 in the shared workspace. Source: checks.py.

- Exact Q(sqrt(2)) Gaussian moment algebra derives the first two actual
  Wilson vacuum polynomials and their two eigenvalue corrections.
- Orthogonality, the h_2 leading coefficient a²/2, the all-order top
  recurrence a=b/(1-r⁴), and the unremovable quartic width component are
  exact symbolic equalities.
- Exact symbolic SU(2) and U(1) constants are stored in results.json.
- Six actual continuous SU(2) character kernels were evaluated at
  beta=8,16,32,64,128,256. Three trial orders were compared at each value.
  The matrices are numerical representations of exact continuous
  integrals, not finite groups and not Gibbs samples.
- Direct projected error vectors evaluate small fidelity/Rayleigh losses
  without subtracting nearly equal numbers. The largest retained matrix
  has 194 characters. Complete analytic tails and all-order limits are
  proved in REPORT.md; the finite matrices are only diagnostics.
- One fresh-directory replay copied the source byte for byte and produced
  byte-identical JSON and stdout, exit code0 and empty stderr.
  REPLAY.json records source and output hashes.

No outward interval eigensolver, external independent model, Lean proof,
full4D interacting Gibbs experiment or target physical spectral acceptance
was run. The checks and replay add zero ETD credit.

