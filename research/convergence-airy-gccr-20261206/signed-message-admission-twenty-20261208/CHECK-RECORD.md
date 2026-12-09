# SMA20 execution and verification scope

The root executed run_checks.py once after the four mathematical
checkers were finalized. It copied each checker byte-for-byte to an
isolated temporary directory, executed it, and saved fresh output under
replay_logs. Author output and timing snapshots were preserved.

Observed outcome: **four PASS reports, four exit codes 0, four empty
stderr streams**. Script SHA256 values before and after agree. The
orchestrator exited 0 and replay.stderr is empty.

[Machine record](REPLAY.json), [orchestrator](run_checks.py),
[root stdout](replay.log).

| Stream | Runtime in this replay | Main finite and continuous evidence |
|---|---:|---|
| SM | 6.193 s | 14 exact rational Cauchy inverses; 24 angular Grams; 144 interfering sources; 32 private joint sources; 10 high-precision mixture moments; 72 complete 6144-face action comparisons; 3840 loop remainders; four continuous domino normalizers |
| PM | 2.239 s | 1295 exact rational assertions, 782 floating assertions; 4860 complete normalized bridge states; positive Haar memory control and rank-deficient CP control |
| BS | 1.395 s | 475200 relocation face identities, 21312 seam-orbit identities, 2048 pair-current fillings in all eight sectors, 400 protected linear systems, 1440 rational source-square identities and 96 finite transfer-Gram controls |
| JB | 11.747 s | 8448 original plaquettes, 65536 packing subsets, 192 full action comparisons covering 64 labels, 15 positive-Haar/all-spin comparisons and 3200 actual-to-flat inequalities |

Parallel elapsed times are not summed into wall time. Numerical case
counts, root replay, review and publication all add zero ETD events.

## Interpretation

Exact rational/F2 arithmetic certifies the stated finite identities,
geometries and controls. It does not establish an infinite-family analytic
theorem without the accompanying proof. Ordinary quadrature, 70/160-digit
evaluations and floating matrix eigenvalues remain diagnostics, not
interval enclosures. Continuous Haar/reference draws are not interacting
Wilson Gibbs data. The finite BS transfer controls are a 16-state Z2
model, not SU2 physical spectral data.

JB's positive continuous integrals agree with the all-spin series to
maximum relative error about 2.34e-14. SM's fixed-prior full action
comparison has absolute error about 1.27e-10 in a large total action;
the local full-loop action maximum error is about 1.34e-15. PM's Haar
first moment error is about 3.89e-15. These are different diagnostics
and are not a unified estimate of mathematical or physical error.

## Preserved first failure and corrections

JB first completed its assertions but failed serializing a NumPy int64
in JSON. The original first-run.stderr is retained. Its count was
converted to a Python int. Extremely small analytic tail bounds are
stored as decimal strings instead of underflowing floats. No tolerance,
sample or mathematical assertion was weakened.

Some long orchestration/read requests were aborted before dispatch when
collaboration messages arrived. They made no file changes and are not
counted as executions. Reissued reads and edits were inspected.

## Not executed

No outside independent-model or human review; no Lean kernel; no target
interval spectral certificate; no full interacting Wilson Gibbs sampler.
No incoming ETD34 check program was replayed in the four runs above.
Historical ETD11 tails were not independently audited. New probability
claims retain the explicit scope of their analytic inherited inputs.

The final SHA256 manifest covers the actual proof/code/data snapshot.
Navigation and live branch readback are a separate publication operation.
