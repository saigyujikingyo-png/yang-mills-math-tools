# ETD43-GC — finite-\(\beta\) non-Gaussian vacuum correction

One linked new event, PROVED-DRAFT, on an original connected continuous Wilson cactus. This packet does not solve the filled-box joint-refinement problem or the physical four-dimensional mass gap.

## Result

The actual four-link SU(2) cell has an explicit weighted operator expansion to order \(1/\beta\), with weighted Hilbert–Schmidt error \(O(\beta^{-2})\). Its vacuum correction has a nonzero component orthogonal to every Gaussian-width tangent. Even after optimizing the width,

\[
1-F_\beta^{\rm G}=
\frac{2645}{196608\,\beta^2}+O(\beta^{-3}).
\]

Exact original bridge/Gauss integration transfers this to a connected \(M\)-cell graph:
\(\log F_{\beta,M}^{\rm G}=-[2645/196608]M/\beta^2+O(M/\beta^3)\).
The full actual graph remains uniformly spectrally contracting, so this is a vacuum-ansatz obstruction. Its positive fourth-cumulant coefficient also supplies the actual-law input for the parent's separate correlated-Gaussian theorem.

The compact U(1) four-link control has the same positive leading one-coordinate fourth cumulant. The effect is therefore not an identifying mechanism for non-Abelian confinement. A positive quartic-polynomial trial repairs the first local error and gives an \(M/\beta^4\) sufficient budget, without proving success on the physical logarithmic-coupling path.

## Files

- [REPORT.md](REPORT.md): complete derivation, tails, exact coefficients, global Haar completion, connected-graph amplification, positive repair, U(1) control and open inputs.
- [check_gc.py](check_gc.py): exact symbolic checks and actual continuous-group numerical diagnostics.
- [gc_checks.json](gc_checks.json): frozen machine-readable results.
- [CHECKS.md](CHECKS.md): execution, truncation and evidence scope.
- [SOURCES.md](SOURCES.md): primary full-text retrieval, read scope and exact inherited paths.
- [TRIGGERS.md](TRIGGERS.md), [EVENT-LEDGER.json](EVENT-LEDGER.json): original obstacle and strict one-event accounting.
- [CG1-COLD-REVIEW.md](CG1-COLD-REVIEW.md): scoped same-model internal read of the parent's distinct correlated-Gaussian proof, zero event credit.
- [SHA256SUMS.txt](SHA256SUMS.txt): frozen file hashes.

The references/ directory contains unmodified downloaded inherited documents for provenance. It is not used by the executable checker and may be omitted from a publication that preserves the pinned source links.

## Reproduce

From this directory, with Python and the versions in requirements.txt:

    env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check_gc.py --output gc_checks.json

The result contains no wall-clock timestamp. The primary run exited zero, stderr was empty, and all assertions passed. Exact algebra, finite floating matrices and quadrature diagnostics remain distinct from interval-certified spectra.

No remote files were changed by this child workstream. Integration and publication are handled by the parent.
