# Source cards and actual reading scope

Date: 2026-12-09. All external mathematical inputs below are primary papers or
official mathematical reference entries. A stated proof scope means that
portion was read, not merely its abstract. No claim is made to have read every
page of every listed paper. Discovery items are not proof inputs.

## BD1: the correct discrete kinetic-Gram vacuum

1. **T. Ichinose and H. Tamura, arXiv:0905.3458v1.**
   [Primary PDF](https://arxiv.org/pdf/0905.3458).
   Read the complete proof of Lemma 3.3 on printed page 7 and the immediate
   Gaussian-kernel context for Theorem 3.2. The lemma performs Gaussian
   convolution/continued-fraction evaluation. This supplied a check on
   discrete-transfer Gaussian calculations. The theta covariance, the G-space
   precision transformation and compact positive trial are derived here; no
   general Trotter-error theorem was imported.

2. **N. Schuch, J. I. Cirac and M. M. Wolf, Quantum states on harmonic
   lattices, arXiv:quant-ph/0509166v3.**
   [Primary PDF](https://arxiv.org/pdf/quant-ph/0509166).
   Read Theorem 1(b),(c) and its complete proof on printed page 5. This is the
   covariance/ground-state input motivating a matrix-valued trial precision.
   Its Hamiltonian ground formula is not substituted for our discrete Wilson
   transfer: REPORT.md separately evaluates the required Gaussian integral and
   polar transformation from A to G.

3. **SciSpace discovery query.**
   Executed: “What exact Gaussian wavefunction overlap and ground-state
   approximation results quantify extensive fidelity loss from local covariance
   errors in coupled harmonic lattice systems? oa:true limit:8”. It returned
   Gaussian fidelity, harmonic-lattice and Gaussian-MPS candidates. Discovery
   adds zero theorem or event credit. Cramer–Eisert arXiv:quant-ph/0509167 and
   Gaussian-MPS arXiv:1201.3945 were opened only at introductory scope and are
   not used as paid proof inputs in this stream. Growing graphs belong to the
   separate infrared-dynamics stream.

## BD2: complete full-Gauss continuous representation

4. **A. V. Meremianin, Hyperspherical harmonics with arbitrary arguments,
   arXiv:0807.2128v2.**
   [Primary PDF](https://arxiv.org/pdf/0807.2128).
   Read Section II B, equations (13)–(30), including the zero-length-vector
   construction; Section II C's orthogonality and normalization derivation;
   the four-dimensional Section III B1, equations (44)–(45), on printed page
   13; and Appendix A's complete (A1)–(A6) derivation. The four-dimensional
   formula page was also visually inspected. Only the needed S3 specialization
   is used. Its probability-Haar constant was independently simplified and
   tested by exact Euler-beta integration; no general-dimension formula is
   taken on trust.

5. **T. H. Koornwinder, SIAM J. Math. Anal. 16 (1985), 602–613.**
   [Primary institutional PDF](https://ir.cwi.nl/pub/2535/2535D.pdf).
   Read Sections 1–2 through printed page 606, including Proposition 2.2 and
   its complete proof (the page was also visually inspected). This supports
   multiplicity-free diagonal SU(2) coupling and Schur orthogonality. It does
   not state our explicit tridiagonal shared-edge matrix; that is derived by
   actual right-invariant vector fields and cross-checked against exact 6j
   recoupling.

6. **T. H. Koornwinder, arXiv:1606.08189.**
   [Primary PDF](https://arxiv.org/pdf/1606.08189).
   Read Section 6's Haar orthogonality calculation, equations (6.3)–(6.10),
   and Theorems 6.3–6.4. This checks representation/Haar conventions. Where a
   theorem statement refers to Peter–Weyl completeness without its proof,
   that is explicitly a standard reference, not a newly read complete proof.

7. **NIST Digital Library of Mathematical Functions.**
   [18.3](https://dlmf.nist.gov/18.3),
   [18.8](https://dlmf.nist.gov/18.8),
   [18.9](https://dlmf.nist.gov/18.9),
   [34.4](https://dlmf.nist.gov/34.4).
   Read Gegenbauer normalization, its differential and derivative relations,
   and the finite-factorial 6j definition. These are formula references, not
   complete external proof readings. The resulting physical differential
   identity and independent finite 6j transformation were checked exactly.

## BD3: paying all arithmetic and omitted representation error

8. **S. M. Rump, Verified bounds for singular values, in particular for the
   spectral norm of a matrix and its inverse, BIT 51 (2011), 367–384.**
   [Primary author PDF](https://www.tuhh.de/ti3/paper/rump/Ru10a.pdf).
   Read pages 2–6 through the complete proofs of Lemmas 2.1–2.2, Theorem 3.1,
   the interval-error discussion and Corollary 3.2, and Theorem 3.3. This is
   the primary proof return from a floating-only spectrum to norm acceptance
   with explicitly paid errors. Our certificate uses the elementary
   Frobenius domination and independently implemented integer intervals, not
   INTLAB or a claim to have run Rump's implementation. The theta magnetic
   integrals, rational series remainders and full-spin tail are explicit here.

## Inherited project inputs, read and credited zero

- ETD39-BOUNDARY-THERMAL-WINDOW-NONNEUTRAL: thermal charge obstruction and
  actual-vacuum/window distinction; retained conditions are not removed.
- ETD37-BOUNDARY-CHARGE-SPECTRAL-GLUING: the precise deflation target.
- SC5-FULL-WILSON-MAGNETIC-CONTROL and
  SC6-CROSSED-THETA-CUTOFF-OBSTRUCTION: actual theta reduction and crossed cut.
- ETD38 spatial_kinetic REPORT.md SK1/SK2: actual fixed-graph cold operator
  limit, including all rare/high physical modes. This is the inherited
  ingredient that upgrades BD1 from a finite Hermite ansatz to a complete
  physical ratio statement. It is not re-counted.
- Incoming ETD40-PKR main report and OPEN-INPUTS were read for duplication.
  Its complete one-face magnetic interval certificates already exist and
  count zero here. See CONCURRENT-INTAKE.md.

The round-wide literature refresh and independent-model audit obligations are
not claimed to be completed by these source cards. A same-model parent review
is not an external or independent-model audit.
