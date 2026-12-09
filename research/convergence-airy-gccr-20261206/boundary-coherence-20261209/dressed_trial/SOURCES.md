# Primary-source mechanisms and exact reading scope

Date: 2026-12-09. This file concerns the dressed-trial subtask only. The
root round maintains the cross-laboratory public-source refresh. No other
model, lab, or paper is claimed to have audited these new theorems.

## S1 — explicit Gaussian kernel completion

Takashi Ichinose and Hideo Tamura, **Results on Convergence in Norm of
Exponential Product Formulas and Pointwise of the Corresponding Integral
Kernels**, arXiv:0905.3458v1,
[primary PDF](https://arxiv.org/pdf/0905.3458v1).

Read scope: pp. 5–8, Theorems 3.1–3.2, Lemma 3.3 and its explicit
Gaussian-integration proof; section 4's distinction between norm and
strong convergence. Retrieved web references included
`turn256135019view1` and `turn705461670view1`.

Mechanism used: complete the Gaussian square to identify an actual
normalizable vacuum width, then require norm-level convergence before
transferring complete spectra. The paper's Trotter convergence theorem
is **not** imported as a Wilson theorem. DT1 uses the already-proved
actual Wilson HS convergence from the incoming packet and supplies a
new global compact-group trial, including its coercivity and normalized
L2 limit. The Gaussian diagonalization itself is inherited, not counted.

## S2 — covariance determines a correlated oscillator vacuum

Koenraad Audenaert, Jens Eisert, Martin B. Plenio, Reinhard F. Werner,
**Entanglement Properties of the Harmonic Chain**, quant-ph/0205025v2,
[primary PDF](https://arxiv.org/pdf/quant-ph/0205025v2).

Read scope: section II, pp. 2–3, normal-mode Hamiltonian diagonalization
and the vacuum covariance with matrix powers V^(1/2), V^(-1/2).
Retrieved references: `turn256135019view0`, `turn705461670view0`.

Mechanism used: the shared-edge covariance changes the entire vacuum
precision, not only the oscillator eigenvalues. Our precision
`S=(I+4 Sigma^-1)^(1/2)/2` is derived for the discrete transfer kernel,
not copied from a continuous-time Hamiltonian with a different
normalization. The source supplies no target-Wilson comparison.

## S3 — polynomial matrix functions have controlled spatial range

Michele Benzi and Nader Razouk, **Decay bounds and O(n) algorithms for
approximating functions of sparse matrices**, Electronic Transactions
on Numerical Analysis 28 (2007), 16–39,
[primary journal PDF](https://etna.ricam.oeaw.ac.at/vol.28.2007-2008/pp16-39.dir/pp16-39.pdf).

Read scope: section 3.5, Theorem 3.4 and proof, and section 3.6,
Theorem 3.5 and proof, pp. 24–26. Retrieved references included
`turn298248971view0`, `turn590858336view0`, `turn800081492view0`, and
`turn800081492view1`.

Mechanism used: degree-L polynomials in a nearest-neighbor matrix have
range L, while uniform scalar approximation controls the matrix norm.
DT2 specializes and strengthens this for the concrete strip precision:
the Stieltjes representation gives every coefficient, positivity,
global compact-group coercivity, an explicit remainder
`C0 2^(-L-1)`, and the extensive fidelity cost `3 b delta_L^2`.
No unquantified analytic-function decay constant is imported.

## S4 — Gaussian fidelity and tensor accumulation of small errors

Leonardo Banchi, Samuel L. Braunstein, Stefano Pirandola,
**Quantum fidelity for arbitrary Gaussian states**, arXiv:1507.01941v1,
[primary PDF](https://arxiv.org/pdf/1507.01941v1).

Read scope: sections II–III, equations (8)–(14), including the pure-state
specialization; section VI.C, equation (29), multiplicativity for tensor
products. Retrieved reference: `turn245495050view0`.

Mechanism used: exact normal-mode overlaps multiply even when the
original coordinates are correlated. The source's fidelity convention
is **unsquared**. This packet defines F as squared vacuum overlap and
derives (4.6) directly by Gaussian integration to avoid a convention
error. DT3 additionally derives the exact Gram-filtered moment ratio;
it is not the unfiltered overlap formula from the source.

## Inherited original-law inputs; zero new event credit

- Incoming ETD38 SC6 and PST20 T5: original shared-edge two-face kernel,
  full HS limit, and complete physical Mehler ratio. Pinned base path:
  `physical-source-transport-twenty-20261209/physical_time/T5-CONNECTED-TWO-FACE-MEHLER.md`.
- PST20 T4: fixed-convolution local Gaussian bound and the exact SU(2)
  Haar-rescaling method. These are reused in the fixed-b strip proof.
- ETD39: independent neutral-product failure and the rank-one deflation
  lower bound. The lower bound itself earns no new event count here.
- PST20 `physical_time/checks.py`: squared-6j character-multiplication
  routine, explicitly attributed in this subtask's program. The new
  third-loop matrix, compact correlated trial and full deflated
  finite-matrix diagnostic are added here.

## Discovery and non-imports

SciSpace discovery of Kovner–Milhano's variational review, Forkel's
gauge-invariant variational work, and Sala–Shi–Kühn's one-dimensional
Gaussian work was **discovery only**; their full proofs were not read
or imported. Cramer–Eisert, quant-ph/0509167v3, was checked for harmonic
scope and selected proof passages, but is not a dependency of DT1–DT3.
Searches for Lieb's Gaussian maximizer theorem and Kakutani's product
measure criterion did not yield an adopted full-proof input and earn
zero event credit. A mistargeted arXiv retrieval was discarded.

No result in this source file proves a non-Abelian infrared contraction
for the four-dimensional Wilson measure. All adaptations and unpaid
inputs are displayed in RESULTS.md.
