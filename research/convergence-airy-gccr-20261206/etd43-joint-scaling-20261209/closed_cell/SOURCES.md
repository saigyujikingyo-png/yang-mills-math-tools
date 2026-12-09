# Sources actually retrieved and reused

## New primary reading in this stream

| Source | Exact reading scope | Mechanism and limits |
|---|---|---|
| O. Borisenko, S. Voloshin, M. Faber, *Plaquette representation for 3D lattice gauge models: I. Formulation and perturbation theory*, [hep-lat/0508003v1](https://arxiv.org/pdf/hep-lat/0508003) | Introduction's connector and uniformity warnings; section 2.1, equations 14–23, original-cube link substitutions, and the discussion following equation 17. | Correct Bianchi constraints require ordered, transported face matrices. Our seven-edge tree and five-variable change are independently written for one cube, not an import of a general local plaquette law. No source weak-coupling/confinement claim is used as a theorem. |
| M. Nguyen, Y. Tanizaki, M. Ünsal, *Non-invertible 1-form symmetry and Casimir scaling in 2d Yang–Mills theory*, [2104.01824v2](https://arxiv.org/pdf/2104.01824) | Section II, equations 4–10 and the complete character-orthogonality sewing calculation, pp.2. | Central face convolution and exact sphere normalization. The paper uses heat action. We keep the Wilson Bessel coefficients c_n in every convolution; no heat-kernel substitution is inferred. |
| NIST Digital Library of Mathematical Functions, [10.40](https://dlmf.nist.gov/10.40), especially [10.40.1](https://dlmf.nist.gov/10.40.E1) | Fixed-order large-positive-argument expansion and the stated error/differentiation scope. | F0(t) asymptotic inside the two explicit endpoint integrals. It is not used as a uniform expansion for n~sqrt(beta). |
| T. Pumir, A. Singer, N. Boumal, *The generalized orthogonal Procrustes problem in the high noise regime*, [1907.01145v2](https://arxiv.org/pdf/1907.01145) | Section 2.1, propositions 2.2–2.4 with proofs and the following invariant-orbit discussion. | Gram data determine O(3) orbits. Gauge conjugation acts by SO(3). This mechanism and the corresponding warning are inherited from BCV-SV1, so the re-reading adds zero credit. The full-rank three-vector reconstruction in our proof is direct linear algebra. |
| D. Becherer, *Stochastic Processes in Discrete Time*, [2018 lecture notes](https://www2.mathematik.hu-berlin.de/~becherer/outline_stoch2_ws1718.pdf) | Section 1.1–1.2, definitions and projection construction, printed pp.2–4. | Actual-measure conditional projection. The returned two-orientation formula and centered rare-fiber source construction are derived directly. The source does not supply a Wilson occupation or spectral theorem. |

SciSpace was used for discovery with the question “How do exact plaquette
formulations and group convolution preserve non-Abelian Bianchi constraints in
SU(2) lattice gauge theory on a single cube or a spherical lattice?” The useful
result was [the Borisenko–Voloshin–Faber paper](https://scispace.com/papers/plaquette-representation-for-3d-lattice-gauge-models-i-zzbkbse64vvu).
Its index displayed a 2022 repository date; the actual arXiv primary document
read is the 2005 v1 manuscript. Discovery metadata is not substituted for the
primary version. The other search results were not counted as read proofs.

## Inherited cards and novelty controls

* ETD41-BCV `source_variance/SV1-ACTUAL-CHIRAL-GRAM-SECTOR.md` supplies the
  actual cactus odd-sector example. Its pair-Gram warning and invariant
  algebra are reused at zero credit. The new cube law is not inversion
  symmetric, and CC1 computes its actual signed magnetic weight instead of
  claiming the cactus projection formula still applies.
* ETD38's unregularized Gram/Ward work supplies compact Haar integration by
  parts as an established mechanism. CC1.6 is a new original closed-cube
  observable, not a new general Ward theorem.
* ETD42 `boundary_dressed/REPORT.md` supplies the actual two-face spectral
  calibration, with full relative angular sectors and complete tails. None of
  that finite-spectrum credit is claimed here; this packet computes no
  target kinetic spectrum. The separate CC3 checker has a four-link one-face
  bridge diagnostic, with no new spectrum certification credit.
* ETD17/18 heat-sewing guard: a private two-face convolution does not survive
  arbitrary extra incident face factors. CC1.3 is restricted to the complete
  six-face cube; no exterior factors or growing-lattice connectors are
  silently removed.
* Existing three-laboratory/public-community cards are reused only for the
  construct–adversarial-check–repair method and honest dependency tracking.
  Root handles their live refresh in the round-wide source ledger. This child
  did not run a new outside model, a formal prover, or an upstream proof
  verification; it does not claim source refresh itself as mathematical work.

## Retrieval references for parent verification

The root may open the public URLs above before citing them. Tool source refs
from this stream were `turn641095262view0`, `turn741860998view0/1` (Bianchi),
`turn641095262view1` (sewing), `turn947924682view0` (DLMF),
`turn749984609view0/1` (Gram) and `turn947924682view1` (conditional projection).
They identify retrievals, not mathematical validation.

## CC3 primary return: positive original Wilson spectral roots

P. Hartman, *Completely Monotone Families of Solutions of n-th Order Linear
Differential Equations and Infinitely Divisible Distributions*, Ann. Scuola
Norm. Sup. Pisa, series4,3(2) (1976),267–287.
[Original scan](https://www.numdam.org/article/ASNSP_1976_4_3_2_267_0.pdf).
Actually inspected theorem1.0(a), printed267–268, and proof276–277 as rendered
images. The theorem's infinite-divisibility assertion includes the endpoint
tau=infinity. The proof uses completely monotone transforms, exact
parameter-cascade convolution and infinitesimal factors. The full underlying
differential-equation analysis was not independently reproved.

Adaptation: exponential tilt at Casimir shift1 preserves infinite
divisibility; its alpha powers give every c_n(beta)^alpha. Positive S3 heat
mixtures then realize actual K^(1/2), and hence the exact G-native Perron
bridge in KB1. This extends ETD17 R6's ordinary Wilson mixture and is not a
new claim about that inherited alpha=1 identity. The exact Gauss, Perron and
conditional-variance mechanisms are inherited at zero extra credit.

Primary web retrieval `turn940817599view0` (also `turn772632746view0` before
context continuation); the root should reopen the URL before citing it.
Search indexing gives an incorrect recent publication age; the scanned
article is explicitly1976. No Hartman–Watson density was sampled.

## Late source and novelty correction at e008ecb3

The incoming full report `ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md` and its
complete PK43-1 proof were read. They already contain CC3/KB1's fractional
Wilson and actual A/G bridge return. All CC3 novelty credit is withdrawn;
the recorded retrieval and execution remain as history. No spectral-window
corollary is counted separately.

Hartman's [formal erratum,1976,printed725](https://www.numdam.org/item/ASNSP_1976_4_3_4_725_0.pdf)
was retrieved and the entire formula-bearing page visually read. It corrects
the boundary-basis indices in (3.4)–(3.6), qualifies Proposition3.1 and
deletes the remark following Proposition3.2. Theorem1.0 is not retracted;
the Bessel n=2,k=1 specialization has one boundary basis element, and the
deleted remark is not used here. The full incoming primary-adaptation
review's relevant erratum/endpoint sections were also read. The kinetic
bridge proof now states the finite-T Laplace-continuity endpoint argument
explicitly, rather than implying a repeated proof was printed for
Theorem1.2(b). This corroborating source audit receives zero credit.

Erratum web retrieval `turn712989518view0`; root should reopen the URL before
citing. No code, checked results, or original three-process execution
history was changed by this late novelty correction.
