# Primary-source retrieval and exact read scope

Date: 2026-12-09. Baseline `09b434494a4fb1aa8c26fca410f9e54113dd3ead`.
These are sources of techniques; the SU(2) constants and theorems in this
packet are derived in the attached proofs. All three retained events have
a prior obstacle ticket in [TRIGGERS.md](TRIGGERS.md). Round-wide public
OpenAI/Anthropic/Google DeepMind/community discovery is recorded by the root
agent; it supplies methodology, not an unrun external-model review.

## JC1: normalized square roots and irreducible Gaussian score

SciSpace discovery query:
`Which rigorous proofs quantify Hellinger error of normalized Laplace Gaussian approximations as dimension grows and explain accumulation over independent product components? oa:true limit:8`

The discovery result for Schillings–Sprungk–Wacker led to the original paper.
The proof input is its arXiv PDF, not the SciSpace abstract or a generated
paper summary. One unrelated discovery metadata record misattributed a
high-dimensional Laplace paper; it was discarded in favor of original-author
and PDF metadata.

1. Claudia Schillings, Björn Sprungk, Philipp Wacker,
   [On the Convergence of the Laplace Approximation and Noise-Level-Robustness
   of Laplace-Based Monte Carlo Methods for Bayesian Inverse Problems,
   arXiv:1901.03958v4](https://arxiv.org/pdf/1901.03958v4).
   Read §2.2 definitions/assumptions, Lemma1 statement and local/tail proof
   outline, and Theorem2 proof in full. The tool returned PDF text around
   lines573–1142. AppendixB.1 was located but its whole proof was not read;
   no claim to that scope is made. Imported mechanism: normalize square-root
   densities before estimating Hellinger distance. JC1 independently pays
   the compact SU(2) tails; no dimension-uniform theorem is imported.

2. Anya Katsevich and Philippe Rigollet,
   [On the Approximation Accuracy of Gaussian Variational Inference,
   arXiv:2301.02168v2](https://arxiv.org/pdf/2301.02168v2).
   Read AppendixE.1, Hermite orthogonality and projection, PDF text
   lines3709–3816. Part of E.2 was returned but no full E.2 proof is claimed.
   Imported mechanism: the fourth Hermite component cannot be removed by a
   first-order change of Gaussian mean or covariance. EquationJC1(9) is
   computed directly, rather than inferred from the paper's VI bounds.

3. [NIST DLMF10.40.1](https://dlmf.nist.gov/10.40#E1).
   Read the large-argument I_nu expansion and its fixed-order scope. Used
   only to check fixed-n coefficients; it is not a uniform-in-n tail bound.

Inherited actual-model proofs read: ETD38 spatial_kinetic REPORT SK1 and
SK2, and ETD40-CBDV dressed_vacuum/DV2. These fix the actual magnetic seed,
free planar geometry, exact Haar face coordinates and the fixed-graph-only
scope of complete transfer convergence.

## JC2: transport must include its exact Jacobian and transformed interaction

4. Martin Lüscher,
   [Trivializing maps, the Wilson flow and the HMC algorithm,
   arXiv:0907.5491v3](https://arxiv.org/pdf/0907.5491v3).
   Read §§2.3–4.3, PDF text lines132–442: transformed action and Jacobian,
   exact transformed integral, flow Jacobian, generator equation,
   zero-mode removal and elliptic inverse, and formal recursion. Imported
   mechanism: a valid change of field variables includes the Jacobian and
   transfers the hard dependence into the transformed action/kernel. Its
   SU(3) construction is not asserted to prove any SU(2) quantitative bound.
   JC2 derives the radial map, its second score, and exact CDF independently.

## JC3: exact sewing with an infinite-representation budget

5. Thierry Lévy,
   [Yang-Mills Measure on Compact Surfaces,
   arXiv:math/0101239v1](https://arxiv.org/pdf/math/0101239v1).
   Read Theorem1.6.1 statement and complete proof by elementary graph
   operations, printed pp11–13, especially edge integration at PDF text
   lines1078–1227; also read §1.8.2's face-removal/conditioning argument.
   Imported mechanism: Haar integration across a shared face edge is
   convolution. The cited action is heat-kernel based. JC3 derives the
   original Wilson convolution law without claiming the Wilson family
   itself is closed under subdivision.

6. Diego Ruiz-Antolín and Javier Segura,
   [A new type of sharp bounds for ratios of modified Bessel functions,
   arXiv:1606.02008v1](https://arxiv.org/pdf/1606.02008v1).
   Read §2, equation(10), Theorem2, and its upper- and lower-bound proof,
   PDF text lines231–397, printed pp4–5. The upper-bound Riccati argument
   is re-proved in JC3 to keep the all-representation tail budget closed.
   A PMC page for a related Hornik–Grün paper was blocked by a challenge;
   it was not used as a read proof. An agent-drafted community note was
   discovery-only and is not a proof input.

## Scope of research verification

Root's same-team read independently recomputed JC2's polynomial score and
moments and requested a chart-domain clarification, now incorporated in JC1.
This is not an independent external-model or outside mathematical audit.
No Lean kernel, four-dimensional Gibbs sampler, or four-dimensional spectrum
was run for this workstream.
