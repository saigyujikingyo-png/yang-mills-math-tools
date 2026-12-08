# Primary source map and attribution limits

Record date: 2026-12-08. Baseline supplied by the parent: commit
`e3581554d0722292821d91de3c0fea03be494dde` on the ETD30 working branch.
The following primary passages were opened and read during this chain.
SciSpace discovery/fetch records are preserved in `SCISPACE-METADATA.json`.
The compact-group derivations in H1–H5 are this session's derivations; their
status is not raised by a source's reputation or by connector metadata.

## H1: one Schur integral, with the other holonomy fixed

Michael Magee and Doron Puder, *Surface Words Are Determined by Word Measures
on Groups*, arXiv:1902.04873, version 2.

- Primary full PDF: <https://arxiv.org/pdf/1902.04873>.
- Read Theorem 1.1 and Section 2's matrix coefficient calculation on p. 6.
- Imported operation: normalized Haar matrix integration and convolution for
  disjoint independent word letters.
- New return: stop after integrating P and retain the full fixed-Q matrix;
  derive the exact center-odd Haar-L2 norm `|Re Q|` and the traceless
  center-flip map. The paper is not cited as proving our conditional statement
  inside a Wilson measure.
- Scope limit: its word variables have specified Haar product laws. Boundary
  Wilson weights do not automatically have those laws.

## H2: inspect support before transferring an L2 estimate

Alex Wright, *Sums of Adjoint Orbits and L2–Singular Dichotomy for SU(m)*.

- Author-hosted full manuscript:
  <https://websites.umich.edu/alexmw/WrightAdOrbits.pdf>.
- Read the definitions and Theorems 1.1–1.2 on pp. 1–2. For SU(m), the
  convolution of invariant conjugacy-class measures is either singular or
  L2; regularity does not imply a bounded density.
- New return: explicitly identify the translated conjugacy supports of one
  commutator and the trace interval for two factors. Both admit source
  obstructions even when low-spin coefficients are small.
- Scope limit: L2 regularity is not a uniform positive even-density bound.
  The SU(2)/SO(2) double-coset papers appearing in the initial SciSpace search
  concern a different measure and were not imported.

## H3: normalized characters and a complete convolution tail

Kathryn E. Hare, David C. Wilson and Wai Ling Yee, *Pointwise Estimates of the
Size of Characters of Compact Lie Groups*, Journal of the Australian
Mathematical Society 69 (2000), 61–84, DOI
<https://doi.org/10.1017/S1446788700001841>.

- Primary full PDF:
  <https://www.cambridge.org/core/services/aop-cambridge-core/content/view/64194F644A498DD64B38D489449F1303/S1446788700001841a.pdf/pointwise_estimates_of_the_size_of_characters_of_compact_lie_groups.pdf>.
- Read Section 5, the orbital Fourier formula, Proposition 5.1 and Remark 5.1.
- Imported operation: character decay plus Peter–Weyl summability for
  convolution regularity.
- New return: separate every even and odd center sector, bound the full tail,
  and obtain explicit `p+ >= e(a)>0`, `|p-|<=o_K(a)` for four fixed anchors.
- Scope limit: the explicit `0.0958765444...` comparison is derived here;
  the source does not certify anchor occupation or conditional independence
  for the lattice model.

## H4: finite angular heat law and its antipodal worst case

Fabrice Baudoin and Michel Bonnefont, *The Subelliptic Heat Kernel on SU(2):
Representations, Asymptotics and Gradient Bounds*, arXiv:0802.3320v2;
Mathematische Zeitschrift 263 (2009), DOI
<https://doi.org/10.1007/s00209-008-0436-0>.

- Primary full PDF: <https://arxiv.org/pdf/0802.3320>.
- Read Section 2, Section 3.2 equation (3.2) and Lemma 3.3. We use its
  **Riemannian** operator Delta and SU(2) heat spectrum, not its subelliptic L.
- New return: project to the conjugacy sphere; the degree-l mode has
  multiplier `exp(-4 l(l+1)t)` in the stated normalization.
- Scope limit: this is a specified auxiliary diffusion. No physical time or
  Wilson conditional heat process is supplied by the citation.

Diego Alonso-Orán, Fernando Chamizo, Ángel D. Martínez and Albert Mas,
*Pointwise Monotonicity of Heat Kernels*, Revista Matemática Complutense 36
(2023), 207–220, online publication 2021, DOI
<https://doi.org/10.1007/s13163-021-00417-8>.

- Primary full article: <https://pmc.ncbi.nlm.nih.gov/articles/PMC9852120/>.
- Read Theorems 1–2, their maximum-principle proof and Corollary 7.
- Imported result: strict radial heat-kernel monotonicity on the sphere.
- New return: locate the maximum antipodal likelihood ratio at a pole and
  compute the sharp trace-zero, arbitrary-common-source bias `c_t`.
- Scope limit: monotonicity is for the stated geometric heat kernel; it is
  not a correlation inequality for a Wilson-conditioned band.

## H5: exact conditional normalization and genuine Wilson steps

Martin Lüscher and Peter Weisz, *Locality and Exponential Error Reduction in
Numerical Lattice Gauge Theory*, JHEP 09 (2001) 010, DOI
<https://doi.org/10.1088/1126-6708/2001/09/010>.

- Primary full PDF: <https://arxiv.org/pdf/hep-lat/0108014>.
- Read Sections 3.2–3.3, equations (3.6)–(3.9), including the fixed-boundary
  sublattice normalization.
- Imported operation: exact conditional/nested integration while preserving
  boundary dependence.
- New return: integrate the stabilizer fiber of an actual Wilson increment,
  retain its exact Bessel spectrum, and state an explicit side-weight
  oscillation price for any claimed original-law embedding.
- Scope limit: equation (3.11)'s separate confinement discussion is not used
  as a proven general decay result. Numerical multilevel efficiency does not
  prove the required four-dimensional source-uniform dynamics.

Official auxiliary formulas: NIST DLMF
<https://dlmf.nist.gov/10.32.E2>, <https://dlmf.nist.gov/10.29.E1> and
<https://dlmf.nist.gov/10.29.E2>, reopened for the Bessel integral and
recurrences. ETD26's ratio argument is inherited and reproduced in H5;
its old execution counts do not contribute to this chain's checks.

## Reused cross-lab cards and review provenance

The previously recorded cards `OAI-119-POSTERIOR`, `ANTHROPIC-DAG` and
`GDM-DYADIC` are reused as methodological prompts: preserve the exact
posterior law, separate statements/proofs/evidence, and pay finite-expansion
tails. This chain did not dispatch to an external OpenAI, Anthropic or Google
model, and does not represent those cards as new model reviews.

All H1–H5 controls are local same-session checks. There is no independent
model review, Lean certificate, interval-arithmetic certificate, or sample
from the full interacting four-dimensional Wilson Gibbs measure in this
directory. Those absent forms of evidence are not necessary for the finite
derivations to be inspectable, but cannot be inferred from the PASS record.
