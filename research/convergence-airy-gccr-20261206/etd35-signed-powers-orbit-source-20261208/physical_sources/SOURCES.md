# ETD35 physical-source primary sources and read scope

Date: 2026-12-08. Baseline:
afbccabc773be13c5164844eda5b67dc888bc015.

Only the proof portions listed below were read. Retrieval of a whole PDF is
not represented as reading its whole contents. The new conclusions in
REPORT.md are derived there; these primary sources supply specified mechanisms,
not four-dimensional Wilson bounds.

## Primary proof retrieval

| ID | Primary source | Actually read | Mechanism used and boundary |
|---|---|---|---|
| S1 | Allen Hatcher, *Algebraic Topology*, author PDF, [Cornell](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf) | Retraction definition, printed p.3; Proposition 2.9 and proof, printed p.111 | A cellular retraction induces a chain map and a homology map. PS1 gives its own explicit cubical map, so no unspecified filling-area estimate is imported. |
| S2 | A. Alexandru and R. W. Haymaker, *Vortices in SO(3) × Z(2) simulations*, arXiv:hep-lat/0002031v1, [PDF](https://arxiv.org/pdf/hep-lat/0002031) | Section 2, printed pp.2–4, finite center/character transformations; Appendix C, printed pp.28–29, twist-coset formulas and equations (16)–(17) | Exact continuous-Haar/center disintegration and co-plane twist transport. The finite center expansion was already inherited in APO20 SA5; PS1/PS2 add physical time-slice selection and the complementary-arc count. No simulation result is used. |
| S3 | Ph. de Forcrand and L. von Smekal, *'t Hooft Loops, Electric Flux Sectors and Confinement in SU(2) Yang-Mills Theory*, arXiv:hep-lat/0107018v2, [PDF](https://arxiv.org/pdf/hep-lat/0107018) | Introductory temporal-twist contract and printed p.2, equation (5), electric-sector Fourier projection | Identifies the temporal twist versus electric-source sector relation. No numerical confinement result or arbitrary-prior positivity theorem is imported. |
| S4 | G. Grignani, L. Paniak, G. W. Semenoff, P. Sodano, *Loop Correlators and Theta States in 2D Yang-Mills Theory*, arXiv:hep-th/9705102v1, [PDF](https://arxiv.org/pdf/hep-th/9705102) | Section 3, printed pp.11–13, equations (3.7)–(3.23), including gauge-invariant class-function kernels, sewing, boundary Vandermonde factor and center projection | Supplies the gauge-invariant cylinder sewing mechanism. That source has continuum Casimir weights; PS3 derives the finite Wilson Bessel weights directly and does not replace the actual kernel with a continuum one before the limit. |
| S5 | NIST *Digital Library of Mathematical Functions*, [§10.40](https://dlmf.nist.gov/10.40) | Equation 10.40.1 and its fixed-order large-argument scope | Used for fixed-representation Bessel asymptotics. Uniform summability in PS3 uses the inherited Bessel order inequality separately; fixed-order asymptotics are not promoted to an all-spin estimate. |
| S6 | N. Aronszajn, *Theory of Reproducing Kernels*, Trans. AMS 68 (1950), 337–404, [paper scan](https://pages.stat.wisc.edu/~wahba/stat860/pdf2/aronszajn.pdf) | Section 8, printed p.361, product-kernel Theorems I and II and proofs; actually viewed the rendered scan of PDF page index 25 | Tensor-product features followed by diagonal restriction preserve positive definiteness. PS4 then gives its own actual marginal normalization and semigroup row-sum comparison. |
| S7 | E. B. Davies and B. Simon, *Ultracontractivity and the Heat Kernel for Schrödinger Operators and Dirichlet Laplacians*, J. Funct. Anal. 59 (1984), 335–395, [author-hosted PDF](https://math.caltech.edu/SimonPapers/173.pdf) | Section 3, printed pp.343–346, Theorem 3.1 proof, ground-state measure change and Theorem 3.2, especially the kernel/operator equivalences | Distinguishes a spectral bound from a ground-state-normalized heat-diagonal bound. No Schrödinger hypothesis is asserted for Wilson without proof, and no Wilson ultracontractivity estimate is obtained. |
| S8 | D. A. Levin and Y. Peres, with contributions by E. L. Wilmer, *Markov Chains and Mixing Times*, second edition, [author page](https://darkwing.uoregon.edu/~dlevin/MARKOV/), [author PDF](https://pages.uoregon.edu/dlevin/MARKOV/mcmt2e.pdf) | Printed p.161, Lemma 12.2 spectral representation; printed pp.163–164, Theorem 12.4 and complete proof through (12.13) | The proof retains stationary-density factors when passing from spectral to relative pointwise control. PS5 constructs an exact closed-path signed-posterior countercontrol with a uniformly fast full nonvacuum spectrum; it is not a restatement of a mixing-time theorem. |

## Retrieval status and trace

SciSpace was used for discovery of temporal-twist/electric-sector papers.
The relevant discovered paper identifier was
t-hooft-loops-electric-flux-sectors-and-confinement-in-su-2-4zb5ayhszt.
The paper itself was then read from its primary arXiv source. SciSpace did
not supply an independent mathematical audit.

Browser/search retrieval references retained for coordinator follow-up:

| ID | Retrieval references |
|---|---|
| S1 | turn948354299view2; turn616637720view0; turn964453707view2 |
| S2 | turn948354299view1; turn153501317view3 |
| S3 | turn948354299view0; turn964453707view0 |
| S4 | turn253094415view0; turn153501317view2; turn616637720view1; turn616637720view2 |
| S5 | turn897480520view0 |
| S6 | turn821699180view1; turn245029123search40; successful local PDF download and rendered p.361 inspection |
| S7 | turn821699180view0; turn253094415view1; turn253094415view2; turn153501317view1 |
| S8 | turn292244033search0; turn292244033search4; turn693713188view0; successful local PDF download and direct text inspection of the listed pages |

The AMS-hosted Aronszajn URL failed through web open (turn153501317view0).
The Wisconsin scan had no usable web OCR; screenshots were requested, and a
direct download plus local page rendering supplied the actual proof read.
The local PDF is 5,792,078 bytes. No claim of reading the entire article is made.

Several web opens of the Levin--Peres PDF failed, including
turn255339799view0 and turn417890759view0. The linked author PDF was successfully
downloaded through Python urllib: 4,855,824 bytes, 461 PDF pages. Printed
pp.161,163–164 were then read from the PDF text. The failed web retrievals
are not counted as proof reads. No theorem was inferred from a search snippet.

Thierry Lévy's arXiv:1912.06246 was a discovery-only side read. Its introduction
and discussion of its survey scope were inspected; it is not a proof dependency.

## Local baseline reads and deduplication

Read from the actual baseline commit:

- AGENTS.md, STATE/entry instructions, APO20/ETD33 exact entries and README.
- Complete APO20 signed_admission report: the six-edge detector, SO(3)-neutral
  algebra and relative-homology selection are inherited.
- APO20 source_price SP5: the finite unpinned gauge-invariant chord-degree
  pointwise source price is inherited.
- Complete ETD33-GAUSS physical-transfer report: gauge projector, exact Perron
  scalar, sector labels and trace reconstruction are inherited.
- Complete ETD33 wilson_high_modes report: nonlinear separator messages and
  actual-marginal completion are inherited.
- Complete ETD33 fisher_completion report: the rare *slow* mode controls,
  actual half densities and complete-source adapters are inherited. PS5 is
  different because every nonvacuum physical eigenvalue equals the same fixed
  q<1 while the closed-path signed source eigenvalue tends to one.

The Bessel order inequality and Fourier-positive prior guard are inherited
cards rather than fresh proof-retrieval events. Ordinary gauge invariance is
never replaced by independent-link SO(3) invariance.

The complete concurrent ETD34 open-bridge report was additionally read at
commit 5f0f9b7cef0a39c33ccd5832fc53e4808fc27c54 after the coordinator flagged
it during assembly. Its physical bridge-Gram spectral comparison is a
different gate from the signed two-endpoint posterior norm. It supplies a
compatible direct spectral route and is not re-counted as one of PS1–PS5.
The coordinator will renumber this new combined packet as ETD35.

## Publication boundary

The incoming directory contains scratch source copies for reading and local
baseline deduplication. It is **excluded from the deliverable manifest**.
Publish only the top-level original report, code, result JSON, ledger, README,
run log and scoped review. Do not publish the downloaded copyrighted PDFs.
