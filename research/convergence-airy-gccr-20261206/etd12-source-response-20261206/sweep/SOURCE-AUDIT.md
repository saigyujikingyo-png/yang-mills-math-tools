# ETD12 sweep source audit and reading scope

This report distinguishes retrieval, precise statement extraction, partial proof inspection, new elementary derivation, finite exact arithmetic and kernel verification. It does not certify the full mathematics of Family 381.

## Family 381 provenance

- Repository: `openai/math`.
- Exact commit: `14ea6cac63e09eabec378c78c21b8c106640cc33`.
- Commit timestamp: `2026-12-05T00:56:16Z`. The manuscript folder names carry December 4, 2026.
- Resolution: the REST commit endpoint resolved the short hash. A failed Git-data short-hash request was not treated as evidence of a missing commit.
- Exact folder: `preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/`.
- PDF blob `2dab3133877991780e3b116c027013fd14532d73`; 871950 bytes. Raw-PDF web reading failed; the public build sources supplied the requested exact statements.
- Build tree `13db6be3c784cc67c9ef34bc8cfa0936f838f410` was retrieved untruncated.

| File | What was actually read | What is not claimed |
| --- | --- | --- |
| `README.md` | Entire supplied summary and source links | A theorem proof |
| `lean/docs/381.md` | Entire scope index | Kernel replay or coverage beyond the advertised scope |
| `ComparatorChallenges/SmoothPoincare.lean` | Entire challenge statement | That a comparator stub proves or disproves the full package |
| `F-pack.tex` | Definition of D_W(n), `F:width` statement and its complete dimension/area proof | Independent validation of all referenced category/gluing lemmas |
| `F-sweep.tex` | Definitions around D-adic completion, complete total-residue lemma and proof, and `eval:sweeps` statement | Complete verification of the long sweep construction and every preceding dependency |
| `F-integrate.tex` | Setup, grading/lift conventions and `thm:integration` statement | Complete proof of the enhanced-category construction |
| `F-intro.tex`, `F-weight.tex` | Retrieved and searched for navigation/context | Line-by-line full-paper verification |

The exact dimension bound is recorded in SW1; its unknown C depends on the fixed triangulation. Its global intersection count is not a local spin cutoff. The sweep theorem uses commuting **cohomological** operations and a leading isomorphism in a **Verdier quotient**, with no positivity, Hilbert norm or representation-tail budget. The Lean index identifies a distinct torus-filling/monopole-count route and does not advertise a formalized Wilson or `F:width` theorem. No claim about the number of independent human reviews was verified or repeated.

## Additional source returns

| Cycle | Source and actual read scope | Distilled operation | Return independently proved here |
| --- | --- | --- | --- |
| SW2 | Halko–Martinsson–Tropp, arXiv:0909.4061v2, full HTML available; fixed-precision/SVD setup, Frobenius tail statement and deterministic discussion read | Numerical rank requires discarded singular-value mass | Exact Wilson electric binomial tail and magnetic comparison cost |
| SW2 | NIST DLMF 10.25.2 and 10.40.1 formula pages | Positive Bessel series and fixed-order large-beta behavior | Character convolution normalization and exact rational coefficient intervals |
| SW3 | Glynn 1987, Stanford-hosted primary PDF, exponential-series application, tail statements and Proposition 1 geometric-tail proof; some PDF formulas have OCR noise | Bound the positive exponential tail directly | Shifted Wilson exponential envelope and the fully rederived rational tail inequality (8) |
| SW3 | Fox–Glynn 1988, Stanford-hosted primary PDF, truncation/normalization discussion and positive-weight algorithm setup | Preserve positivity and track normalization separately from tail truncation | Two-sector actual-source overlap comparison; no use of uninspected implementation constants |

SciSpace was used once after each saved trigger. Its returned IDs are in `LEDGER.json`. Where only an abstract was read, the result is discovery-only. In particular, no claim from the 2026 Kozic armillary-tensor paper enters any proof here.

## Assessment for the target

- `PARTIAL / ADOPTABLE-AS-METHOD`: global width/degree accounting, explicit interfaces, relative error budgets.
- `REFUTED-FOR-TARGET` applies to the **direct inference** from bounded local skein/spin width to a refinement-uniform finite-rank neutral Wilson interface. SW1 supplies an actual Wilson obstruction; this does not refute the topology manuscript.
- SW3 is a new independent quantitative return to the actual law: all-spin positive approximation, source-uniform relative density and common-scalar affinity control. Its final physical lower bound remains OPEN.

## Primary links

- https://github.com/openai/math/commit/14ea6cac63e09eabec378c78c21b8c106640cc33
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-pack.tex
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-sweep.tex
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-integrate.tex
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/lean/docs/381.md
- https://arxiv.org/html/0909.4061v2
- https://dlmf.nist.gov/10.25.E2
- https://dlmf.nist.gov/10.40.E1
- https://web.stanford.edu/~glynn/papers/1987/G87b.pdf
- https://web.stanford.edu/~glynn/papers/1988/FG88.pdf
