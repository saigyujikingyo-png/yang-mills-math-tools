# HJ1–HJ3 primary-source and method ledger

Date 2026-12-07. Frozen repository base `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`.

The three event records distinguish actual obstacle → primary retrieval → new return from cold review and replay. Laboratory/community refresh for the parent group's complete quota is performed by `/root`; this child does not claim three additional laboratory searches or private model access. The inherited repository's public-model cards are reused only for common-scalar preservation, source discipline, and adversarial proof review.

## HJ1: invariant projection rather than pairwise sewing

- **Trigger file:** `HJ1-TRIGGER.json`, written before the actual search/open calls.
- **Primary:** Robert Oeckl and Hendryk Pfeiffer, *The dual of pure non-Abelian lattice gauge theory as a spin foam model*, arXiv:hep-th/0008095v2, 15 January 2001. <https://arxiv.org/pdf/hep-th/0008095>.
- **Actual read:** §2.4, Proposition 2.5 and proof, PDF pp. 8–9; surrounding Peter–Weyl definitions and normalized Haar convention. Text retrieved as `turn106731715view0` and `turn838295474view0` after search `turn482704459search13`.
- **Exact source scope:** Compact or finite group, finite-dimensional unitary representation; Haar average is orthogonal projection onto trivial components. No positivity of each spin-foam term or infrared quantitative theorem is imported.
- **Extracted operation:** Keep the complete six-factor tensor product and sum invariant channels before evaluating its boundary scalar.
- **Our return:** HJ1.4–HJ1.5, source insertion retained; auxiliary six-endpoint connected cumulants and a dimension-five fundamental invariant space. The cumulants are not bare log-kernel activities or actual-Wilson occupation statistics.
- **New obstruction:** A complete positive kernel still has an unpaid relative marked scalar, motivating HJ2.

## HJ2: competing-center saddle with whole-spin calibration

- **Trigger file:** `HJ2-TRIGGER.json`, written before the heat-kernel primary retrieval.
- **Primary:** Adam Nowak, Peter Sjögren and Tomasz Z. Szarek, *Sharp estimates of the spherical heat kernel*, arXiv:1802.09385v2, 2 September 2018; published J. Math. Pures Appl. 129 (2019), 23–33. <https://arxiv.org/pdf/1802.09385>.
- **Actual read:** Theorem 1, Corollary 2, §2 equations (1)–(2), §§4.2–4.4, including the endpoint-image remainder proof. `turn221340191view0`, `turn488336970view0`.
- **Exact source scope:** Unit spheres, area measure, generator Delta. We multiply by `Vol(S3)=2pi²` and replace the source time by `t/2` to match probability Haar and Delta/2.
- **Extracted operation:** Use the circle image formula and separate the antipodal images; combine a uniform global heat bound with an off-cut Laplace expansion.
- **Our return:** A shared-link six-factor relative asymptotic with the entire prefactor and exponent; unequal fixed clock shapes included. For equal clocks and one mark the exponent is `5pi²/(12t)`, not the fictitious series exponent `pi²/(12t)`.
- **New obstruction:** Positive prefix alone does not control the relative scalar uniformly in retained boundaries; a simultaneous boundary geometry and source price are needed, motivating HJ3.

## HJ3: simultaneous geometry and explicit source charge

- **Trigger file:** `HJ3-TRIGGER.json`, written after the HJ2 return and before the actual primary reads below. Hamilton appeared in an earlier joint search result; only the subsequent primary retrieval/read is counted here.
- **Primary A:** Peter H. Schönemann, *A generalized solution of the orthogonal Procrustes problem*, Psychometrika 31 (1966), 1–10. <https://web.stanford.edu/class/cs273/refs/procrustes.pdf>.
- **Actual read A:** §§1–2, pp. 1–5, including trace maximum, repeated singular values, and nullspace freedom. The web PDF had no extractable text; it was downloaded and pages rendered/OCR-read with `pdftoppm` and `tesseract`. Original local PDF/OCR/image files are reading intermediates, **not intended for repository publication**. Public ref `turn523497676view0`.
- **Exact scope A:** Orthogonal Procrustes over O(n), including deficient rank; not restricted to SO(n), and not a gauge-field probability estimate.
- **Primary B:** Richard S. Hamilton, *A matrix Harnack estimate for the heat equation*, Comm. Anal. Geom. 1 (1993), 113–126. <https://intlpress.com/site/pub/files/_fulltext/journals/cag/1993/0001/0001/CAG-1993-0001-0001-a006.pdf#page=3>.
- **Actual read B:** Theorem 1.1 with its Bochner/maximum-principle proof, and Corollary 4.4 with its nonnegative-sectional-curvature/parallel-Ricci hypotheses. The direct unfragmented PDF open failed; the indexed primary PDF at `#page=3` successfully returned the main text as `turn523497676view1`.
- **Exact scope B:** Positive heat solutions on a compact manifold; the round S3 satisfies both relevant curvature conditions. Initial heat-delta singularity is handled by positive-time smoothing then a limit. The source uses Delta, not Delta/2.
- **Extracted operation:** Optimize a *single common* orthogonal map for all six centers; control its log-kernel change using the heat log-gradient, then retain the exact transformed source scalar.
- **Our return:** HJ3.2, HJ3.7–HJ3.12. This preserves all marks and the actual scalar-tilted common outer law; favorable occupation and multi-link sewing remain OPEN.

## Internal reading and exclusions

`AGENTS.md`, `RESEARCH-WORKFLOW.md`, ETD17's heat-clock manuscript and the concurrent integration were actually read. Unit-S3 Delta/2 normalization and the repaired source-current guard were checked explicitly. Cold reviews, cross-task corrections, code replays, OCR recovery and publication preparation add zero cycles. No production Wilson simulation, external Fable audit, original-source-theorem certification, or new Lean replay is claimed.
