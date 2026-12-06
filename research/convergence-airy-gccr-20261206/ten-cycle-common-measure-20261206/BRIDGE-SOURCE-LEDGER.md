# Source ledger for BC1–BC3

Date: 2026-12-06. These are actual retrieved public primary texts. No access to unpublished models, hidden reasoning, or provider-internal results is claimed. The sources supply proof operations; the specialized transfer statements are proved in `BRIDGE-CAPACITY.md`.

## BC1 — surviving-law obstruction

- **Triggered problem:** A stationary mean of useful losses does not quantify the distribution selected by long survival.
- **Retrieved source:** Persi Diaconis, Kelsey Houston-Edwards, Laurent Saloff-Coste, *Analytic-geometric methods for finite Markov chains with applications to quasi-stationarity*, ALEA 17 (2020), 901–991.
- **Primary URL:** https://alea.math.cnrs.fr/articles/v17/17-35.pdf
- **Actual read scope:** §7.1, Lemma 7.1, formulas (7.2)–(7.3), and its proof; the invariant product of left and right eigenvectors. Introductory context also read. No claim to have audited the whole 91-page article.
- **Tool references:** `turn339207736view0`, `turn339207736view1`, `turn339207736view2`.
- **Distilled operation:** Keep the actual positive eigenfunction in a Doob transform and distinguish invariant weights from the law selected by killing.
- **Return:** Exact even-kernel Doob law, soft-killing quadratic form, and a strict positive PSD center-symmetric mean-loss counterfamily.
- **Not imported:** Any convergence estimate requiring an already positive mixing rate. Kontoyiannis–Meyn (https://arxiv.org/abs/math/0209200) and Diaconis–Miclo (https://www.numdam.org/articles/10.5802/afst.1472/) were search leads, not proof inputs.

## BC2 — avoid assuming the even physical gap

- **Triggered problem:** To make killing effective one must pay escape from bad regions, but a global even-sector Poincaré gap would risk circularity.
- **Retrieved source:** David Aldous and James Allen Fill, author-hosted *Reversible Markov Chains and Random Walks on Graphs*, Ch. 8 §1, Theorem 8.1.
- **Primary URL:** https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch8.S1.html
- **Actual read scope:** The theorem and its telescoping/Cauchy–Schwarz proof; the discussion of weighted path lengths. No claim to have audited the whole book.
- **Tool reference:** `turn992663994view0`.
- **Distilled operation:** Bound quadratic forms by routing and exposing resistance/congestion. Adapt routes to an absorbing ground, rather than compare arbitrary pairs.
- **Return:** A grounded-path sufficient condition with explicit constant, a continuous edge-occupation formulation, and an 8-state positive transfer family whose even gap vanishes while grounded killing remains uniformly positive.
- **Original precedent located but not used as a read proof:** Diaconis–Stroock (1991), *Geometric bounds for eigenvalues of Markov chains*, https://www2.stat.duke.edu/courses/Spring06/sta395/DiacStro1991.pdf . The accessible copy was scanned; the author-book proof was used instead. Search/open references: `turn507936102search3`, `turn507936102search4`, `turn627043679view0`. No evidence claim rests on the scanned screenshots.

## BC3 — unknown Perron weights

- **Triggered problem:** BC2's actual conductances require the unknown Perron eigenfunction. A convenient positive trial density cannot replace it without an error budget.
- **Retrieved source:** Matthias Keller, Yehuda Pinchover, Felix Pogorzelski, *Criticality theory for Schrödinger operators on graphs*, arXiv:1708.09664v1; published in J. Spectr. Theory 10 (2020), 73–114.
- **Primary URL:** https://arxiv.org/pdf/1708.09664
- **Publication metadata:** https://doi.org/10.4171/JST/286 (the DOI open failed in this run; metadata appeared in search, and the arXiv primary PDF was successfully opened).
- **Actual read scope:** Proposition 4.8 and its proof, including the residual multiplication term; surrounding definitions and Remark 4.9; the path/resistance argument in Lemma 5.9 was also exposed by the retrieval and read as supporting context.
- **Tool references:** `turn370813267view0`, `turn241520158view0`; targeted search refs `turn387500441search1`, `turn551711782academia5`.
- **Distilled operation:** A positive trial transform creates an explicit local residual rather than a free Markov normalization.
- **Return:** The actual-kernel inequality $\|T_-\|/\lambda_+\le1-d_h+\varepsilon_h$, with exact rational tests and a strict counterexample to omitting $\varepsilon_h$.
- **Not imported:** Criticality, transience, infinite-graph Hardy constants, or a Yang–Mills applicability claim from the source. The finite transfer proof is independent algebra supplied in the accompanying note.

## Claim discipline

The files state separately: exact identities; finite theorems; finite controls; and still-open physical-scale input. A citation to a general Doob/Hardy/path theorem does not certify the Wilson constants. Source summaries are short; no extended source text has been reproduced.
