# Public-source scope and capability reuse

New primary source readings, 2026-12-07:

1. **NIST DLMF 10.25.2 and 10.32.2** — https://dlmf.nist.gov/10.25.E2 and https://dlmf.nist.gov/10.32.E2. Read definitions, positive power series and real-line integral, including Re(nu)>-1/2. OM1 derives the normalized SU2 Haar moment formulas and a rational positive-tail implementation. DLMF does not assert our Wilson, source or physical conclusions. The nu=0 representation at 10.32.1 supports the U1 finite control.
2. **Johansson (2018), Numerical integration in arbitrary-precision ball arithmetic**, arXiv:1802.07942v1 — https://arxiv.org/pdf/1802.07942. Read §2 including box enclosure, analyticity checks, bisection and Gaussian-error discussion; §3.2 about endpoint singularities and explicit tails. OM2 adopts direct inclusion and partitioning, with its own rational Riemann implementation. Arb is not installed or used, and its complexity guarantee is not imported. SciSpace discovery returned `numerical-integration-in-arbitrary-precision-ball-arithmetic-3frslj3q8u` and related hypergeometric references. Its abstracts were not substituted for the primary proof.
3. **Rényi (1967), On some basic problems of statistics from the point of view of information theory**, Fifth Berkeley Symposium, pp.531–543 — https://static.renyi.hu/renyi_cikkek/1967_on_some_basic_problems_of_statistics_from_the_point_of_view_of_information_theory.pdf. Read §§2–3, original prior-weighted posterior formulas and finite-product affinity proof (3.13), pp.533–538. OM3 transfers finite product normalization/accounting, not the source's statistical inference theorems.

Unavailable or not relied upon:
- Kakutani (1948), DOI 10.2307/1969123: indexed; JSTOR access returned no proof text. Not a proof dependency. OM3 uses finite Fubini products only.
- Hornik–Grün von Mises–Fisher ratio paper: search discovery; PMC retrieval hit a browser check. No concavity theorem from it is used. All coefficient estimates are proved directly.

Existing three-lab and community capability cards were reused at their recorded scope: OpenAI relative normalization/marked-source bookkeeping; Anthropic explicit failure/assumption ledger; DeepMind Aletheia generate–verify–revise and community verifier correction discipline, as linked in root RESEARCH-SOURCES.md. This subtask does not claim new private-model access, new upstream Lean verification or a full rereading of those collections. The parent coordinates fresh round-wide public provenance retrieval.

## Typed new adapters

- **OM-ACTUAL-MOMENT:** original two-link SU2 Wilson container, same retained source h, exact original score → exact conditional Bessel fiber and certified endpoint values. Physical twist and geometry remain unpaid.
- **OM-FIBER-INCLUSION:** positive original fiber denominator with explicit series tails → rational upper/lower projected-information enclosure, including actual outer source. Discrete time samples are not a path-integral bound.
- **OM-SCALAR-COUNTERCONTROL:** conditional product of original finite Wilson containers with common class label → normalized L tends to0 while common affinity tends to0 through prior imbalance. Refutes dropping priors; does not refute the physical gap.
