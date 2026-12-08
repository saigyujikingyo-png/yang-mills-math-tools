# ETD33-HM source cards and three-lab refresh

Read date: 2026-12-08. Source reading is not a call to a named external model. No independent external model audit or Lean execution occurred. The mathematics in REPORT.md is proved there; sources identify mechanisms and scope, not a substituted authority.

## Repository intake and overlap exclusions — zero new-event count

1. Initial live head: `a2ab6fc7dd543155b6affefe624bcf6f0e9583b8`; preceding published packet: `907ed433daecfd4f1077455d5f211dc6efa4c719`.
2. Full ASR20 coarea/tail appendix read through the GitHub connector at the initial live head: `research/convergence-airy-gccr-20261206/actual-signed-reserve-twenty-20261208/coarea_tail/REPORT.md`. Its finite-source reweighting price is intake. Its mean energy estimate was not promoted to a source-uniform bound here.
3. [ETD12 SW3 full primary repository proof](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c85a4c718ca125455c39d5cc882dc70f04e14997/research/convergence-airy-gccr-20261206/etd12-source-response-20261206/sweep/SW3-RESULT.md), blob `4a61292bebe2f8ba5c5caca02e4a1b0da8e3403a`. Fully read. Existing results: positive polynomial and Poisson envelope, arbitrary positive integral stability, class log-odds/affinity errors, same-Haar-space Perron normalization, boundary polynomial degree and source caveats. These receive **zero** new count. Its warning about changing actual marginals is the specific unresolved interface addressed in HM3.
4. Repository `methods/spin-cutoff.md`, full card read. Existing short-circle trace/purity and relative all-spin tail certificate receive zero count.
5. Current AGENTS/workflow/method documents and the previous WORD-LEDGER lab cards were used to identify scope and overlap. Refreshing provenance is not a theorem event.

## Three public lab method artifacts — refreshed, zero event count

All three exact files were reopened through GitHub, their returned blob SHA checked, and the returned complete file text read. These are public method artifacts; they are not conversations with OpenAI, Anthropic, or DeepMind research models.

| Lab artifact | Exact pinned URL and returned blob | Actual scope used |
|---|---|---|
| OpenAI `math`, `lean/docs/119.md` | [Commit 231fff3d84657fd4e36282e32c099d048bbe6b68, exact file](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/119.md); blob `e8de61a6f182c52430a35f4792c84eba2b14e08d` | The statement assumes independent symmetric cube-noise structure. We retain the lesson to inspect tensorization and independence hypotheses. No cube contraction coefficient is transferred to Wilson links. |
| Anthropic `fermats-last-theorem`, `FinalCheck.lean` | [Commit 6e837e75355538c7f80bab5b956861e86c4eacc2, exact file](https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/FinalCheck.lean); blob `3ffbd60b8f9736f5569e4dd4774701a114d18266` | Final theorem statement/conversion and axiom-print guards are a reproducibility example. This packet is not Lean-checked and imports no FLT result. |
| Google DeepMind `superhuman`, `aletheia/README.md` | [Commit cec5818b73529a492d37c2cdc09e45d21dd368a0, exact file](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md); blob `9b9cf60ca3c63b00590ae494c95c9a8892b99652` | Released prompt/output attribution and the qualification of two illustrative outputs. This supports a provenance discipline only; no unpublished model access or validation is claimed. |

The previous packet's further capacity/ACGKMP source cards are reused context only and were not falsely listed as fresh full-text reads here.

## Mathematical primary reading cards

### P1 — Amos-type Bessel ratio bounds

K. Hornik and B. Grün, *Amos-type bounds for modified Bessel function ratios*, Journal of Mathematical Analysis and Applications 408 (2013), 91–101, DOI `10.1016/j.jmaa.2013.05.070`.

[Author paper in PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC4047631/).

The initial successful retrieval returned the article, including the ratio definition and Amos-type algebraic comparisons. The bounds and the Riccati mechanism were inspected; a later reopen returned a reCAPTCHA page and is recorded as a failed repeat, not as additional reading. The packet proves the two elementary comparisons used in HM1 independently, including the no-crossing argument for the lower bound. It does not import every refinement or optimality result in the article. Web reference of the successful article read: `turn495608001view0`.

### P2 — Chebyshev/Remez interval control

T. Erdélyi, *Remez-type inequalities and their applications*, Journal of Computational and Applied Mathematics 47 (1993), 167–209.

[Author-hosted full paper PDF](https://people.tamu.edu/~terdelyi/papers-online/JCAM.pdf).

Read the introduction and section 3, specifically Theorem 3.1, the explicit Chebyshev formula, interval equality cases, and the discussion of alternation/zero-counting for exterior estimates. The paper is a research survey by an author of the underlying inequalities. Only the classical one-interval extrapolation mechanism is used; HM2 supplies its short proof. No general measurable-set extrapolation is assumed. Web references: `turn701020905view0`, `turn726214404view1`.

### P3 — Actual transfer Hilbert space and character positivity

M. Lüscher, *Construction of a selfadjoint, strictly positive transfer matrix for Euclidean lattice gauge theories*, Communications in Mathematical Physics 54 (1977), 283–292. The uncertain DESY report number is omitted; the primary PDF, title, journal, volume and pages identify the source.

[DESY primary full PDF](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf).

Read the gauge-field `L2` Hilbert space, integral kernel form, Proposition 1, and its reduction to single-link character positivity, equations (17)–(23). Then read the character multiplicity argument and the reconstruction/gauge-invariant subspace discussion. This is the primary mechanism for separating unrestricted boundary-source multiplicities from invariant sources in HM5. Its physical transfer statement is not identified with the nonsymmetric conditional expectation operator of HM3. The elementary Hilbert-space and nullspace proofs in this packet are explicit. Web references: `turn495608001view1`, `turn990369075view1`, `turn976798125view0`.

### P4 — Exact sublattice locality

M. Lüscher and P. Weisz, *Locality and exponential error reduction in numerical lattice gauge theory*, JHEP 09 (2001) 010, hep-lat/0108014.

[Original paper, arXiv PDF](https://arxiv.org/pdf/hep-lat/0108014).

Read section 2 and sections 3.1–3.3, especially the exact boundary-conditioned sublattice integral (3.6) and the hierarchical integration identity (3.7). The paper's numerical application is SU(3). HM4 imports the locality/Fubini mechanism, not its numerical efficiency results or a spectral gap. It explicitly keeps common exterior reintegration as a direct-integral or added-separator obligation. Web references: `turn701020905view1`, `turn990369075view0`.

### P5 — Singular-value discovery and access boundary

D. K. Crane, M. S. Gockenbach and M. J. Roberts, *Approximating the singular value expansion of a compact operator*, SIAM Journal on Numerical Analysis 58 (2020), 1295–1318, DOI `10.1137/18M1226002`.

[Authors' institutional record and abstract](https://digitalcommons.mtu.edu/michigantech-p/2031/).

The complete institutional abstract and bibliographic record were read. The publisher full-text URL was inaccessible in this session; no full proof was read and no Galerkin convergence rate from that paper is used. Its distinction between operator-norm approximation and singular-vector approximation motivated checking the exact rotor spectrum. The actual rank lower bound HM5.1 is proved by a one-paragraph nullspace argument.

C. Eckart and G. Young, *The approximation of one matrix by another of lower rank*, Psychometrika 1 (1936), 211–218, DOI `10.1007/BF02288367`.

[Publisher bibliographic record and abstract](https://www.cambridge.org/core/journals/psychometrika/article/abs/approximation-of-one-matrix-by-another-of-lower-rank/B29672E1EDD0FA1B7611D4DFAFC321B3).

Only the record/abstract was available. It concerns the classical matrix problem; it is not represented as a newly read proof of a compact-operator norm theorem.

## SciSpace discovery — not proof certification

The SciSpace connector was used for Remez and compact-operator singular-value searches. Useful discovery records included:

- Borislav Bojanov, *Elementary proof of the Remez inequality* (1993), discovery ID `elementary-proof-of-the-remez-inequality-3xp5475n4t`.
- Crane–Gockenbach–Roberts (2020), discovery ID `approximating-the-singular-value-expansion-of-a-compact-el5i3ba07k`.
- `on-low-rank-approximation-of-linear-operators-in-p-norms-and-vudv6wmp4o` was discovery only.

The connector abstracts were followed by the original/author sources above. A broad Wilson-truncation search also returned papers whose theorem hypotheses were not inspected; none of their claims was used. Discovery-only records, unsuccessful PDF opens, and metadata do not count as independent mathematical results.

## Community scope check

[MathOverflow, Remez-type inequality, question 501380](https://mathoverflow.net/questions/501380/remez-type-inequality), asked 2025-10-08. Read the question's missing-hypothesis issue and the answer distinguishing an interval from a union of separated intervals. This is a hypothesis warning, not the proof source for HM2. Web reference `turn701020905view2`.

## Claim-to-source mapping

| Return | External mechanism | New packet contribution | Unpaid condition |
|---|---|---|---|
| HM1 | P1, standard SU(2) Fourier integral | Explicit Casimir-scale mixture tail and usable cutoff for a true conditional staple field | Arbitrary sources depending on the selected link are not covered |
| HM2 | P2; community interval warning | Necessary degree `Omega(beta)` for a relative positive all-source certificate | This does not lower-bound every weighted `L2` approximation scheme |
| HM3 | P3 Hilbert-space distinction; old SW3 warning | True-marginal sub-Markov approximation and full signed operator error | Actual marginals/Gram integrals are retained, not calculated |
| HM4 | P4 exact conditional locality; old SW3 polynomial | Interior-separator exact-message frame with all-source operator tail | Cross-cut sources/exterior paths/class indicators must remain in the factorization |
| HM5 | P3 character spectrum; P5 abstract only | Exact rotor rank cost, invariant-source multiplicity correction, U(1) control | Not a lower bound for the interacting four-dimensional physical transfer rank |

## Same-team review — zero additional event count

The root agent read HM1–HM5, checked the main constants, and corrected the uncertain DESY report number. The fisher_completion and seam_response agents separately reviewed HM3/HM4's true-marginal domination and exact-message Gram construction. The seam_response review led to precise wording about marginalizing a common exterior and retaining the other original discrete labels. These are internal checks by agents in this session, not an independent external model review, and add zero ETD events. The executable `check_high_modes.py` was frozen after its successful run for the root agent's fresh replay.
