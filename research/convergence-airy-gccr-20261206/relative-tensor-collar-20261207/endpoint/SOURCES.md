# ES1–ES3 source-return ledger

Date: 2026-12-07. All three returns below arose from an identified obstruction during this round. Primary texts were actually opened, not inferred from a title. This file uses source URLs for reproducibility; transient retrieval references are also recorded for the parent to reopen before web citation. Three-lab/community directory refresh is owned by the parent and is not counted again here.

## ES1 — CARD-ES-FISHER-BINGHAM-ENDPOINT

- **Trigger:** R10's free-Haar first moment is unavailable at R9's fixed endpoints.
- **Discovery:** SciSpace search on quaternion Fisher–Bingham normalization and boundary linear terms returned Yuan, Kume–Wood, Kume–Preston–Wood and Chen–Tanaka. These discovery snippets were not used as proof.
- **Primary text actually read:** Kent, Ganeiber and Mardia, arXiv:1310.8110v1 (2013), [full text](https://arxiv.org/pdf/1310.8110), §4.1 Eq. (4.1), §5.3 Eqs. (5.1)–(5.2), §6. Author-deposit metadata independently found at [White Rose](https://eprints.whiterose.ac.uk/id/eprint/123206/), identifying the accepted manuscript underlying JCGS 27(2), 291–301 (2018), DOI 10.1080/10618600.2017.1390468.
- **Additional formula source:** [DLMF §10.29](https://dlmf.nist.gov/10.29), Eqs. (10.29.1)–(10.29.2); [DLMF §10.32](https://dlmf.nist.gov/10.32), Eq. (10.32.2).
- **Operation imported:** linear-plus-quadratic density on S3; quaternion quadratic realization of SO3 rotation statistics; Bessel recurrence and integral. No source theorem about Yang–Mills, confinement, simulations, or favorable endpoint frequency is imported.
- **Return:** exact original-Wilson boundary carrier J_W(H,M), mean Ad_g=(I3/I1)Ad_q for source-independent carrier, a nonzero first-order endpoint term, and the correctly centered exponential bound.
- **Validation:** exact rational quaternion decomposition and Bessel-series/moment checks in checks.py. Arbitrary private source retained inside J_W; no assumed Haar source law.
- **Residual:** stiff boundary fields still cost linearly; need collar integration (ES2).
- **Status:** ADOPTABLE finite carrier identity; physical statistics OPEN.
- **Retrieval refs:** `turn437522264view1` (Kent full text); earlier detailed openings `turn973642376view0`, `turn876160909view1/2/3`; `turn437522264view0` (DLMF recurrence), `turn990419647view2` (DLMF integral). All retrievable URLs above suffice independently.
- **Failed access logged:** CVPR2022 FisherMatch supplement was discovered but its PDF open returned Internal Error. It supports no claim in this package.

## ES2 — CARD-ES-CENTER-PARITY-COLLAR

- **Trigger:** ES1 reveals order-one first response under stiff endpoints; a naive two-sided sup-density bound can exceed one even for useful collars.
- **Primary text actually read:** Hnybida, *Spin Foams Without Spins*, arXiv:1508.01416v2 (2016), [full text](https://arxiv.org/pdf/1508.01416), §II Eq. (4), and the character/Haar setup immediately around it.
- **Operation imported:** complete dimension-weighted Wilson Bessel character expansion. The representation center character and elementary convolution norm estimate are derived in ES2 using the inherited ETD16 R7 envelope.
- **Hard source scope:** the paper's formal BF-limit discussion and asymptotic expression Eq. (5) are **not** used to prove a uniform large-spin or continuum bound. Our tail envelope is inherited R7, and its even/odd sums are exact rational functions.
- **Return:** two-sided even-core carrier eL eR+oL oR; all-spin E(q), O(q), and eta. At q=1/10 the returned eta<0.368 works where the unfiltered norm is >1.276.
- **Validation:** rational tail identities and paired-center checks; every odd×odd term kept; actual collar residual e^{±C} retained.
- **Residual:** shared roots and non-individually-even sources require exact joint sewing (ES3).
- **Status:** ADOPTABLE finite conditional filter; actual good-collar event OPEN.
- **Retrieval ref:** `turn179728739view0` (full text).

## ES3 — CARD-ES-SOURCE-CURRENT-SEWING

- **Trigger:** multiplying local filters double-counts shared root carriers; globally neutral positive sources can inject two-ended center currents.
- **Primary text actually read:** Chelkak, Cimasoni and Kassel, *Revisiting the combinatorics of the 2D Ising model*, arXiv:1507.08242v3 (2017), [full text](https://arxiv.org/pdf/1507.08242), §1.2 Eq. (1.2), printed pp. 4–5.
- **Operation imported:** finite sign averaging into even subgraphs and bookkeeping of signs along cuts. The quaternion-dependent source-current formula is proved directly in ES3, not quoted as an Ising result.
- **Hard source scope:** no Pfaffian determinant, planar integrability, high/low-temperature dual critical threshold, nor Ising mass-gap estimate is used for 4D SU2.
- **Return:** actual positive common law Q proportional F prod E; exact b=E_Q prod r for individually even cores; precise W_partialJ source ledger for general sources; no norm price for retained even core tensors. Collar residuals and all scalar normalizers remain.
- **Validation:** exact finite center-fiber formulas with arbitrary positive sources; exact common-law reweighting; full SU2 Wilson allmode counterexample b[W]>0.1198 for an allowed positive local source.
- **Residual:** actual Q-weighted collar statistics and source admissibility in the eventual physical bridge. No P1/P2/P3 closure.
- **Status:** ADOPTABLE conditional sewing; globally-neutral-source shortcut REFUTED in an actual Wilson chain.
- **Retrieval ref:** `turn545234536view0` (full text).

## Evidence accounting

Three cycles only: ES1, ES2, ES3. Source retrieval, file writing, local script fixes, and subsequent cold review do not add cycles. Our checks are rational finite-algebra/analytic-tail checks; they are not independent external review, Monte Carlo, or Lean verification. The actual probability of a good collar count is not measured. The exact finite center-fiber controls are explicitly distinguished from the full SU2 Wilson source counterexample, whose error is bounded using the entire character series.
