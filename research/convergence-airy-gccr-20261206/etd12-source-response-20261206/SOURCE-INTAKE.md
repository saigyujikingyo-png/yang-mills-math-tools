# Incoming Neon cards — exact source intake and provenance

Read the source as a theorem with input types, not as an institution label. This round refreshed public OpenAI, Anthropic and Google sources, used SciSpace for obstacle-directed discovery, and followed the useful hits to primary mathematical sources. No private model outputs or unpublished reasoning were accessed.

## Four incoming cards

| Incoming card | Primary source actually obtained | Precise scope correction | Adopted return |
| --- | --- | --- | --- |
| Family 381 monopole/tag | [`D-cohom.tex`, Lemma 12.1](https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Polynomial-monopole-degrees-and-infinitely-many-exotic-four-spheres-December-4-2026/build/D-cohom.tex), plus equations, clean endpoint and spinor-moment sections | Torsion-to-free equivariant current cohomology, prescribed charge support, SU(2)^4 spinor problem. Clean endpoint also requires absence of **all lower-charge solutions**. Not an automatic Wilson cumulant identity. | [TC1 card](tags/CARD-OAI381-TAG-AUDIT.md), actual noncommuting Haar contact and finite-difference budget |
| Family 381 sweep/rank | [`F-pack.tex`, `F:width`](https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-pack.tex), sweep and integration sources | `log(1+D_W(n))<=C n^2 log(2+n)` for global intersection width on a fixed triangulation. No refinement-uniform C or local-spin-to-physical-rank map. | [SW source audit](sweep/SOURCE-AUDIT.md), actual rank/tail tests and positive all-spin envelope |
| Chiral RP | [Complete RP dependency trace](https://github.com/yang-mills-group/chiral/blob/d90e1031fbd7cd06372bf359678e60bb92065533/docs/su5-reflection-positivity-trace.txt), Appendix A, original `Roll.lean`, diagnostics/control records | Auxiliary buffered-even finite positivity, paid normalized actual/auxiliary comparison, then admissible limits. Representation and Comparator tests do not establish arbitrary quenched or source-tilted finite RP. | [CR source card](chiral/CARD-YMG-CHIRAL-RP-AUDIT.md), exact source cone, fixed-selector comparison and actual-source repair moment |
| November perturbative matching | [Review snapshot](https://github.com/yang-mills-group/submissions/tree/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/reviews/openai-20261104), original formal declarations and [November 15 manuscript](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf) | The manuscript **does** contain actual registered local RG remainder estimates (§§63–64); the missing step is the allowed representation/norm/support/source adapter for our global twist/repair mark. The November review is an AI initial draft, not a group-approved human assessment. | [PM source audit](matching/SOURCE-AUDIT.md), normalized connected rectangle, Doob budget and genuine Haar-star matching |

All four cards are **PARTIAL** for the physical target. Individual incorrect transfer claims are rejected with their exact scope; that does not refute the original external theorems. Source statements, repository-reported formal checks, our new finite proofs and independent human scientific validation are kept separate.

## Exact originals, version dates and reading limits

Family 381 full SHA is `14ea6cac63e09eabec378c78c21b8c106640cc33`. Git records 2026-12-05T00:56:16Z; the manuscript directories are dated December 4. [`lean/docs/381.md`](https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/lean/docs/381.md) explicitly describes a torus-filling/non-Abelian-monopole route different from the companion papers and a direct obstruction to diffeomorphism rather than a Yamabe calculation. We did not kernel-replay it. We did not verify or repeat the incoming claim of an exact external-human-review count.

The matching agent obtained the original November 15 **1,147-page** PDF and extracted its text. The file is 9,137,044 bytes; its computed SHA-256 is `1b010c933d7fa42ac693b6f3fba27ff1a7b9e32564d811ba5f66e10c814fac24`. Contents and the specified portions of §§7, 22, 63, 64 were read, not all 1,147 pages audited. The formal November archive is pinned at `c1bb5a5566b2bad9d593980d470439f815895317`. Full read-scope accounting is in the PM audit. Root re-read the review README to confirm its human-assessment boundary and re-read the chiral RP trace and Family 381 Lean scope.

The actual Alpöge–Sussman project is [ethanwsussman/Yang--Mills-LLM-experiment at 3932084](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/tree/3932084a9b82fc79466b4a2faad9ec032b637445). Its README was read and source entries located; it describes unfinished, incompletely vetted YM4 work. No new ultraviolet theorem from that project is credited as paying our physical gate.

## Public three-lab methodology refresh

- **OpenAI:** exact manuscript statement/proof location and formalization scope were separated before transfer. A source name or a successful formal target log does not identify our Wilson observable.
- **Anthropic:** the pinned [`zeta23/README.md`](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/zeta23/README.md) was re-read. It attributes the mathematics to Levent Alpöge and Ralph Furman and the Lean code to Claude; those contributions must not be conflated. We reused statement/proof separation, explicit certificate assumptions and provenance discipline. No number-theoretic theorem was imported into gauge dynamics and no new Claude session ran.
- **Google DeepMind:** the pinned [Aletheia public README](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md) was re-read for generator/verifier/reviser and output-provenance distinctions. The ten new cycles use that public workflow; they are not executions of Aletheia or all its listed examples.

## Original mathematics and discovery discipline

The mathematical returns use explicitly sourced mechanisms from Jaffe–Janssens (reflection cones), Burchardt (conditional cumulants), Faria da Veiga–O'Carroll and Chatterjee (actual Haar-cap denominator and normalized action moments), Freedman (conditional exponential budgets), Neumann/Bessel identities through NIST DLMF, Halko–Martinsson–Tropp (spectral-mass truncation), and Glynn/Fox–Glynn (positive exponential-tail budgets). Exact links and portions read appear in the three source audits and the TC1 ledger.

SciSpace did not locate the exact new Family 381/November manuscripts in some targeted queries. Related results were recorded as discovery-only; the requested statements came from primary GitHub source or original PDFs. No unrelated claimed Yang–Mills-gap abstract was promoted into a theorem. The Poisson certificates and finite proofs in this packet are independently derived with their source inspiration stated.

## Reusable source cards versus proof dependencies

The external source cards motivate operations. The finite inequalities in CR/PM/SW/TC have displayed elementary proofs, rather than assuming the whole external topology, chiral or continuum construction is valid. The only inherited repository inputs used in integration are the specifically scoped STAR1, AS3 and R9 facts; their source/normalizer/geometry guards remain visible in `ACTUAL-LAW-INTEGRATION.md`.
