# Integration review — ten actual common-measure ETD cycles

Date 2026-12-06. Baseline 15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9.
Reviewer: root agent, with three separate collaborating agent contexts.
These are internal independent derivations/reviews, not an external
Fable response, a human referee report, or formal verification.

## Scope of review and status

| Packet | Separate review actually performed | Accepted scope |
|---|---|---|
| CM01 | Wire agent read full proof and independently recomputed CM10; root read and reconciled it | Actual finite original-Wilson positive even-mixture probability bound, only for the specified free-slice tree/axis certificate |
| BC1–BC3 | Root independently checked every displayed identity, counterfamily, path constant and trial residual theorem | Finite transfer results; continuous integral/form identities with the explicit occupation domination hypothesis; no Wilson physical constant |
| RR1–RR3 | Bridge agent independently read proof and original Ueltschi rooted bound, reran verifier; root checked displayed derivations | Conditional same-law transfer bounds and finite controls; actual Wilson fast integration and likelihood hypotheses remain unpaid |
| WS1–WS3 | Relative-RG agent independently read proof and reran verifier; root checked source multipliers and normalization | Actual local Wilson conditional attenuation for eligible sources, exact structural countercontrols, conditional repeated-source budget |

Separate records:
[CM01 review](CM01-INDEPENDENT-REVIEW.md),
[RR review](BC-REVIEW-OF-RR.md),
[WS review](RR-REVIEW-OF-WIRE.md).

After those ten cycles completed, the concurrent 6.2 ETD08 proof arrived
at de79e8b. It received three directed reviews:
[UV obstruction](CONCURRENT-ETD08-UV-REVIEW.md),
[layer/joint representation](CONCURRENT-ETD08-LAYER-REVIEW.md), and
[soft-killing/entropy](CONCURRENT-ETD08-ENTROPY-REVIEW.md).
The root derived the CI1–CI5 joint corollary in
[CONCURRENT-INTEGRATION.md](CONCURRENT-INTEGRATION.md); the relative-RG
reviewer independently checked its half-Lipschitz price, actual skeleton,
minimum placement, KL direction and thermal-row outer law. The review
also added the invariant-bad-set qualification and kept static-background
normalization explicit. These reviews and the additional exact law check
are not counted as new cycles. Later author code/check/state commits were
fast-forwarded through 223ea1e; the author executable was not rerun here.

## Root's BC derivation audit

1. Entrywise B=|T_-| is not the operator absolute value. For a symmetric
   nonnegative kernel, the top spectral value bounds the modulus of every
   Rayleigh quotient; thus ||T_-|| <= ||B|| = lambda_max(B). No PSD claim
   about B was used.
2. The actual Perron transform has invariant law phi^2. Expanding the
   surviving-edge term plus killing gives I-K exactly, including diagonal
   terms. Testing f=1 gives an **upper**, not lower, bound on the killing
   gap. The four-state counterexample preserves strict kernel positivity,
   positive definiteness and center decomposition.
3. BC2 weighted telescoping has exactly one undirected conductance per
   internal edge. The path load and ground-edge contribution give 112/9
   in the stated control family. Even gap 2e tends to zero while the
   actual local odd block has eigenvalue 7/8. Thus no even mixing premise
   is hidden in that example.
4. In continuous space, pushforward of half the symmetric ordered edge
   measure gives the right undirected energy. The occupation measure must
   be dominated by that measure. A path through isolated points generally
   has a singular occupation measure and is not a Wilson certificate.
5. For BC3, expanding the h-weighted edge energy contributes h(Bh), and
   its ground term adds h(T-B)h. The resulting exact multiplier is
   Th/(lambda_h h), with the residual sign **positive** in the upper
   spectral bound. The Rayleigh inequality lambda_h<=lambda_+ is used
   only after the nonnegative coefficient is established. Compact-space
   multiplication by continuous positive h is invertible.
6. The rational bad-h example strictly contradicts the unpriced claim.
   The near-h control certifies only the displayed finite transfer, not
   an actual Wilson estimate of d_h or epsilon_h.
7. Endpoint bridge prefactors, static-background mixtures, center-even
   spectral tails and physical-step scaling are explicitly left as
   separate requirements. An operator ratio cannot be silently upgraded
   to a uniform finite-time endpoint ratio or full H_0 contraction.

The root also reopened the original Doob and ground-state-transform
papers at the cited theorem locations. Their general conclusions are
not treated as Wilson hypothesis certificates.

## Repairs made before integration

- WS3 now limits the sewn universe to Omega_0={w0=0}; with backgrounds
  xi, the full law retains pi_xi Z_xi c_(xi,omega) q_(xi,omega), where
  Z_xi=<1,W_xi1>. The source q and sewn probability are distinct.
- WS2 states explicitly that A/B boundary link copies are different
  physical variables when the transfer period is at least two. A shared
  remaining exterior plaquette still prohibits simultaneous selection.
- RR2 uses fixed Gibbs marginals and a deterministic disagreement bound;
  no convergence claim for the coupled process itself is needed.
- RR1 uses a common version of conditional kernels and essential
  oscillations where appropriate. RR3 defines its logarithm by the
  controlled connected expansion, not merely by endpoint positivity.
- RR records Gaussian/gauge/background prefactors and the joint coarse
  observable obligation. In general E[product b_i | X] is not the
  product of the conditional means.
- CM01 retains its positive restored Wilson mixture and free/internal
  slice restriction beside every probability conclusion.
- The BC and WS executable checks reject Python -O so disabled assertions
  cannot produce a successful-looking certificate. RR uses explicit
  raising checks, and CM already rejects optimized execution.
- During baseline hash verification, historical manifests' two path
  conventions were distinguished. The initial root-first path resolver
  confused a packet README with the repository README; correcting the
  resolver showed all 41 release entries and 283 prior research entries
  intact. No existing certificate or historical hash was changed.

## Ten-cycle count audit

The three agents each recorded an obstacle before their targeted retrieval,
then returned to the same physical gate with a changed proof or exact
countercontrol. Their next obstacle arose from the preceding result.
CM01 recorded a distinct obstacle: a degenerate lower bound did not prove
actual rarity. Its return is an optimized actual-law upper bound.

This yields BC1–BC3 + RR1–RR3 + WS1–WS3 + CM01 = **10**. Cross reviews,
exact replay, source reopens, display repairs, the assertion guard and
publication are not counted. Nor are inherited five-cycle artifacts
retrospectively relabeled under the new definition.

## Verification and physical decision

The copied final scripts were executed in the integrated packet, with
their outputs and source/output hashes recorded in REPLAY.json. Existing
release and research manifests are preserved. No broad unrelated test
suite was invoked because the changes are an additive research packet
and governance navigation.

Status **REVIEWED** applies to the displayed finite proofs and conditional
statements. **EXACT-FINITE-CERTIFICATE** applies to the stated arithmetic
checks. Actual Wilson physical-scale occupation, non-Abelian signed
screening, marked RG entry, full spectral coverage and continuum mass
gap remain **OPEN**. In particular neither CM01 nor a group-agnostic
comparison lemma is a solution of the Yang–Mills mass-gap problem.
