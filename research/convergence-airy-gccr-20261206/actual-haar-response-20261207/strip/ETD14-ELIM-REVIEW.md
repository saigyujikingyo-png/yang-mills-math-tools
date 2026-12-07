# Cold review: ETD14 R3 ELIM-DEC

Date: 2026-12-07. Repository HEAD inspected: `d88f6f0726ec6e77e05567b1edd8ff0a05a0d8a2`.
Reviewer: `/root/actual_strip_extension`, separately assigned after ETD14 was written.

**Scope:** R3 of `ETD14-MARK-QUOTIENT-BARE-HOLONOMY.md`, with the definitions and actual-law hypotheses of `ETD11-LOCAL-REPAIR-TOPOLOGY.md` R1–R2/R5 and the closed-surface count in `CB-Z2-ETD05.md`. AM3 and SE2/SE3 are considered only for the resulting gate implications. This is a same-team cold mathematical review. No new ETD cycle, external Fable audit, Lean replay, Monte Carlo, or replay of the uncommitted ETD14 archive is claimed. No repository file was changed.

## Decision

**SCOPED PASS for the projection, recorded-error estimate, and decoder argument, conditional on the inherited ETD11 R1 joint bad-face envelope and its stated geometry/law.** No obstruction was found in toggling a connected component while retaining the pivot-zero condition.

Three wording points should be made explicit before treating the statement as fully precise:

1. The decoder searches all **64 elements of `H²(T⁴;F₂) ≅ F₂⁶`**, not literally “six possible classes.” There are six binary coordinates. Restricting to the input subgroup H is invalid for the component-toggle proof.
2. Both the private-link set and the choice of one pivot in each star are fixed geometrically, independently of the sampled configuration/labels. Data-dependent pivots require a new selection-cost estimate.
3. A fixed convention for `sign(0)` does not obey `sign(-x)=-sign(x)` at zero. Thus the displayed lift-change identity is initially an **almost-sure** identity on the nonzero-trace set. This is enough for the actual probability theorem. An everywhere lift-invariant decoder can be obtained by assigning a fixed class on the lift-invariant zero-record set. Details are below.

The first two are scope/notation clarifications. The third is a genuine null-set repair to the literal pointwise invariance assertion; it does not alter ED1 or its actual-law error estimate.

## 1. Private links, six-face stars, and the linear projection

Use the ordinary periodic cubical complex with every period at least two and independent positive-direction bonds. Even when a period equals two, its opposite directed occurrences are distinct positive bonds; one must not collapse them to one undirected edge. Each face has four distinct such edges, and each edge is incident to six distinct faces.

Let E be the deterministic private-link set. If every face contains at most one element of E, the face supports of `δ₁1_e`, e in E, are disjoint. A face may share vertices or retained edges with another star, but it cannot belong to both stars. For a chosen pivot p_e,

`(δ₁1_f)(p_e)=1` if f=e and `0` for every other private f.

Consequently the stated operator

`Pc = c + Σ_e c(p_e) δ₁1_e`

satisfies:

- every pivot of Pc is zero;
- P is the identity on pivot-zero cochains, hence `P²=P`;
- `ker P = span{δ₁1_e : e∈E}`;
- `δ₂Pc=δ₂c` for every two-cochain c;
- for a cocycle, Pc differs from c by a coboundary, so `[Pc]=[c]`.

The private-edge coboundaries are linearly independent by evaluating on their distinct pivots. Every cohomology class has a pivot-zero representative: take any representative and apply P. Thus the projection loses private-edge coboundary coordinates but cannot eliminate a topological class.

These are exact binary statements. They do not require the plaquette sign field itself to be closed, and they do not assert any smooth continuum interpretation of the resulting decoded class.

## 2. Retained pair loops and the center convention

For each face in a private star, orient and base it so that the same positively oriented private link occurs first:

`U_p = U_e W_p`,

where W_p is a length-three path using only retained links. Reversing a face if necessary does not change its real SU(2) trace or its binary center label. The corresponding expression for the pivot is `U_e W_{p_e}`. Their inverse/product, based at the common terminal vertex of e, is exactly

`(U_e W_{p_e})^{-1}(U_e W_p) = W_{p_e}^{-1} W_p`.

The private group element cancels **before** taking any trace or sign. No commutation or small-angle approximation is used.

Choose SU(2) lifts of the observed retained SO(3) links. Write all original links as a chosen lift times their center bits σ. With `a=δ₁σ+t(h)`, the corrected product of the pivot and nonpivot holonomies has half-trace

`(-1)^{a(p_e)+a(p)} ReTr( W̃_{p_e}^{-1} W̃_p )/2`.

Its center bit is precisely `(Pa)(p)`. On a face outside all private stars, the corrected half-trace sign is the ordinary observed plaquette sign shifted by a(p), which equals Pa(p). Therefore, away from zero traces,

`e' = z' + c`, with `c=P(δ₁σ+t(h))`,

is the negative-sign record of the **actual corrected** retained pair/singleton loops. It is not a product of the two separate original face signs. Since `Pδ₁1_e=0` for private e, c does not depend on the erased center bits; its class remains h.

If both corrected original plaquette angles are less than π/4, the bi-invariant SU(2) distance triangle inequality gives product angle less than π/2 and hence positive product half-trace. For an unaffected singleton, angle less than π/4 is already sufficient. Thus a recorded error requires one of the associated original faces to have deficit at least `δ₀=1-cos(π/4)`.

## 3. Five-record incidence and ED1

For each private star there are exactly five nonpivot records:

- the pivot face appears in all five;
- each other star face appears in its own one record;
- a face outside all stars appears in one singleton record.

Disjoint star supports ensure that no original face appears in more than five records. There is no independence assertion between the five pair records.

For a specified set S of s recorded errors, choose one bad original witness face per record. There are at most `2^s` assignments; singleton records only reduce this number. Every assignment contains at least `s/5` distinct original faces. Applying ETD11 R1 to each specified set and then taking a union bound gives

`Pr(S ⊆ E') ≤ 2^s p^(s/5) = (2 p^(1/5))^s`.

This derivation is correct for the deterministic record incidence. If S contains a pivot, its error event is empty and the inequality is trivial. The clipping `p'=min(1,2p^(1/5))` is legitimate. Choosing pivots after seeing the field would turn the witnesses into selected random faces and invalidate this direct use of the specified-set R1 envelope without an additional argument.

## 4. Minimum-weight decoding and component toggles

Define the binary linear space

`C₀={c : δ₂c=0 and c(p_e)=0 for every private e}`.

A fully explicit tie rule is: among minimum-weight residuals in the affine set `z'+C₀`, choose the lexicographically first residual r* using a fixed ordering of all nonpivot faces, and set `ĉ=z'+r*`. This formulation searches all 64 cohomology classes and is independent of a particular representative of z'. Existence is finite; no efficient algorithm is claimed.

The true c belongs to C₀, so e'=z'+c is a competing residual. Let

`d=c+ĉ=e'+r*`.

Then d is closed and pivot-zero. Decompose its support into components in the **dual-face adjacency by a shared dual edge**; equivalently, primal faces are adjacent when they meet in a primal three-cube. This is not arbitrary geometric vertex adjacency.

Every component C is closed: all selected faces incident on a given dual edge belong to the same component, and their total incidence is even because d is closed. Every component is pivot-zero because it is a subset of supp d. Therefore its indicator belongs to C₀, and `ĉ+C` is an admissible competitor even if C carries a class outside the input subgroup H.

Minimum weight gives

`|r*| ≤ |r*+C|`, hence `|r*∩C| ≤ |C|/2`.

On supp d the two error cochains e' and r* are complementary. Thus `|E'∩C|≥|C|/2`. This proves the required half-error inequality without assuming disjoint physical supports for the original witness faces.

If `[ĉ]≠h`, at least one component has nonzero class. Its area is at least `d_min=min_{i<j}N_iN_j`: a nonzero evaluation forces intersection with every parallel coordinate plane in the complementary directions. This remains true with period-two parallel bonds retained.

Using the inherited closed-surface bound `N_root(A)≤0.24·7.59^A`, 6V possible roots, and at most `2^A` choices of the half-error support gives exactly

`epsilon_ELIM ≤ min(1, 1.44 V [15.18 sqrt(p')]^d_min / [1-15.18 sqrt(p')])`

when `15.18 sqrt(p')<1`. The use of the ordinary surface count is safe: restricting surfaces to be pivot-zero can only reduce their number. The constants and powers in R3 match this derivation.

## 5. Lift invariance and the zero-record repair

Changing retained SU(2) lifts by center bits λ, extended by zero on private edges, changes every nonzero recorded sign by

`b=Pδ₁λ`.

This is a pivot-zero coboundary:

`Pδ₁λ = δ₁(λ + Σ_e (δ₁λ)(p_e)1_e)`.

Hence b∈C₀ and `[b]=0`. The residual feasible set is unchanged,

`(z'+b)+C₀ = z'+C₀`,

so the tie rule above selects the same r*, the decoded cocycle shifts by b, and its class is invariant. Local gauge transformations conjugate the relevant closed holonomies; the same center-lift bookkeeping then also makes the resulting class gauge invariant.

**Null-set issue:** no fixed binary sign assigned to a zero half-trace can transform by XOR with the central sign. Thus the last displayed transformation law is not literally true at every retained configuration merely because `sign(0)` was fixed.

For the actual finite Wilson law this causes no probability error. Each recorded half-trace is a real-analytic function of the finitely many retained SU(2) links, and it is not identically zero: setting every retained link to I makes every record equal to +1. Its zero set has Haar measure zero. The original finite Wilson density is positive and smooth on the compact product group, so its retained marginal, including exact private integration and the finite twist sum, is absolutely continuous with respect to retained Haar. A finite union of zero-record sets is therefore null.

Two precise formulations are available:

1. state the decoder and lift invariance almost surely under that actual law; or
2. on the lift-invariant event that any recorded half-trace is zero, define the output to be a fixed class, and use the minimum-weight rule elsewhere.

The second gives everywhere lift invariance. The modification is null under the admitted actual law, so the probability theorem and entropy consequence are unchanged. It would be inappropriate to transfer this null-set argument to arbitrary singular frozen-exterior laws without checking their support.

## 6. Actual-law and entropy scope

The projection and recorded-loop identities are pointwise algebraic. The small decoding error is not source-uniform: it requires the **actual coordinate-H twist-averaged periodic law** and the admitted dyadic/site-reflection geometry of ETD11 R1, with `p=p_beta(δ₀)`. The input label prior after weighting is its actual partition-function prior, not a uniform replacement. A fixed input label or static background requires paying its actual probability; a per-background or per-endpoint bound does not follow for free.

Likewise, for an added nonnegative weight W, the exact error probability is

`E_mu[W 1_failure] / E_mu W`.

A bound `W/E_mu W ≤ C` transfers the error as `≤C epsilon_ELIM`; an arbitrary unbounded source needs its own actual-law estimate. R4's separate conditional Haar theorem permits broader exterior sources, but that does not expand the hypotheses of R3's inherited chessboard envelope.

Exact private-link integration is a pushforward of the same positive joint law, so the decoder probability survives it without a new normalization or a separate-sector renormalization. Projection of retained links to SO(3) is another pushforward. This proves persistence of label information in the full retained SO(3) record; it does not prove that the label marginal is biased.

The entropy consequence also follows within this law. A decoded class error at most epsilon gives an estimator of any active target label with error at most epsilon. If `v(R)=E[s|R]`, Bayes error is at most the decoder error, and

`E sqrt(1-v(R)^2) ≤ 2 sqrt(epsilon)`.

The inherited optimized fair-reference formula then gives the displayed reverse-KL lower bound `.5 log(1/epsilon)-log2`. A coordinate fixed by H has no nontrivial fair target reference and should not be described as a new binary mixing theorem.

For logarithmic beta along the admitted refinement, `log p' = -beta δ₀/20 + O(log beta)` and `log(15.18 sqrt(p')) = -beta δ₀/40 + O(log beta)`. Since `d_min` grows as a^-2 while V grows as a^-4 at fixed positive physical periods, the claimed error tends to zero. This is conditional on ETD11 R1; this review has not independently re-proved its reflection/gluing argument or reproduced its diagnostic checks.

## 7. Meaning for AM3, SE2, and SE3

### AM3: exact one-quarter Haar integration

AM3's finite-container certificates remain intact. R3 explains why that exact integration, with the **entire retained SO(3) field still observed**, cannot by itself supply a weak-coupling, conditionally fair topology reference. The retained pair loops reconstruct the deleted coboundary coordinates well enough to recover the true class on the admitted actual law.

This is consistent with AM3's extensive stack cost `N0 N1 H_beta` and its isotropic bound tending to one. It does not forbid unconditional class balance through signed averaging of different retained configurations, nor a genuinely coarser observation which hides these records. It does forbid treating exact local Haar integration alone as proof that the global mark information has been erased.

### SE2: reference-envelope obstruction

SE2 proves that the CI2 Ising upper envelope tends to one under isotropic high-beta refinement. R3 is a different, actual-law information-retention result. Combining them does not produce a Wilson lower bound or a mass-gap no-go: one concerns an upper comparison's usefulness, the other conditional distinguishability of topological labels.

### SE3: hostile boundary pinning

SE3 refutes a universal Haar-variance factor-four improvement with an allowed anisotropic frozen-boundary construction. R3 adds a law-specific obstruction for the full retained observation without asserting that SE3's extreme pinning boundary is thermally typical. Conversely, R3 does not establish a typical pinning rate or a uniform Wilson kernel ratio.

### Next paid input

The viable next gate is an actual coarse/collective observation and source class which discard the decoder's pair-loop information while retaining enough physical observables for the desired spectral interface. One must still keep the label-dependent scalar and all mixed-mark interactions. R3 permits neither dropping that scalar nor claiming that only a prescribed pair of Polyakov variables carries the remaining information. R4–R6's bare-path forgetting illustrates the distinction, but source-rich physical matching and genuine class balance remain separate inputs.

## Evidence limits

Only the committed proof text and named inherited statements were inspected. The archive's claimed incidence checks, 32 class checks, and 256 quaternion checks were not rerun or promoted to independent verification here. This report supplies an independent derivation of the reviewed algebra, probability bookkeeping, and decoder steps, with the explicit null-set correction and inherited-law dependency recorded above.
